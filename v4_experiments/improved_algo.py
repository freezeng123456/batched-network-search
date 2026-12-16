"""
v4.1 Batched Network Search (LA-KG-GP v4.1)
===========================================
Self-contained implementation of the peer-review Must-Fix upgrades over v3:
1. Scale-normalized M4 (q-NEI) aligned to q-KG scale + low-SNR gate (lambda = 0
   when sigma >= 1.5) to eliminate 10-50x magnitude collision and preserve
   multi-set re-sampling at high noise.
2. Canonical-order 1-Swap with fixed antithetic Sobol QMC base samples so every
   accepted swap strictly increases the canonical-order objective (zero
   Cholesky permutation regressions).
3. Continuous mass-weighted effective dimension d_eff(sigma; B) via
   M^{1/2} K M^{1/2} scaled by |Gamma| / B for mesh invariance across
   refinements (asym 32 vs asym 64).
4. Decoupled Known-HP and Unknown-HP tracks, replacing small-sample-distorted
   Laplace Hessian Sigma-Points with a 5-point marginal-likelihood profile grid,
   with precomputed P1-FEM Kirchhoff-Laplacian eigendecompositions and compact
   float32 batched QMC evaluation.
5. Exact sequential 1-step Knowledge Gradient (Frazier-Powell-Dayanik convex
   envelope) oracle ceiling for honest information-theoretic calibration.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import linalg, stats
from scipy.special import ndtr
from scipy.stats import qmc


# ---------------------------------------------------------------------------
# 1. P1-FEM Metric Graph & Kirchhoff Whittle-Matern Kernel (kappa=2.5, alpha=3)
# ---------------------------------------------------------------------------

@dataclass
class MetricGraphFEM:
    """Precomputed P1-FEM discretization of a compact metric graph Gamma."""

    name: str
    n_nodes: int
    total_length: float
    mass_matrix: np.ndarray        # (N, N) consistent P1 mass matrix M
    stiffness_matrix: np.ndarray   # (N, N) Kirchhoff stiffness matrix A
    mass_sqrt: np.ndarray          # (N, N) symmetric M^{1/2}
    evals: np.ndarray              # (N,) generalized eigenvalues lambda_k >= 0
    evecs: np.ndarray              # (N, N) M-orthonormal eigenvectors Phi
    node_coords: np.ndarray        # (N, 2) 2D layout coords for diagnostics
    _kernel_cache: Dict[Tuple[float, float], np.ndarray] = field(
        default_factory=dict, repr=False
    )

    def kernel(self, kappa: float = 2.5, alpha: float = 3.0) -> np.ndarray:
        """
        Continuous-normalized Kirchhoff Whittle-Matern prior covariance K:
            K = Phi diag(tau^2 * (kappa^2 + lambda_k)^{-alpha}) Phi^T
        normalized so (1/|Gamma|) * tr(M^{1/2} K M^{1/2}) = 1.0 (mesh-invariant).
        """
        key = (round(float(kappa), 8), round(float(alpha), 8))
        cached = self._kernel_cache.get(key)
        if cached is not None:
            return cached
        raw_spec = (kappa * kappa + np.maximum(self.evals, 0.0)) ** (-alpha)
        tau2 = self.total_length / float(np.sum(raw_spec))
        spec = tau2 * raw_spec
        K = (self.evecs * spec[None, :]) @ self.evecs.T
        K = 0.5 * (K + K.T)
        self._kernel_cache[key] = K
        return K

    def kernel_spectrum_mass_weighted(
        self, kappa: float = 2.5, alpha: float = 3.0
    ) -> np.ndarray:
        """Eigenvalues of M^{1/2} K M^{1/2} (exact continuous operator spectrum)."""
        raw_spec = (kappa * kappa + np.maximum(self.evals, 0.0)) ** (-alpha)
        tau2 = self.total_length / float(np.sum(raw_spec))
        return tau2 * raw_spec

    def d_eff_mass_weighted(
        self, sigma: float, budget_B: int = 24, kappa: float = 2.5, alpha: float = 3.0
    ) -> float:
        """
        Must-Fix #3: Mesh-invariant continuous mass-weighted effective dimension:
            d_eff(sigma; B) = tr(T (T + (|Gamma|/B) * sigma^2 * I)^{-1})
        where T = M^{1/2} K M^{1/2}.
        """
        K = self.kernel(kappa=kappa, alpha=alpha)
        T = self.mass_sqrt @ K @ self.mass_sqrt
        T = 0.5 * (T + T.T)
        mu = np.maximum(linalg.eigvalsh(T), 0.0)
        scaled_noise_var = (self.total_length / float(budget_B)) * (sigma * sigma)
        return float(np.sum(mu / (mu + scaled_noise_var)))

    def d_eff_discrete_unweighted(
        self, sigma: float, kappa: float = 2.5, alpha: float = 3.0
    ) -> float:
        """Legacy v3 unweighted discrete trace tr(K (K + sigma^2 I)^{-1}) (mesh-dependent)."""
        K = self.kernel(kappa=kappa, alpha=alpha)
        eta = np.maximum(linalg.eigvalsh(K), 0.0)
        return float(np.sum(eta / (eta + sigma * sigma)))


def build_metric_graph_fem(
    name: str,
    n_vertices: int,
    edges: Sequence[Tuple[int, int, float, int]],
    vertex_coords: Optional[np.ndarray] = None,
) -> MetricGraphFEM:
    """
    Assemble consistent P1-FEM mass (M) and Kirchhoff stiffness (A) matrices
    on a metric graph and precompute the generalized eigendecomposition.

    Each edge tuple is (u, v, length, n_subdivisions).
    """
    # Count total DOFs: vertices + interior nodes on each edge
    n_interior = sum(max(n_sub - 1, 0) for _, _, _, n_sub in edges)
    N = n_vertices + n_interior

    M = np.zeros((N, N), dtype=np.float64)
    A = np.zeros((N, N), dtype=np.float64)
    coords = np.zeros((N, 2), dtype=np.float64)
    if vertex_coords is not None:
        coords[:n_vertices] = vertex_coords

    next_node = n_vertices
    total_len = 0.0

    for u, v, length, n_sub in edges:
        total_len += length
        h = length / float(n_sub)
        edge_nodes = [u]
        for k in range(1, n_sub):
            edge_nodes.append(next_node)
            if vertex_coords is not None:
                t = k / float(n_sub)
                coords[next_node] = (1.0 - t) * vertex_coords[u] + t * vertex_coords[v]
            next_node += 1
        edge_nodes.append(v)

        for i in range(n_sub):
            a, b = edge_nodes[i], edge_nodes[i + 1]
            # Consistent P1 mass: (h/6) * [[2, 1], [1, 2]]
            M[a, a] += h / 3.0
            M[b, b] += h / 3.0
            M[a, b] += h / 6.0
            M[b, a] += h / 6.0
            # P1 stiffness: (1/h) * [[1, -1], [-1, 1]]
            inv_h = 1.0 / h
            A[a, a] += inv_h
            A[b, b] += inv_h
            A[a, b] -= inv_h
            A[b, a] -= inv_h

    # Symmetric M^{1/2} and M^{-1/2} via eigendecomposition of M
    m_evals, m_evecs = linalg.eigh(M)
    m_evals = np.maximum(m_evals, 1e-14)
    mass_sqrt = (m_evecs * np.sqrt(m_evals)[None, :]) @ m_evecs.T
    mass_inv_sqrt = (m_evecs * (1.0 / np.sqrt(m_evals))[None, :]) @ m_evecs.T
    mass_sqrt = 0.5 * (mass_sqrt + mass_sqrt.T)

    # Generalized eigenproblem A phi = lambda M phi
    A_tilde = mass_inv_sqrt @ A @ mass_inv_sqrt
    A_tilde = 0.5 * (A_tilde + A_tilde.T)
    evals, u_vecs = linalg.eigh(A_tilde)
    evals = np.maximum(evals, 0.0)
    evals[0] = 0.0
    evecs = mass_inv_sqrt @ u_vecs  # Phi^T M Phi = I

    return MetricGraphFEM(
        name=name,
        n_nodes=N,
        total_length=total_len,
        mass_matrix=M,
        stiffness_matrix=A,
        mass_sqrt=mass_sqrt,
        evals=evals,
        evecs=evecs,
        node_coords=coords,
    )


def build_benchmark_graphs() -> Dict[str, MetricGraphFEM]:
    """
    Build the 4 canonical benchmark topologies aligned with v3:
      - asym 32 : asymmetric 5-edge graph (triangle + long branch + short stub), N=32
      - asym 64 : exact 2x uniform mesh refinement of asym 32, N=64
      - star5   : 5-ray star graph, |Gamma|=5.0, N=41
      - cycle   : closed ring graph, |Gamma|=6.0, N=40
    """
    asym_v = np.array(
        [[0.0, 0.0], [1.0, 0.0], [0.4, 1.1], [0.4, 2.9], [1.7, -0.2]],
        dtype=np.float64,
    )
    asym32_edges = [
        (0, 1, 1.0, 5),
        (1, 2, 1.5, 8),
        (2, 0, 1.2, 6),
        (2, 3, 1.8, 9),
        (1, 4, 0.7, 4),
    ]
    asym64_edges = [(u, v, length, 2 * n_sub) for (u, v, length, n_sub) in asym32_edges]

    star_v = np.zeros((6, 2), dtype=np.float64)
    for k in range(5):
        ang = 2.0 * math.pi * k / 5.0
        star_v[k + 1] = [math.cos(ang), math.sin(ang)]
    star5_edges = [(0, k + 1, 1.0, 8) for k in range(5)]

    cycle_v = np.array(
        [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]], dtype=np.float64
    )
    cycle_edges = [(0, 1, 1.5, 10), (1, 2, 1.5, 10), (2, 3, 1.5, 10), (3, 0, 1.5, 10)]

    return {
        "asym 32": build_metric_graph_fem("asym 32", 5, asym32_edges, asym_v),
        "asym 64": build_metric_graph_fem("asym 64", 5, asym64_edges, asym_v),
        "star5": build_metric_graph_fem("star5", 6, star5_edges, star_v),
        "cycle": build_metric_graph_fem("cycle", 4, cycle_edges, cycle_v),
    }


# ---------------------------------------------------------------------------
# 2. Exact GP Posterior & Precomputed QMC Normal Bank
# ---------------------------------------------------------------------------

def gp_posterior(
    K: np.ndarray, obs_idx: Sequence[int], obs_y: np.ndarray, sigma: float
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact GP posterior mean (N,) and covariance (N, N) supporting duplicate obs_idx."""
    N = K.shape[0]
    n = len(obs_idx)
    if n == 0:
        return np.zeros(N, dtype=np.float64), K.copy()
    idx = np.asarray(obs_idx, dtype=np.intp)
    K_oo = K[np.ix_(idx, idx)].copy()
    K_oo[np.diag_indices(n)] += sigma * sigma + 1e-10
    L = linalg.cholesky(K_oo, lower=True, check_finite=False)
    alpha_vec = linalg.cho_solve((L, True), obs_y, check_finite=False)
    K_no = K[:, idx]
    mu = K_no @ alpha_vec
    V = linalg.solve_triangular(L, K_no.T, lower=True, check_finite=False)
    cov = K - V.T @ V
    cov = 0.5 * (cov + cov.T)
    return mu, cov


def gp_log_marginal_likelihood(
    K: np.ndarray, obs_idx: Sequence[int], obs_y: np.ndarray, sigma: float
) -> float:
    """Exact Gaussian log marginal likelihood log p(y | X, kappa, sigma)."""
    n = len(obs_idx)
    if n == 0:
        return 0.0
    idx = np.asarray(obs_idx, dtype=np.intp)
    K_oo = K[np.ix_(idx, idx)].copy()
    K_oo[np.diag_indices(n)] += sigma * sigma + 1e-10
    try:
        L = linalg.cholesky(K_oo, lower=True, check_finite=False)
    except linalg.LinAlgError:
        return -1e12
    alpha_vec = linalg.cho_solve((L, True), obs_y, check_finite=False)
    logdet = 2.0 * float(np.sum(np.log(np.diag(L))))
    quad = float(obs_y @ alpha_vec)
    return -0.5 * (quad + logdet + n * math.log(2.0 * math.pi))


def make_antithetic_sobol_normals(
    n_samples: int, dim: int, seed: int = 12345
) -> np.ndarray:
    """
    Generate fixed antithetic scrambled-Sobol standard normal samples of shape
    (n_samples, dim) in float32 for low-variance QMC batch evaluation.
    """
    half = max(n_samples // 2, 1)
    m_pow = int(math.ceil(math.log2(half)))
    sampler = qmc.Sobol(d=dim, scramble=True, seed=seed)
    u = sampler.random_base2(m=m_pow)[:half]
    u = np.clip(u, 1e-6, 1.0 - 1e-6)
    z_half = stats.norm.ppf(u)
    z = np.vstack([z_half, -z_half])[:n_samples]
    return z.astype(np.float32)


# ---------------------------------------------------------------------------
# 3. Exact 1-Step Knowledge Gradient (Frazier-Powell-Dayanik Convex Envelope)
# ---------------------------------------------------------------------------

def exact_1step_kg_all_nodes(
    mu: np.ndarray, cov: np.ndarray, sigma: float
) -> np.ndarray:
    """
    Exact analytical 1-step Knowledge Gradient KG_1(x) for every node x in 0..N-1.
    Uses the exact Frazier-Powell-Dayanik (2008) piecewise-linear convex envelope.
    """
    N = mu.shape[0]
    diag_var = np.maximum(np.diag(cov), 0.0)
    denom = np.sqrt(diag_var + sigma * sigma)
    mu_max = float(np.max(mu))
    kg_vals = np.zeros(N, dtype=np.float64)

    for c in range(N):
        if denom[c] < 1e-12:
            continue
        b = cov[:, c] / denom[c]
        kg_vals[c] = _exact_kg_envelope(mu, b, mu_max)
    return kg_vals


def _exact_kg_envelope(a: np.ndarray, b: np.ndarray, a_max: float) -> float:
    """Compute E_Z[max_i (a_i + b_i Z)] - max_i a_i exactly for Z ~ N(0, 1)."""
    # Sort by slope b ascending; break ties by keeping larger intercept a
    order = np.argsort(b, kind="mergesort")
    b_s = b[order]
    a_s = a[order]

    # Upper convex envelope of lines y_i(z) = a_i + b_i z
    env_a: List[float] = []
    env_b: List[float] = []
    env_c: List[float] = []  # intersection points c_k

    for ai, bi in zip(a_s, b_s):
        if env_b and abs(bi - env_b[-1]) < 1e-13:
            if ai <= env_a[-1]:
                continue
            env_a.pop()
            env_b.pop()
            if env_c:
                env_c.pop()
        while env_b:
            c_int = (env_a[-1] - ai) / (bi - env_b[-1])
            if env_c and c_int <= env_c[-1]:
                env_a.pop()
                env_b.pop()
                env_c.pop()
            else:
                env_c.append(c_int)
                break
        env_a.append(float(ai))
        env_b.append(float(bi))

    m = len(env_a)
    if m <= 1:
        return 0.0

    # E[max_i (a_i + b_i Z)] = sum_{k=0}^{m-1} (a_k (Phi(c_{k+1}) - Phi(c_k))
    #                                           - b_k (phi(c_{k+1}) - phi(c_k)))
    # Equivalently, using breakpoints c_0 < c_1 < ... < c_{m-2}:
    # E[max] = a_0 + sum_{k=0}^{m-2} (b_{k+1} - b_k) * (phi(c_k) - c_k * (1 - Phi(c_k)))
    # Wait: let's use the direct stable formula with erf/exp!
    c_arr = np.asarray(env_c, dtype=np.float64)
    # Normal PDF and CDF via vectorized math
    inv_sqrt2pi = 0.3989422804014327
    inv_sqrt2 = 0.7071067811865475
    phi_c = inv_sqrt2pi * np.exp(-0.5 * c_arr * c_arr)
    # Use scipy.special.ndtr for fast, accurate normal CDF
    Phi_c = ndtr(c_arr)

    # Intervals: (-inf, c_0), (c_0, c_1), ..., (c_{m-2}, +inf)
    p_left = np.concatenate(([0.0], Phi_c))
    p_right = np.concatenate((Phi_c, [1.0]))
    f_left = np.concatenate(([0.0], phi_c))
    f_right = np.concatenate((phi_c, [0.0]))

    ea = np.asarray(env_a, dtype=np.float64)
    eb = np.asarray(env_b, dtype=np.float64)
    val = float(np.sum(ea * (p_right - p_left) - eb * (f_right - f_left)))
    return max(val - a_max, 0.0)


def exact_1step_nei_all_nodes(mu: np.ndarray, cov: np.ndarray) -> np.ndarray:
    """Single-point expected improvement over current posterior max mean (M4 scale)."""
    mu_best = float(np.max(mu))
    sd = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    z = (mu - mu_best) / sd
    pdf = 0.3989422804014327 * np.exp(-0.5 * z * z)
    cdf = ndtr(z)
    return np.maximum((mu - mu_best) * cdf + sd * pdf, 0.0)


# ---------------------------------------------------------------------------
# 4. Vectorized float32 Batch Acquisition: q-KG (M3) & Scale-Normalized q-NEI (M4)
# ---------------------------------------------------------------------------

def eval_q_kg_q_nei_batch(
    batches: np.ndarray,
    mu: np.ndarray,
    cov: np.ndarray,
    sigma: float,
    Z_qmc: np.ndarray,
    canonical_sort: bool = True,
    compute_nei: bool = True,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Evaluate q-KG (M3) and q-NEI (M4) for a batch of B_cand candidate q-tuples
    in vectorized float32 without allocating oversized 3D float64 temporaries.

    Parameters
    ----------
    batches : (B_cand, q) int array of candidate node indices
    mu      : (N,) float64 posterior mean
    cov     : (N, N) float64 posterior covariance
    sigma   : observation noise std
    Z_qmc   : (M_qmc, q) float32 fixed antithetic Sobol standard normals
    canonical_sort : if True, sort each row ascending before Cholesky/QMC (Must-Fix #2)
    compute_nei    : if False, skip q-NEI calculation (faster when lambda == 0)

    Returns
    -------
    q_kg  : (B_cand,) float64
    q_nei : (B_cand,) float64
    """
    B_cand, q = batches.shape
    if canonical_sort:
        B_idx = np.sort(batches, axis=1)
    else:
        B_idx = batches

    M_qmc = Z_qmc.shape[0]
    Z_sub = Z_qmc[:, :q]  # (M_qmc, q) float32

    mu_f32 = mu.astype(np.float32)
    mu_max = float(np.max(mu))
    cov_f32 = cov.astype(np.float32)
    noise_var = np.float32(sigma * sigma + 1e-7)

    # Gather sub-covariances: S_yy (B_cand, q, q) and K_nq (B_cand, N, q)
    # Chunked over B_cand to keep memory footprint tiny (<= ~1 MB)
    q_kg = np.empty(B_cand, dtype=np.float64)
    q_nei = np.zeros(B_cand, dtype=np.float64)
    eye_q = np.eye(q, dtype=np.float32)
    jitter_nei = np.float32(1e-5)

    chunk = 32
    for start in range(0, B_cand, chunk):
        end = min(start + chunk, B_cand)
        idx = B_idx[start:end]  # (c, q)
        c = end - start

        # S_ff: (c, q, q) latent covariance at batch points
        S_ff = cov_f32[idx[:, :, None], idx[:, None, :]]
        S_yy = S_ff + noise_var * eye_q[None, :, :]

        # Batched Cholesky of S_yy: (c, q, q)
        L_yy = np.linalg.cholesky(S_yy)

        # K_nq: (c, N, q) -> solve L_yy @ V^T = K_nq^T  => V = K_nq @ L_yy^{-T}
        K_qn = cov_f32[idx, :]  # (c, q, N)
        # Solve L_yy @ W = K_qn for W of shape (c, q, N)
        W = np.linalg.solve(L_yy, K_qn)  # (c, q, N)

        # Simulated posterior mean shift: delta_mu = Z_sub @ W -> (c, M_qmc, N)
        # Using einsum / matmul: (1, M_qmc, q) @ (c, q, N) -> (c, M_qmc, N)
        delta_mu = np.matmul(Z_sub[None, :, :], W)
        post_max = np.max(mu_f32[None, None, :] + delta_mu, axis=2)  # (c, M_qmc)
        q_kg[start:end] = np.maximum(
            np.mean(post_max, axis=1, dtype=np.float64) - mu_max, 0.0
        )

        if compute_nei:
            # Latent draws f(X_q) ~ N(mu(X_q), S_ff + jitter*I)
            # Duplicate points in idx have identical rows in S_ff; tiny jitter
            # makes Cholesky well-defined while keeping correlation ~1.0 so
            # duplicate points yield ~0 marginal q-NEI gain.
            S_ff_j = S_ff + jitter_nei * eye_q[None, :, :]
            L_ff = np.linalg.cholesky(S_ff_j)
            mu_q = mu_f32[idx]  # (c, q)
            # f_draws: (c, M_qmc, q) = mu_q[:, None, :] + Z_sub @ L_ff^T
            f_draws = mu_q[:, None, :] + np.matmul(
                Z_sub[None, :, :], np.swapaxes(L_ff, 1, 2)
            )
            imp = np.maximum(np.max(f_draws, axis=2) - np.float32(mu_max), 0.0)
            q_nei[start:end] = np.mean(imp, axis=1, dtype=np.float64)

    return q_kg, q_nei


def composite_acquisition_batch(
    batches: np.ndarray,
    mu: np.ndarray,
    cov: np.ndarray,
    sigma: float,
    Z_qmc: np.ndarray,
    mode: str = "v4.1",
    lam: float = 0.25,
    snr_gate_sigma: float = 1.5,
    nei_scale_ratio: float = 1.0,
) -> np.ndarray:
    """
    Compute composite batch acquisition J(X_q) under different algorithm modes:
      - 'v4.1'        : canonical-order QMC + normalized M4 + low-SNR gate (lam=0 if sigma>=1.5)
      - 'v4.1_norm_no_gate': canonical-order QMC + normalized M4 without hard gate
      - 'v3_unnorm'   : unnormalized M4 (lam=0.5) + non-canonical slot-order QMC
      - 'v4.1_unnorm_m4': canonical-order QMC + unnormalized M4 (ablation for Red-Team 3)
    """
    canonical = mode != "v3_unnorm"
    if mode == "v4.1":
        eff_lam = 0.0 if sigma >= snr_gate_sigma else lam
        compute_nei = eff_lam > 0.0
        q_kg, q_nei = eval_q_kg_q_nei_batch(
            batches, mu, cov, sigma, Z_qmc,
            canonical_sort=canonical, compute_nei=compute_nei,
        )
        if not compute_nei:
            return q_kg
        return q_kg + eff_lam * (nei_scale_ratio * q_nei)

    if mode == "v4.1_norm_no_gate":
        q_kg, q_nei = eval_q_kg_q_nei_batch(
            batches, mu, cov, sigma, Z_qmc,
            canonical_sort=True, compute_nei=True,
        )
        return q_kg + lam * (nei_scale_ratio * q_nei)

    if mode in ("v3_unnorm", "v4.1_unnorm_m4"):
        q_kg, q_nei = eval_q_kg_q_nei_batch(
            batches, mu, cov, sigma, Z_qmc,
            canonical_sort=canonical, compute_nei=True,
        )
        return q_kg + lam * q_nei

    raise ValueError(f"Unknown mode: {mode}")


# ---------------------------------------------------------------------------
# 5. Batch Construction: Greedy Init + Canonical-Order 1-Swap
# ---------------------------------------------------------------------------

def select_candidate_pool(
    mu: np.ndarray,
    cov: np.ndarray,
    sigma: float,
    pool_size: int = 16,
) -> Tuple[np.ndarray, float]:
    """
    Build a compact candidate node pool using exact 1-step KG + posterior std,
    and return the exact M3/M4 scale normalization ratio:
        nei_scale_ratio = max_x KG_1(x) / (max_x NEI_1(x) + 1e-9).
    """
    N = mu.shape[0]
    kg1 = exact_1step_kg_all_nodes(mu, cov, sigma)
    nei1 = exact_1step_nei_all_nodes(mu, cov)
    sd = np.sqrt(np.maximum(np.diag(cov), 0.0))

    max_kg1 = float(np.max(kg1))
    max_nei1 = float(np.max(nei1))
    nei_scale_ratio = max_kg1 / (max_nei1 + 1e-9) if max_kg1 > 0.0 else 0.0

    if N <= pool_size:
        return np.arange(N, dtype=np.intp), nei_scale_ratio

    # Union of top KG_1 nodes, top posterior mean nodes, and top uncertainty nodes
    k_kg = min(pool_size // 2 + 2, N)
    k_mu = min(pool_size // 4 + 1, N)
    k_sd = min(pool_size // 4 + 1, N)
    top_kg = np.argsort(kg1)[-k_kg:]
    top_mu = np.argsort(mu)[-k_mu:]
    top_sd = np.argsort(sd)[-k_sd:]
    pool = np.unique(np.concatenate([top_kg, top_mu, top_sd]))
    if pool.size > pool_size:
        # Keep highest KG_1 among the union
        order = np.argsort(kg1[pool])[-pool_size:]
        pool = np.sort(pool[order])
    return pool.astype(np.intp), nei_scale_ratio


def optimize_batch_la_kg(
    mu: np.ndarray,
    cov: np.ndarray,
    sigma: float,
    q: int,
    Z_qmc: np.ndarray,
    mode: str = "v4.1",
    lam: float = 0.25,
    snr_gate_sigma: float = 1.5,
    pool_size: int = 16,
    max_swap_passes: int = 2,
    return_trace: bool = False,
) -> Tuple[np.ndarray, Optional[Dict[str, object]]]:
    """
    Construct a q-point batch via sequential greedy initialization followed by
    1-Swap coordinate ascent.

    In v4.1 modes, every 1-Swap candidate is evaluated in canonical sorted order
    using the fixed QMC bank Z_qmc, guaranteeing strict monotonicity across slots.
    """
    pool, nei_scale_ratio = select_candidate_pool(mu, cov, sigma, pool_size=pool_size)
    canonical = mode != "v3_unnorm"

    # --- Phase 1: Greedy build of batch of size q ---
    chosen: List[int] = []
    for step in range(q):
        cands = np.empty((pool.size, step + 1), dtype=np.intp)
        if step > 0:
            cands[:, :step] = chosen
        cands[:, step] = pool
        scores = composite_acquisition_batch(
            cands, mu, cov, sigma, Z_qmc,
            mode=mode, lam=lam, snr_gate_sigma=snr_gate_sigma,
            nei_scale_ratio=nei_scale_ratio,
        )
        best_c = int(pool[int(np.argmax(scores))])
        chosen.append(best_c)

    cur_batch = np.asarray(chosen, dtype=np.intp)
    if canonical:
        cur_batch = np.sort(cur_batch)

    cur_score = float(
        composite_acquisition_batch(
            cur_batch[None, :], mu, cov, sigma, Z_qmc,
            mode=mode, lam=lam, snr_gate_sigma=snr_gate_sigma,
            nei_scale_ratio=nei_scale_ratio,
        )[0]
    )

    # Track canonical-order objective for Red-Team monotonicity verification
    canon_trace: List[float] = []
    if return_trace:
        canon_val = float(
            composite_acquisition_batch(
                np.sort(cur_batch)[None, :], mu, cov, sigma, Z_qmc,
                mode=("v4.1_unnorm_m4" if mode == "v3_unnorm" else mode),
                lam=lam, snr_gate_sigma=snr_gate_sigma,
                nei_scale_ratio=nei_scale_ratio,
            )[0]
        )
        canon_trace.append(canon_val)

    n_swaps_accepted = 0
    tol = 1e-9

    # --- Phase 2: 1-Swap refinement across slots ---
    for _ in range(max_swap_passes):
        improved_any = False
        for slot in range(q):
            cands = np.repeat(cur_batch[None, :], pool.size, axis=0)
            cands[:, slot] = pool
            scores = composite_acquisition_batch(
                cands, mu, cov, sigma, Z_qmc,
                mode=mode, lam=lam, snr_gate_sigma=snr_gate_sigma,
                nei_scale_ratio=nei_scale_ratio,
            )
            best_pos = int(np.argmax(scores))
            best_score = float(scores[best_pos])
            if best_score > cur_score + tol:
                new_batch = cands[best_pos].copy()
                if canonical:
                    new_batch = np.sort(new_batch)
                cur_batch = new_batch
                cur_score = best_score
                improved_any = True
                n_swaps_accepted += 1
                if return_trace:
                    canon_val = float(
                        composite_acquisition_batch(
                            np.sort(cur_batch)[None, :], mu, cov, sigma, Z_qmc,
                            mode=("v4.1_unnorm_m4" if mode == "v3_unnorm" else mode),
                            lam=lam, snr_gate_sigma=snr_gate_sigma,
                            nei_scale_ratio=nei_scale_ratio,
                        )[0]
                    )
                    canon_trace.append(canon_val)
        if not improved_any:
            break

    trace_info = None
    if return_trace:
        trace_info = {
            "n_swaps_accepted": n_swaps_accepted,
            "canon_trace": canon_trace,
            "nei_scale_ratio": nei_scale_ratio,
            "unique_in_batch": int(np.unique(cur_batch).size),
        }
    return cur_batch, trace_info


# ---------------------------------------------------------------------------
# 6. Unknown-Hyperparameter Track: 5-Point Profile Grid vs Laplace Sigma-Points
# ---------------------------------------------------------------------------

KAPPA_PROFILE_GRID = np.array([1.25, 1.80, 2.50, 3.50, 5.00], dtype=np.float64)
SIGMA_PROFILE_GRID = np.array([0.25, 0.50, 0.85, 1.30, 1.90, 2.60], dtype=np.float64)


def fit_profile_grid_hyperparams(
    graph: MetricGraphFEM,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    alpha: float = 3.0,
) -> List[Tuple[float, float, float]]:
    """
    Must-Fix #4: 5-point marginal-likelihood profile grid over kappa.
    For each kappa_g in KAPPA_PROFILE_GRID, find profile-MLE sigma_g over
    SIGMA_PROFILE_GRID using precomputed FEM eigenmodes, then compute normalized
    posterior weights w_g. Returns list of (weight, kappa_g, sigma_g).
    """
    log_p = np.empty(KAPPA_PROFILE_GRID.size, dtype=np.float64)
    best_sigmas = np.empty(KAPPA_PROFILE_GRID.size, dtype=np.float64)

    for i, kappa_g in enumerate(KAPPA_PROFILE_GRID):
        K_g = graph.kernel(kappa=float(kappa_g), alpha=alpha)
        best_lp = -1e18
        best_s = 1.0
        for s_g in SIGMA_PROFILE_GRID:
            lp = gp_log_marginal_likelihood(K_g, obs_idx, obs_y, float(s_g))
            # Mild weakly-informative log-normal prior around reasonable range
            lp -= 0.15 * (math.log(float(s_g) / 1.0) ** 2)
            if lp > best_lp:
                best_lp = lp
                best_s = float(s_g)
        log_p[i] = best_lp
        best_sigmas[i] = best_s

    log_p -= np.max(log_p)
    weights = np.exp(log_p)
    weights /= np.sum(weights)

    # Keep top-3 active grid components (weight >= 0.05) for fast Bayes-averaged acquisition
    order = np.argsort(weights)[::-1][:3]
    components = [
        (float(weights[i]), float(KAPPA_PROFILE_GRID[i]), float(best_sigmas[i]))
        for i in order
        if weights[i] >= 0.05
    ]
    if not components:
        i0 = int(order[0])
        components = [(1.0, float(KAPPA_PROFILE_GRID[i0]), float(best_sigmas[i0]))]
    total_w = sum(c[0] for c in components)
    return [(w / total_w, k, s) for w, k, s in components]


def fit_laplace_sigma_points(
    graph: MetricGraphFEM,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    alpha: float = 3.0,
) -> List[Tuple[float, float, float]]:
    """
    Legacy v3 Laplace Hessian Sigma-Points on (log kappa, log sigma).
    Prone to small-sample Hessian ill-conditioning / distortion.
    """
    # Coarse MAP search
    best_lp = -1e18
    k_hat, s_hat = 2.5, 1.0
    for k_g in KAPPA_PROFILE_GRID:
        K_g = graph.kernel(kappa=float(k_g), alpha=alpha)
        for s_g in SIGMA_PROFILE_GRID:
            lp = gp_log_marginal_likelihood(K_g, obs_idx, obs_y, float(s_g))
            if lp > best_lp:
                best_lp = lp
                k_hat, s_hat = float(k_g), float(s_g)

    # Finite-difference diagonal Hessian in log-space
    eps = 0.15
    lk, ls = math.log(k_hat), math.log(s_hat)

    def lml(log_k: float, log_s: float) -> float:
        kk = float(np.clip(math.exp(log_k), 0.5, 10.0))
        ss = float(np.clip(math.exp(log_s), 0.1, 5.0))
        return gp_log_marginal_likelihood(
            graph.kernel(kappa=kk, alpha=alpha), obs_idx, obs_y, ss
        )

    f0 = lml(lk, ls)
    h_kk = -(lml(lk + eps, ls) - 2.0 * f0 + lml(lk - eps, ls)) / (eps * eps)
    h_ss = -(lml(lk, ls + eps) - 2.0 * f0 + lml(lk, ls - eps)) / (eps * eps)

    # Small-sample distortion: flat/negative curvature forces arbitrary floor
    std_lk = 1.0 / math.sqrt(max(h_kk, 0.25))
    std_ls = 1.0 / math.sqrt(max(h_ss, 0.25))
    std_lk = min(std_lk, 1.5)
    std_ls = min(std_ls, 1.5)

    pts = [
        (0.50, k_hat, s_hat),
        (0.125, float(np.clip(math.exp(lk + std_lk), 0.5, 10.0)), s_hat),
        (0.125, float(np.clip(math.exp(lk - std_lk), 0.5, 10.0)), s_hat),
        (0.125, k_hat, float(np.clip(math.exp(ls + std_ls), 0.1, 5.0))),
        (0.125, k_hat, float(np.clip(math.exp(ls - std_ls), 0.1, 5.0))),
    ]
    return pts


def optimize_batch_unknown_hp(
    graph: MetricGraphFEM,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    q: int,
    Z_qmc: np.ndarray,
    hp_method: str = "profile_grid",
    alpha: float = 3.0,
    pool_size: int = 14,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Bayes-averaged batch selection under Unknown Hyperparameters.
    Returns (selected_batch, posterior_mean_averaged).
    """
    if hp_method == "profile_grid":
        components = fit_profile_grid_hyperparams(graph, obs_idx, obs_y, alpha=alpha)
    elif hp_method == "laplace_sigma":
        components = fit_laplace_sigma_points(graph, obs_idx, obs_y, alpha=alpha)
    else:
        raise ValueError(f"Unknown hp_method: {hp_method}")

    # Precompute posterior (mu_g, cov_g) and candidate pool across active grid points
    posteriors = []
    avg_mu = np.zeros(graph.n_nodes, dtype=np.float64)
    avg_kg1 = np.zeros(graph.n_nodes, dtype=np.float64)
    for w, k_g, s_g in components:
        K_g = graph.kernel(kappa=k_g, alpha=alpha)
        mu_g, cov_g = gp_posterior(K_g, obs_idx, obs_y, s_g)
        kg1_g = exact_1step_kg_all_nodes(mu_g, cov_g, s_g)
        nei1_g = exact_1step_nei_all_nodes(mu_g, cov_g)
        ratio_g = float(np.max(kg1_g)) / (float(np.max(nei1_g)) + 1e-9)
        posteriors.append((w, mu_g, cov_g, s_g, ratio_g))
        avg_mu += w * mu_g
        avg_kg1 += w * kg1_g

    if graph.n_nodes <= pool_size:
        pool = np.arange(graph.n_nodes, dtype=np.intp)
    else:
        pool = np.sort(np.argsort(avg_kg1)[-pool_size:]).astype(np.intp)

    mode = "v4.1" if hp_method == "profile_grid" else "v3_unnorm"
    lam = 0.25 if hp_method == "profile_grid" else 0.50

    def eval_avg(cands: np.ndarray) -> np.ndarray:
        total = np.zeros(cands.shape[0], dtype=np.float64)
        for w, mu_g, cov_g, s_g, ratio_g in posteriors:
            total += w * composite_acquisition_batch(
                cands, mu_g, cov_g, s_g, Z_qmc,
                mode=mode, lam=lam, snr_gate_sigma=1.5, nei_scale_ratio=ratio_g,
            )
        return total

    # Greedy init + 1-pass canonical 1-Swap
    chosen: List[int] = []
    for step in range(q):
        cands = np.empty((pool.size, step + 1), dtype=np.intp)
        if step > 0:
            cands[:, :step] = chosen
        cands[:, step] = pool
        scores = eval_avg(cands)
        chosen.append(int(pool[int(np.argmax(scores))]))

    cur_batch = np.sort(np.asarray(chosen, dtype=np.intp))
    cur_score = float(eval_avg(cur_batch[None, :])[0])
    for slot in range(q):
        cands = np.repeat(cur_batch[None, :], pool.size, axis=0)
        cands[:, slot] = pool
        scores = eval_avg(cands)
        best_pos = int(np.argmax(scores))
        if float(scores[best_pos]) > cur_score + 1e-9:
            cur_batch = np.sort(cands[best_pos].copy())
            cur_score = float(scores[best_pos])

    return cur_batch, avg_mu


# ---------------------------------------------------------------------------
# 7. Baselines & Runners (Initial Design, Batched GP-UCB, Sequential 1-Step KG)
# ---------------------------------------------------------------------------

def initial_space_filling_design(
    K: np.ndarray, n0: int, rng: np.random.Generator
) -> np.ndarray:
    """
    Deterministic-plus-random-start greedy variance-reduction (D-optimal) initial
    design of size n0 on the graph.
    """
    N = K.shape[0]
    chosen = [int(rng.integers(0, N))]
    cov = K.copy()
    for _ in range(n0 - 1):
        # Update conditional covariance after observing chosen[-1] with nominal noise
        j = chosen[-1]
        v = cov[:, j]
        denom = float(cov[j, j]) + 0.1
        cov = cov - np.outer(v, v) / denom
        diag = np.diag(cov).copy()
        diag[chosen] = -1.0
        chosen.append(int(np.argmax(diag)))
    return np.asarray(chosen, dtype=np.intp)


def select_batch_gp_ucb(
    K: np.ndarray,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    sigma: float,
    q: int,
    beta: float = 2.0,
) -> np.ndarray:
    """Batched GP-UCB via Kriging Believer hallucination."""
    hall_idx = list(obs_idx)
    hall_y = list(obs_y)
    batch: List[int] = []
    for _ in range(q):
        mu, cov = gp_posterior(K, hall_idx, np.asarray(hall_y, dtype=np.float64), sigma)
        sd = np.sqrt(np.maximum(np.diag(cov), 0.0))
        ucb = mu + beta * sd
        x_next = int(np.argmax(ucb))
        batch.append(x_next)
        hall_idx.append(x_next)
        hall_y.append(float(mu[x_next]))
    return np.asarray(batch, dtype=np.intp)


def run_single_trial_known_hp(
    graph: MetricGraphFEM,
    f_true: np.ndarray,
    noise_pool: np.ndarray,
    init_idx: np.ndarray,
    sigma: float,
    method: str,
    Z_qmc: np.ndarray,
    budget_B: int = 24,
    batch_q: int = 6,
    kappa: float = 2.5,
    alpha: float = 3.0,
) -> Tuple[float, Dict[str, float]]:
    """
    Run one complete trial of total budget B=24 with shared ground-truth function
    f_true, shared initial design init_idx (n0=6), and paired observation noise.

    Returns (simple_regret, diagnostics_dict).
    """
    K = graph.kernel(kappa=kappa, alpha=alpha)
    f_star = float(np.max(f_true))
    n0 = len(init_idx)
    obs_idx: List[int] = list(init_idx)
    obs_y: List[float] = [
        float(f_true[idx] + sigma * noise_pool[t]) for t, idx in enumerate(init_idx)
    ]
    t_ptr = n0
    dup_counts = 0

    if method == "seq_1step_kg_oracle":
        # Sequential 1-step KG: 1 observation per step up to budget B
        while t_ptr < budget_B:
            mu, cov = gp_posterior(K, obs_idx, np.asarray(obs_y, dtype=np.float64), sigma)
            kg1 = exact_1step_kg_all_nodes(mu, cov, sigma)
            x_next = int(np.argmax(kg1))
            if x_next in obs_idx:
                dup_counts += 1
            obs_idx.append(x_next)
            obs_y.append(float(f_true[x_next] + sigma * noise_pool[t_ptr]))
            t_ptr += 1
    else:
        n_rounds = (budget_B - n0) // batch_q
        for _ in range(n_rounds):
            y_arr = np.asarray(obs_y, dtype=np.float64)
            if method == "gp_ucb":
                batch = select_batch_gp_ucb(K, obs_idx, y_arr, sigma, batch_q, beta=2.0)
            elif method == "v4.1":
                mu, cov = gp_posterior(K, obs_idx, y_arr, sigma)
                batch, _ = optimize_batch_la_kg(
                    mu, cov, sigma, batch_q, Z_qmc,
                    mode="v4.1", lam=0.25, snr_gate_sigma=1.5,
                )
            elif method == "v4.1_norm_no_gate":
                mu, cov = gp_posterior(K, obs_idx, y_arr, sigma)
                batch, _ = optimize_batch_la_kg(
                    mu, cov, sigma, batch_q, Z_qmc,
                    mode="v4.1_norm_no_gate", lam=0.25,
                )
            elif method == "v3_la_kg":
                mu, cov = gp_posterior(K, obs_idx, y_arr, sigma)
                batch, _ = optimize_batch_la_kg(
                    mu, cov, sigma, batch_q, Z_qmc,
                    mode="v3_unnorm", lam=0.50,
                )
            elif method == "v4.1_unnorm_m4":
                mu, cov = gp_posterior(K, obs_idx, y_arr, sigma)
                batch, _ = optimize_batch_la_kg(
                    mu, cov, sigma, batch_q, Z_qmc,
                    mode="v4.1_unnorm_m4", lam=0.50,
                )
            else:
                raise ValueError(f"Unknown method: {method}")

            dup_counts += int(batch.size - np.unique(batch).size)
            for x_next in batch:
                obs_idx.append(int(x_next))
                obs_y.append(float(f_true[int(x_next)] + sigma * noise_pool[t_ptr]))
                t_ptr += 1

    # Final recommendation: maximizer of posterior mean
    mu_final, _ = gp_posterior(K, obs_idx, np.asarray(obs_y, dtype=np.float64), sigma)
    x_rec = int(np.argmax(mu_final))
    regret = f_star - float(f_true[x_rec])
    return regret, {"within_batch_dups": float(dup_counts)}


def run_single_trial_unknown_hp(
    graph: MetricGraphFEM,
    f_true: np.ndarray,
    noise_pool: np.ndarray,
    init_idx: np.ndarray,
    sigma_true: float,
    hp_method: str,
    Z_qmc: np.ndarray,
    budget_B: int = 24,
    batch_q: int = 6,
    alpha: float = 3.0,
) -> float:
    """Run one complete trial under Unknown Hyperparameters (Track B)."""
    f_star = float(np.max(f_true))
    n0 = len(init_idx)
    obs_idx: List[int] = list(init_idx)
    obs_y: List[float] = [
        float(f_true[idx] + sigma_true * noise_pool[t]) for t, idx in enumerate(init_idx)
    ]
    t_ptr = n0
    n_rounds = (budget_B - n0) // batch_q

    for _ in range(n_rounds):
        batch, _ = optimize_batch_unknown_hp(
            graph, obs_idx, np.asarray(obs_y, dtype=np.float64),
            q=batch_q, Z_qmc=Z_qmc, hp_method=hp_method, alpha=alpha,
        )
        for x_next in batch:
            obs_idx.append(int(x_next))
            obs_y.append(float(f_true[int(x_next)] + sigma_true * noise_pool[t_ptr]))
            t_ptr += 1

    # Final Bayes-averaged posterior mean recommendation
    if hp_method == "profile_grid":
        comps = fit_profile_grid_hyperparams(
            graph, obs_idx, np.asarray(obs_y, dtype=np.float64), alpha=alpha
        )
    else:
        comps = fit_laplace_sigma_points(
            graph, obs_idx, np.asarray(obs_y, dtype=np.float64), alpha=alpha
        )
    avg_mu = np.zeros(graph.n_nodes, dtype=np.float64)
    for w, k_g, s_g in comps:
        K_g = graph.kernel(kappa=k_g, alpha=alpha)
        mu_g, _ = gp_posterior(K_g, obs_idx, np.asarray(obs_y, dtype=np.float64), s_g)
        avg_mu += w * mu_g
    x_rec = int(np.argmax(avg_mu))
    return f_star - float(f_true[x_rec])
