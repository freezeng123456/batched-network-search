"""
v5.1 Batched Network Search (LA-KG-GP v5.1)
===========================================
Self-contained implementation of the v5.1 peer-review Must-Fix upgrades over v4.1:
1. Scale-consistent SNR gate using effective R_eff^2 & marginal likelihood ratio:
   Replaces the hardcoded raw threshold (sigma >= 1.5) with a scale-invariant
   effective variance-explained fraction
       R_eff^2 = Var_prior / (Var_prior + sigma^2),
   where Var_prior = (1 / |Gamma|) * tr(M^{1/2} K M^{1/2}), combined with the
   log marginal likelihood ratio (MLR) against a white-noise null model.
   Exact invariance under simultaneous rescaling (f, sigma) -> (c*f, c*sigma).
2. Cached generalized eigendecomposition (L Phi = M Phi Lambda) + bounded
   log-kappa Gauss-Legendre quadrature for Track B (Unknown Hyperparameters):
   Caches the P1-FEM generalized eigenmodes once for sub-ms kernel assembly
   across any kappa, and replaces the coarse 5-point fixed grid / Laplace
   sigma-points with Gauss-Legendre quadrature over bounded log(kappa) in
   [log(kappa_min), log(kappa_max)] with profile-MLE noise scale sigma_hat(kappa).
3. Retains all verified v4.1 guarantees: canonical-order QMC 1-Swap strict
   monotonicity, mesh-invariant mass-weighted d_eff(sigma; B), and exact
   sequential 1-step KG oracle ceiling.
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
# 1. P1-FEM Metric Graph & Cached Generalized Eigendecomposition (L Phi = M Phi Lambda)
# ---------------------------------------------------------------------------

@dataclass
class MetricGraphFEM:
    """Precomputed P1-FEM discretization with cached generalized eigenmodes."""

    name: str
    n_nodes: int
    total_length: float
    mass_matrix: np.ndarray        # (N, N) consistent P1 mass matrix M
    stiffness_matrix: np.ndarray   # (N, N) Kirchhoff stiffness matrix L
    mass_sqrt: np.ndarray          # (N, N) symmetric M^{1/2}
    evals: np.ndarray              # (N,) generalized eigenvalues Lambda (L Phi = M Phi Lambda)
    evecs: np.ndarray              # (N, N) M-orthonormal eigenvectors Phi (Phi^T M Phi = I)
    node_coords: np.ndarray        # (N, 2) 2D layout coords
    _kernel_cache: Dict[Tuple[float, float, float], np.ndarray] = field(
        default_factory=dict, repr=False
    )

    def kernel(
        self, kappa: float = 2.5, alpha: float = 3.0, signal_var: float = 1.0
    ) -> np.ndarray:
        """
        Sub-ms spectral kernel assembly from cached L Phi = M Phi Lambda:
            K(kappa) = signal_var * Phi diag(tau^2 * (kappa^2 + lambda_k)^{-alpha}) Phi^T
        normalized so (1/|Gamma|) * tr(M^{1/2} K M^{1/2}) = signal_var (mesh-invariant).
        """
        key = (round(float(kappa), 8), round(float(alpha), 8), round(float(signal_var), 8))
        cached = self._kernel_cache.get(key)
        if cached is not None:
            return cached
        raw_spec = (kappa * kappa + np.maximum(self.evals, 0.0)) ** (-alpha)
        tau2 = float(signal_var) * self.total_length / float(np.sum(raw_spec))
        spec = tau2 * raw_spec
        K = (self.evecs * spec[None, :]) @ self.evecs.T
        K = 0.5 * (K + K.T)
        self._kernel_cache[key] = K
        return K

    def prior_signal_variance(self, K: np.ndarray) -> float:
        """Mesh-invariant continuous prior variance: (1/|Gamma|) * tr(M^{1/2} K M^{1/2})."""
        # Equivalent to (1/|Gamma|) * tr(M @ K), O(N^2) without matrix multiply
        return max(float(np.sum(self.mass_matrix * K)) / self.total_length, 1e-12)

    def d_eff_mass_weighted(
        self,
        sigma: float,
        budget_B: int = 24,
        kappa: float = 2.5,
        alpha: float = 3.0,
        signal_var: float = 1.0,
    ) -> float:
        """Mesh-invariant continuous mass-weighted effective dimension."""
        raw_spec = (kappa * kappa + np.maximum(self.evals, 0.0)) ** (-alpha)
        tau2 = float(signal_var) * self.total_length / float(np.sum(raw_spec))
        mu = tau2 * raw_spec
        scaled_noise_var = (self.total_length / float(budget_B)) * (sigma * sigma)
        return float(np.sum(mu / (mu + scaled_noise_var)))


def build_metric_graph_fem(
    name: str,
    n_vertices: int,
    edges: Sequence[Tuple[int, int, float, int]],
    vertex_coords: Optional[np.ndarray] = None,
) -> MetricGraphFEM:
    """Assemble consistent P1-FEM mass M and Kirchhoff stiffness L; solve L Phi = M Phi Lambda once."""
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
            M[a, a] += h / 3.0
            M[b, b] += h / 3.0
            M[a, b] += h / 6.0
            M[b, a] += h / 6.0
            inv_h = 1.0 / h
            A[a, a] += inv_h
            A[b, b] += inv_h
            A[a, b] -= inv_h
            A[b, a] -= inv_h

    m_evals, m_evecs = linalg.eigh(M)
    m_evals = np.maximum(m_evals, 1e-14)
    mass_sqrt = (m_evecs * np.sqrt(m_evals)[None, :]) @ m_evecs.T
    mass_inv_sqrt = (m_evecs * (1.0 / np.sqrt(m_evals))[None, :]) @ m_evecs.T
    mass_sqrt = 0.5 * (mass_sqrt + mass_sqrt.T)

    # Generalized eigenproblem L Phi = M Phi Lambda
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
# 2. Exact GP Posterior, Marginal Likelihood & Scale-Consistent SNR Gate
# ---------------------------------------------------------------------------

def gp_posterior(
    K: np.ndarray, obs_idx: Sequence[int], obs_y: np.ndarray, sigma: float
) -> Tuple[np.ndarray, np.ndarray]:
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


def compute_scale_consistent_snr_gate(
    prior_var: float,
    sigma: float,
    K: Optional[np.ndarray] = None,
    obs_idx: Optional[Sequence[int]] = None,
    obs_y: Optional[np.ndarray] = None,
    r2_eff_threshold: float = 0.35,
    mlr_threshold: float = 0.0,
) -> Tuple[float, float, bool]:
    """
    Must-Fix #1: Scale-consistent SNR gate using effective R_eff^2 and marginal
    likelihood ratio (MLR).

    Under simultaneous rescaling (f, y, sigma, K) -> (c*f, c*y, c*sigma, c^2*K):
      - R_eff^2 = prior_var / (prior_var + sigma^2) is EXACTLY invariant!
      - log_mlr = log p(y | K, sigma) - log p(y | 0, sigma_null_mle) is EXACTLY invariant!

    Returns (r2_eff, log_mlr, is_low_snr).
    When is_low_snr is True, the M4 (q-NEI) weight lambda is gated to 0 so
    pure q-KG preserves optimal multi-set re-sampling at low SNR.
    """
    p_var = max(float(prior_var), 1e-12)
    n_var = max(float(sigma * sigma), 0.0)
    r2_eff = p_var / (p_var + n_var)

    log_mlr = 0.0
    if K is not None and obs_idx is not None and obs_y is not None and len(obs_idx) >= 2:
        n = len(obs_idx)
        lml_gp = gp_log_marginal_likelihood(K, obs_idx, obs_y, sigma)
        # White-noise null model: y ~ N(0, (prior_var + sigma^2) I) (scale-invariant)
        null_var = max(p_var + n_var, float(np.mean(obs_y * obs_y)), 1e-12)
        lml_null = -0.5 * (
            float(np.sum(obs_y * obs_y)) / null_var
            + n * math.log(null_var)
            + n * math.log(2.0 * math.pi)
        )
        log_mlr = lml_gp - lml_null

    # Low-SNR gate triggers when effective R_eff^2 is below threshold
    # (or when observations strongly reject spatial signal: log_mlr < mlr_threshold - 1.0)
    is_low_snr = (r2_eff <= r2_eff_threshold) or (
        obs_y is not None and len(obs_y) >= 6 and r2_eff <= 0.50 and log_mlr < mlr_threshold - 1.0
    )
    return r2_eff, log_mlr, is_low_snr


def make_antithetic_sobol_normals(
    n_samples: int, dim: int, seed: int = 12345
) -> np.ndarray:
    half = max(n_samples // 2, 1)
    m_pow = int(math.ceil(math.log2(half)))
    sampler = qmc.Sobol(d=dim, scramble=True, seed=seed)
    u = sampler.random_base2(m=m_pow)[:half]
    u = np.clip(u, 1e-6, 1.0 - 1e-6)
    z_half = stats.norm.ppf(u)
    z = np.vstack([z_half, -z_half])[:n_samples]
    return z.astype(np.float32)


# ---------------------------------------------------------------------------
# 3. Exact 1-Step Knowledge Gradient & Vectorized Batch Acquisition
# ---------------------------------------------------------------------------

def exact_1step_kg_all_nodes(
    mu: np.ndarray, cov: np.ndarray, sigma: float
) -> np.ndarray:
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
    order = np.argsort(b, kind="mergesort")
    b_s = b[order]
    a_s = a[order]

    env_a: List[float] = []
    env_b: List[float] = []
    env_c: List[float] = []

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

    if len(env_a) <= 1:
        return 0.0

    c_arr = np.asarray(env_c, dtype=np.float64)
    phi_c = 0.3989422804014327 * np.exp(-0.5 * c_arr * c_arr)
    Phi_c = ndtr(c_arr)

    p_left = np.concatenate(([0.0], Phi_c))
    p_right = np.concatenate((Phi_c, [1.0]))
    f_left = np.concatenate(([0.0], phi_c))
    f_right = np.concatenate((phi_c, [0.0]))

    ea = np.asarray(env_a, dtype=np.float64)
    eb = np.asarray(env_b, dtype=np.float64)
    val = float(np.sum(ea * (p_right - p_left) - eb * (f_right - f_left)))
    return max(val - a_max, 0.0)


def exact_1step_nei_all_nodes(mu: np.ndarray, cov: np.ndarray) -> np.ndarray:
    mu_best = float(np.max(mu))
    sd = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    z = (mu - mu_best) / sd
    pdf = 0.3989422804014327 * np.exp(-0.5 * z * z)
    cdf = ndtr(z)
    return np.maximum((mu - mu_best) * cdf + sd * pdf, 0.0)


def eval_q_kg_q_nei_batch(
    batches: np.ndarray,
    mu: np.ndarray,
    cov: np.ndarray,
    sigma: float,
    Z_qmc: np.ndarray,
    canonical_sort: bool = True,
    compute_nei: bool = True,
) -> Tuple[np.ndarray, np.ndarray]:
    B_cand, q = batches.shape
    B_idx = np.sort(batches, axis=1) if canonical_sort else batches
    Z_sub = Z_qmc[:, :q]

    mu_f32 = mu.astype(np.float32)
    mu_max = float(np.max(mu))
    cov_f32 = cov.astype(np.float32)
    # Scale-consistent jitter relative to signal/noise scale
    scale_ref = max(float(np.max(np.diag(cov))), sigma * sigma, 1e-6)
    noise_var = np.float32(sigma * sigma + 1e-7 * scale_ref)
    jitter_nei = np.float32(1e-5 * scale_ref)

    q_kg = np.empty(B_cand, dtype=np.float64)
    q_nei = np.zeros(B_cand, dtype=np.float64)
    eye_q = np.eye(q, dtype=np.float32)

    chunk = 32
    for start in range(0, B_cand, chunk):
        end = min(start + chunk, B_cand)
        idx = B_idx[start:end]

        S_ff = cov_f32[idx[:, :, None], idx[:, None, :]]
        S_yy = S_ff + noise_var * eye_q[None, :, :]
        L_yy = np.linalg.cholesky(S_yy)
        K_qn = cov_f32[idx, :]
        W = np.linalg.solve(L_yy, K_qn)
        delta_mu = np.matmul(Z_sub[None, :, :], W)
        post_max = np.max(mu_f32[None, None, :] + delta_mu, axis=2)
        q_kg[start:end] = np.maximum(
            np.mean(post_max, axis=1, dtype=np.float64) - mu_max, 0.0
        )

        if compute_nei:
            S_ff_j = S_ff + jitter_nei * eye_q[None, :, :]
            L_ff = np.linalg.cholesky(S_ff_j)
            mu_q = mu_f32[idx]
            f_draws = mu_q[:, None, :] + np.matmul(
                Z_sub[None, :, :], np.swapaxes(L_ff, 1, 2)
            )
            imp = np.maximum(np.max(f_draws, axis=2) - np.float32(mu_max), 0.0)
            q_nei[start:end] = np.mean(imp, axis=1, dtype=np.float64)

    return q_kg, q_nei


def select_candidate_pool(
    mu: np.ndarray, cov: np.ndarray, sigma: float, pool_size: int = 16
) -> Tuple[np.ndarray, float]:
    N = mu.shape[0]
    kg1 = exact_1step_kg_all_nodes(mu, cov, sigma)
    nei1 = exact_1step_nei_all_nodes(mu, cov)
    sd = np.sqrt(np.maximum(np.diag(cov), 0.0))

    max_kg1 = float(np.max(kg1))
    max_nei1 = float(np.max(nei1))
    nei_scale_ratio = max_kg1 / (max_nei1 + 1e-12) if max_kg1 > 0.0 else 0.0

    if N <= pool_size:
        return np.arange(N, dtype=np.intp), nei_scale_ratio

    k_kg = min(pool_size // 2 + 2, N)
    k_mu = min(pool_size // 4 + 1, N)
    k_sd = min(pool_size // 4 + 1, N)
    pool = np.unique(
        np.concatenate([
            np.argsort(kg1)[-k_kg:],
            np.argsort(mu)[-k_mu:],
            np.argsort(sd)[-k_sd:],
        ])
    )
    if pool.size > pool_size:
        order = np.argsort(kg1[pool])[-pool_size:]
        pool = np.sort(pool[order])
    return pool.astype(np.intp), nei_scale_ratio


def optimize_batch_la_kg(
    mu: np.ndarray,
    cov: np.ndarray,
    sigma: float,
    q: int,
    Z_qmc: np.ndarray,
    prior_var: float = 1.0,
    K: Optional[np.ndarray] = None,
    obs_idx: Optional[Sequence[int]] = None,
    obs_y: Optional[np.ndarray] = None,
    mode: str = "v5.1",
    lam: float = 0.25,
    r2_eff_threshold: float = 0.35,
    pool_size: int = 16,
    max_swap_passes: int = 2,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """
    Construct a q-point batch via greedy init + canonical-order 1-Swap.
      - mode='v5.1': scale-consistent R_eff^2 + MLR gate (invariant under f -> c*f, sigma -> c*sigma)
      - mode='v4.1': legacy raw sigma >= 1.5 gate (kept for head-to-head comparison)
    """
    pool, nei_scale_ratio = select_candidate_pool(mu, cov, sigma, pool_size=pool_size)

    if mode == "v5.1":
        r2_eff, log_mlr, is_low_snr = compute_scale_consistent_snr_gate(
            prior_var=prior_var,
            sigma=sigma,
            K=K,
            obs_idx=obs_idx,
            obs_y=obs_y,
            r2_eff_threshold=r2_eff_threshold,
        )
        eff_lam = 0.0 if is_low_snr else lam
    elif mode == "v4.1":
        r2_eff = prior_var / (prior_var + sigma * sigma)
        log_mlr = 0.0
        is_low_snr = sigma >= 1.5
        eff_lam = 0.0 if is_low_snr else lam
    else:
        raise ValueError(f"Unknown mode: {mode}")

    compute_nei = eff_lam > 0.0

    def eval_scores(cands: np.ndarray) -> np.ndarray:
        q_kg, q_nei = eval_q_kg_q_nei_batch(
            cands, mu, cov, sigma, Z_qmc,
            canonical_sort=True, compute_nei=compute_nei,
        )
        if not compute_nei:
            return q_kg
        return q_kg + eff_lam * (nei_scale_ratio * q_nei)

    chosen: List[int] = []
    for step in range(q):
        cands = np.empty((pool.size, step + 1), dtype=np.intp)
        if step > 0:
            cands[:, :step] = chosen
        cands[:, step] = pool
        scores = eval_scores(cands)
        chosen.append(int(pool[int(np.argmax(scores))]))

    cur_batch = np.sort(np.asarray(chosen, dtype=np.intp))
    cur_score = float(eval_scores(cur_batch[None, :])[0])
    tol = 1e-9 * max(1.0, abs(cur_score))

    for _ in range(max_swap_passes):
        improved = False
        for slot in range(q):
            cands = np.repeat(cur_batch[None, :], pool.size, axis=0)
            cands[:, slot] = pool
            scores = eval_scores(cands)
            best_pos = int(np.argmax(scores))
            if float(scores[best_pos]) > cur_score + tol:
                cur_batch = np.sort(cands[best_pos].copy())
                cur_score = float(scores[best_pos])
                improved = True
        if not improved:
            break

    diag = {
        "r2_eff": r2_eff,
        "log_mlr": log_mlr,
        "is_low_snr": float(is_low_snr),
        "eff_lam": eff_lam,
    }
    return cur_batch, diag


# ---------------------------------------------------------------------------
# 4. Track B (Unknown HP): Bounded log(kappa) Gauss-Legendre Quadrature
# ---------------------------------------------------------------------------

KAPPA_PROFILE_GRID_V41 = np.array([1.25, 1.80, 2.50, 3.50, 5.00], dtype=np.float64)
SIGMA_RATIO_GRID = np.array([0.15, 0.30, 0.55, 0.90, 1.40, 2.10, 3.00], dtype=np.float64)


def fit_gl_quadrature_hyperparams(
    graph: MetricGraphFEM,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    alpha: float = 3.0,
    n_quad: int = 7,
    log_kappa_bounds: Tuple[float, float] = (math.log(0.8), math.log(6.0)),
    top_k_active: int = 4,
) -> List[Tuple[float, float, float, float]]:
    """
    Must-Fix #2: Bounded log(kappa) Gauss-Legendre quadrature over the marginal
    hyperparameter posterior, using cached L Phi = M Phi Lambda eigenmodes.

    For each Gauss-Legendre node u_j = log(kappa_j) in [a, b] with weight w_j^{GL}:
      1. Assemble unit-variance kernel K_0(kappa_j) in sub-ms from cached Phi, Lambda.
      2. Profile-MLE over relative noise ratio rho = sigma / s (scale-invariant!)
         and closed-form analytical MLE signal variance s_hat^2 = (y^T (K_0 + rho^2 I)^{-1} y) / n.
      3. Accumulate Gauss-Legendre posterior quadrature weight:
             W_j propto w_j^{GL} * exp(log p(y | kappa_j, s_hat_j, sigma_hat_j) + log p(u_j)).

    Returns list of (weight, kappa_j, sigma_j, signal_var_j).
    """
    a, b = log_kappa_bounds
    xi, w_gl = np.polynomial.legendre.leggauss(n_quad)
    log_kappas = 0.5 * (b - a) * xi + 0.5 * (b + a)
    gl_weights = 0.5 * (b - a) * w_gl
    kappas = np.exp(log_kappas)

    n = len(obs_idx)
    idx = np.asarray(obs_idx, dtype=np.intp)
    y_var = max(float(np.mean(obs_y * obs_y)), 1e-8)

    log_post = np.empty(n_quad, dtype=np.float64)
    best_sigmas = np.empty(n_quad, dtype=np.float64)
    best_svars = np.empty(n_quad, dtype=np.float64)

    for j, kappa_j in enumerate(kappas):
        K0 = graph.kernel(kappa=float(kappa_j), alpha=alpha, signal_var=1.0)
        K0_oo = K0[np.ix_(idx, idx)]
        # Eigendecompose K0_oo once per quadrature node (n <= 24 -> microseconds!)
        e_oo, U_oo = linalg.eigh(K0_oo)
        e_oo = np.maximum(e_oo, 0.0)
        proj_y2 = (U_oo.T @ obs_y) ** 2

        best_lp = -1e18
        best_s = math.sqrt(y_var)
        best_sv = y_var

        for rho in SIGMA_RATIO_GRID:
            denom = e_oo + rho * rho + 1e-10
            # Exact closed-form profile MLE for signal variance s^2 given rho = sigma/s
            s2_hat = max(float(np.sum(proj_y2 / denom)) / max(n, 1), 1e-8)
            logdet = float(np.sum(np.log(s2_hat * denom)))
            lml = -0.5 * (n + logdet + n * math.log(2.0 * math.pi))
            # Mild weakly-informative prior on log(rho) to prevent degenerate rho -> 0
            lml -= 0.10 * (math.log(float(rho)) ** 2)
            if lml > best_lp:
                best_lp = lml
                best_sv = s2_hat
                best_s = math.sqrt(s2_hat) * float(rho)

        # Mild prior on log(kappa) centered near log(2.5)
        log_prior_k = -0.15 * ((float(log_kappas[j]) - math.log(2.5)) ** 2)
        log_post[j] = best_lp + log_prior_k + math.log(max(float(gl_weights[j]), 1e-15))
        best_sigmas[j] = best_s
        best_svars[j] = best_sv

    log_post -= np.max(log_post)
    weights = np.exp(log_post)
    weights /= np.sum(weights)

    order = np.argsort(weights)[::-1][:top_k_active]
    comps = [
        (float(weights[j]), float(kappas[j]), float(best_sigmas[j]), float(best_svars[j]))
        for j in order
        if weights[j] >= 0.03
    ]
    if not comps:
        j0 = int(order[0])
        comps = [(1.0, float(kappas[j0]), float(best_sigmas[j0]), float(best_svars[j0]))]
    total_w = sum(c[0] for c in comps)
    return [(w / total_w, k, s, sv) for w, k, s, sv in comps]


def fit_profile_grid_v41_hyperparams(
    graph: MetricGraphFEM,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    alpha: float = 3.0,
) -> List[Tuple[float, float, float, float]]:
    """v4.1 reference 5-point fixed grid over kappa (unit signal variance)."""
    sig_grid = np.array([0.25, 0.50, 0.85, 1.30, 1.90, 2.60], dtype=np.float64)
    log_p = np.empty(KAPPA_PROFILE_GRID_V41.size, dtype=np.float64)
    best_sigmas = np.empty(KAPPA_PROFILE_GRID_V41.size, dtype=np.float64)

    for i, kappa_g in enumerate(KAPPA_PROFILE_GRID_V41):
        K_g = graph.kernel(kappa=float(kappa_g), alpha=alpha, signal_var=1.0)
        best_lp = -1e18
        best_s = 1.0
        for s_g in sig_grid:
            lp = gp_log_marginal_likelihood(K_g, obs_idx, obs_y, float(s_g))
            lp -= 0.15 * (math.log(float(s_g)) ** 2)
            if lp > best_lp:
                best_lp = lp
                best_s = float(s_g)
        log_p[i] = best_lp
        best_sigmas[i] = best_s

    log_p -= np.max(log_p)
    weights = np.exp(log_p)
    weights /= np.sum(weights)
    order = np.argsort(weights)[::-1][:3]
    comps = [
        (float(weights[i]), float(KAPPA_PROFILE_GRID_V41[i]), float(best_sigmas[i]), 1.0)
        for i in order
        if weights[i] >= 0.05
    ]
    if not comps:
        i0 = int(order[0])
        comps = [(1.0, float(KAPPA_PROFILE_GRID_V41[i0]), float(best_sigmas[i0]), 1.0)]
    total_w = sum(c[0] for c in comps)
    return [(w / total_w, k, s, sv) for w, k, s, sv in comps]


def optimize_batch_unknown_hp(
    graph: MetricGraphFEM,
    obs_idx: Sequence[int],
    obs_y: np.ndarray,
    q: int,
    Z_qmc: np.ndarray,
    hp_method: str = "gl_quadrature",
    alpha: float = 3.0,
    pool_size: int = 14,
) -> Tuple[np.ndarray, np.ndarray]:
    if hp_method == "gl_quadrature":
        comps = fit_gl_quadrature_hyperparams(graph, obs_idx, obs_y, alpha=alpha)
    elif hp_method == "profile_grid_v41":
        comps = fit_profile_grid_v41_hyperparams(graph, obs_idx, obs_y, alpha=alpha)
    else:
        raise ValueError(f"Unknown hp_method: {hp_method}")

    posteriors = []
    avg_mu = np.zeros(graph.n_nodes, dtype=np.float64)
    avg_kg1 = np.zeros(graph.n_nodes, dtype=np.float64)

    for w, k_g, s_g, sv_g in comps:
        K_g = graph.kernel(kappa=k_g, alpha=alpha, signal_var=sv_g)
        mu_g, cov_g = gp_posterior(K_g, obs_idx, obs_y, s_g)
        kg1_g = exact_1step_kg_all_nodes(mu_g, cov_g, s_g)
        nei1_g = exact_1step_nei_all_nodes(mu_g, cov_g)
        ratio_g = float(np.max(kg1_g)) / (float(np.max(nei1_g)) + 1e-12)
        _, _, low_snr_g = compute_scale_consistent_snr_gate(
            prior_var=sv_g, sigma=s_g, K=K_g, obs_idx=obs_idx, obs_y=obs_y
        )
        eff_lam_g = 0.0 if low_snr_g else 0.25
        posteriors.append((w, mu_g, cov_g, s_g, ratio_g, eff_lam_g))
        avg_mu += w * mu_g
        avg_kg1 += w * kg1_g

    if graph.n_nodes <= pool_size:
        pool = np.arange(graph.n_nodes, dtype=np.intp)
    else:
        pool = np.sort(np.argsort(avg_kg1)[-pool_size:]).astype(np.intp)

    def eval_avg(cands: np.ndarray) -> np.ndarray:
        total = np.zeros(cands.shape[0], dtype=np.float64)
        for w, mu_g, cov_g, s_g, ratio_g, eff_lam_g in posteriors:
            q_kg, q_nei = eval_q_kg_q_nei_batch(
                cands, mu_g, cov_g, s_g, Z_qmc,
                canonical_sort=True, compute_nei=(eff_lam_g > 0.0),
            )
            if eff_lam_g > 0.0:
                total += w * (q_kg + eff_lam_g * ratio_g * q_nei)
            else:
                total += w * q_kg
        return total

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
        if float(scores[best_pos]) > cur_score + 1e-9 * max(1.0, abs(cur_score)):
            cur_batch = np.sort(cands[best_pos].copy())
            cur_score = float(scores[best_pos])

    return cur_batch, avg_mu


# ---------------------------------------------------------------------------
# 5. Initial Design & Trial Runners
# ---------------------------------------------------------------------------

def initial_space_filling_design(
    K: np.ndarray, n0: int, rng: np.random.Generator
) -> np.ndarray:
    N = K.shape[0]
    chosen = [int(rng.integers(0, N))]
    cov = K.copy()
    scale_nom = 0.1 * max(float(np.mean(np.diag(K))), 1e-6)
    for _ in range(n0 - 1):
        j = chosen[-1]
        v = cov[:, j]
        denom = float(cov[j, j]) + scale_nom
        cov = cov - np.outer(v, v) / denom
        diag = np.diag(cov).copy()
        diag[chosen] = -1.0
        chosen.append(int(np.argmax(diag)))
    return np.asarray(chosen, dtype=np.intp)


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
    signal_var: float = 1.0,
) -> Tuple[float, Dict[str, float]]:
    K = graph.kernel(kappa=kappa, alpha=alpha, signal_var=signal_var)
    prior_var = graph.prior_signal_variance(K)
    f_star = float(np.max(f_true))
    n0 = len(init_idx)
    obs_idx: List[int] = list(init_idx)
    obs_y: List[float] = [
        float(f_true[idx] + sigma * noise_pool[t]) for t, idx in enumerate(init_idx)
    ]
    t_ptr = n0
    dup_counts = 0

    if method == "seq_1step_kg_oracle":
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
            mu, cov = gp_posterior(K, obs_idx, y_arr, sigma)
            batch, _ = optimize_batch_la_kg(
                mu, cov, sigma, batch_q, Z_qmc,
                prior_var=prior_var, K=K, obs_idx=obs_idx, obs_y=y_arr,
                mode=method, lam=0.25,
            )
            dup_counts += int(batch.size - np.unique(batch).size)
            for x_next in batch:
                obs_idx.append(int(x_next))
                obs_y.append(float(f_true[int(x_next)] + sigma * noise_pool[t_ptr]))
                t_ptr += 1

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

    if hp_method == "gl_quadrature":
        comps = fit_gl_quadrature_hyperparams(
            graph, obs_idx, np.asarray(obs_y, dtype=np.float64), alpha=alpha
        )
    else:
        comps = fit_profile_grid_v41_hyperparams(
            graph, obs_idx, np.asarray(obs_y, dtype=np.float64), alpha=alpha
        )
    avg_mu = np.zeros(graph.n_nodes, dtype=np.float64)
    for w, k_g, s_g, sv_g in comps:
        K_g = graph.kernel(kappa=k_g, alpha=alpha, signal_var=sv_g)
        mu_g, _ = gp_posterior(K_g, obs_idx, np.asarray(obs_y, dtype=np.float64), s_g)
        avg_mu += w * mu_g
    x_rec = int(np.argmax(avg_mu))
    return f_star - float(f_true[x_rec])
