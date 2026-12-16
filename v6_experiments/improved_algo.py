"""v6.1 Core Algorithm for Batched Network Search on Metric Graphs.

Implements:
1. SparseMetricGraphSpectrum:
   - Pre-assembly dimensionless normalization by characteristic edge length L0
     (e_tilde = e / L0, kappa_tilde = kappa * L0).
   - Scale-invariant shift-invert Lanczos with dimensionless relative residual checks.
   - Short-range sparse symmetric tail smoother (1-2 step Symmetric Gauss-Seidel
     or symmetric Chebyshev) replacing diagonal white-noise compensation.
2. MatrixFreeMetricGraphGP:
   - Strictly zero N x N dense matrices.
   - Explicit multi-quadrature R semantics: "kernel_sum" (merged in spectral domain)
     vs "hyperparameter_marginalization" (weighted outside q-KG).
   - Symmetric sparse solver with MMD_AT_PLUS_A and PCG fallback for high-connectivity graphs.
   - Candidate-to-observed effective resistance R_eff via grounded Laplacian solves
     + exact Woodbury rank-1 incremental updates.
3. IncrementalBatchKGOptimizer:
   - Full vectorized Rank-1 incremental greedy (no fragile CELF pruning).
   - Canonical-order 1-Swap with independent out-of-sample QMC validation.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Literal, Optional, Sequence, Tuple, Union

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.stats import norm
from scipy.stats.qmc import Sobol


@dataclass(frozen=True)
class MetricGraph:
    """Undirected metric graph with positive edge lengths."""

    num_nodes: int
    edges: np.ndarray  # shape (E, 2), int64
    edge_lengths: np.ndarray  # shape (E,), float64 > 0

    def __post_init__(self) -> None:
        edges = np.asarray(self.edges, dtype=np.int64)
        lengths = np.asarray(self.edge_lengths, dtype=np.float64)
        if edges.ndim != 2 or edges.shape[1] != 2:
            raise ValueError("edges must have shape (E, 2)")
        if lengths.ndim != 1 or lengths.shape[0] != edges.shape[0]:
            raise ValueError("edge_lengths must have shape (E,)")
        if np.any(lengths <= 0.0):
            raise ValueError("All edge lengths must be strictly positive")
        if np.any(edges < 0) or np.any(edges >= self.num_nodes):
            raise ValueError("Edge endpoints out of range [0, num_nodes)")
        object.__setattr__(self, "edges", edges)
        object.__setattr__(self, "edge_lengths", lengths)

    def scale_lengths(self, factor: float) -> "MetricGraph":
        """Return a new MetricGraph with all edge lengths multiplied by factor."""
        if factor <= 0.0:
            raise ValueError("Scaling factor must be positive")
        return MetricGraph(
            num_nodes=self.num_nodes,
            edges=self.edges.copy(),
            edge_lengths=self.edge_lengths * float(factor),
        )

    @property
    def average_degree(self) -> float:
        return 2.0 * float(self.edges.shape[0]) / max(self.num_nodes, 1)


class SymmetricSparseSolver:
    """Symmetric SPD sparse linear solver using MMD_AT_PLUS_A with PCG fallback."""

    def __init__(
        self,
        matrix: sp.spmatrix,
        pcg_degree_threshold: float = 12.0,
        force_pcg: bool = False,
        pcg_tol: float = 1e-11,
        pcg_maxiter: int = 2000,
    ) -> None:
        self.matrix = matrix.tocsc()
        self.n = self.matrix.shape[0]
        self.pcg_tol = float(pcg_tol)
        self.pcg_maxiter = int(pcg_maxiter)
        self._lu: Optional[spla.SuperLU] = None
        self._precond: Optional[spla.LinearOperator] = None
        self.backend: str = ""

        avg_offdiag_deg = float(max(self.matrix.nnz - self.n, 0)) / max(self.n, 1)
        use_pcg = bool(force_pcg or (avg_offdiag_deg > pcg_degree_threshold))

        if not use_pcg:
            try:
                self._lu = spla.splu(self.matrix, permc_spec="MMD_AT_PLUS_A")
                self.backend = "splu_MMD_AT_PLUS_A"
            except RuntimeError:
                use_pcg = True

        if use_pcg:
            self._init_pcg_preconditioner()
            self.backend = "pcg"

    def _init_pcg_preconditioner(self) -> None:
        # Symmetric Gauss-Seidel (SSOR) preconditioner for fast SPD PCG convergence.
        diag = self.matrix.diagonal().astype(np.float64)
        diag = np.where(diag > 1e-15, diag, 1.0)
        l_tril = sp.tril(self.matrix, format="csr")
        u_triu = sp.triu(self.matrix, format="csr")

        def apply_sgs(v: np.ndarray) -> np.ndarray:
            y = spla.spsolve_triangular(l_tril, v, lower=True)
            y = diag * y
            return spla.spsolve_triangular(u_triu, y, lower=False)

        self._precond = spla.LinearOperator(
            (self.n, self.n), matvec=apply_sgs, dtype=np.float64
        )

    def solve(self, rhs: np.ndarray) -> np.ndarray:
        """Solve H x = rhs for 1D (N,) or 2D (N, m) right-hand side."""
        rhs_arr = np.asarray(rhs, dtype=np.float64)
        if self._lu is not None:
            return self._lu.solve(rhs_arr)

        if rhs_arr.ndim == 1:
            x, info = spla.cg(
                self.matrix,
                rhs_arr,
                rtol=self.pcg_tol,
                atol=0.0,
                maxiter=self.pcg_maxiter,
                M=self._precond,
            )
            if info != 0:
                raise RuntimeError(f"PCG did not converge (info={info})")
            return x

        if rhs_arr.ndim == 2:
            out = np.empty_like(rhs_arr, dtype=np.float64)
            for j in range(rhs_arr.shape[1]):
                x, info = spla.cg(
                    self.matrix,
                    rhs_arr[:, j],
                    rtol=self.pcg_tol,
                    atol=0.0,
                    maxiter=self.pcg_maxiter,
                    M=self._precond,
                )
                if info != 0:
                    raise RuntimeError(f"PCG did not converge on col {j} (info={info})")
                out[:, j] = x
            return out

        raise ValueError("rhs must be 1D or 2D")


class ShortRangeTailSmoother:
    """Matrix-free symmetric short-range smoother approximating A^{-1} on high frequencies."""

    def __init__(
        self,
        A: sp.spmatrix,
        smoother: Literal["sgs", "chebyshev", "diagonal"] = "sgs",
        steps: int = 2,
        tail_lambda_min: float = 0.2,
    ) -> None:
        self.A = A.tocsr()
        self.n = self.A.shape[0]
        self.smoother = smoother
        self.steps = int(steps)
        self.diag = np.maximum(self.A.diagonal().astype(np.float64), 1e-15)

        if smoother == "sgs":
            if self.steps not in (1, 2):
                raise ValueError("SGS smoother supports 1 or 2 steps")
            self._L = sp.tril(self.A, format="csr")
            self._U = sp.triu(self.A, format="csr")
        elif smoother == "chebyshev":
            if self.steps < 1:
                raise ValueError("Chebyshev smoother requires steps >= 1")
            inv_sqrt_d = 1.0 / np.sqrt(self.diag)
            self._inv_sqrt_d = inv_sqrt_d
            d_mat = sp.diags(inv_sqrt_d)
            self._A_norm = (d_mat @ self.A @ d_mat).tocsr()
            abs_row_sum = np.asarray(np.abs(self._A_norm).sum(axis=1)).ravel()
            self._b = float(np.max(abs_row_sum))
            self._a = float(min(max(tail_lambda_min, 0.1 * self._b), 0.9 * self._b))
            # Precompute Chebyshev roots on [a, b]
            j = np.arange(1, self.steps + 1, dtype=np.float64)
            self._thetas = 0.5 * (self._b + self._a) + 0.5 * (self._b - self._a) * np.cos(
                (2.0 * j - 1.0) * np.pi / (2.0 * self.steps)
            )
        elif smoother == "diagonal":
            self._inv_diag = 1.0 / self.diag
        else:
            raise ValueError(f"Unknown smoother: {smoother}")

    def _apply_sgs_1(self, B: np.ndarray) -> np.ndarray:
        y = spla.spsolve_triangular(self._L, B, lower=True)
        if y.ndim == 2:
            y = self.diag[:, None] * y
        else:
            y = self.diag * y
        return spla.spsolve_triangular(self._U, y, lower=False)

    def apply(self, B: np.ndarray) -> np.ndarray:
        """Apply symmetric short-range operator S to 1D (N,) or 2D (N, m) array."""
        B_arr = np.asarray(B, dtype=np.float64)
        if self.smoother == "sgs":
            s1 = self._apply_sgs_1(B_arr)
            if self.steps == 1:
                return s1
            # 2-step symmetric Gauss-Seidel: S2 = 2*S1 - S1 * A * S1 (strictly SPD)
            return 2.0 * s1 - self._apply_sgs_1(self.A @ s1)

        if self.smoother == "chebyshev":
            if B_arr.ndim == 2:
                bn = self._inv_sqrt_d[:, None] * B_arr
            else:
                bn = self._inv_sqrt_d * B_arr
            x = np.zeros_like(bn)
            for theta in self._thetas:
                r = bn - self._A_norm @ x
                x = x + (1.0 / theta) * r
            if B_arr.ndim == 2:
                return self._inv_sqrt_d[:, None] * x
            return self._inv_sqrt_d * x

        # Diagonal ablation baseline
        if B_arr.ndim == 2:
            return self._inv_diag[:, None] * B_arr
        return self._inv_diag * B_arr


class SparseMetricGraphSpectrum:
    """Dimensionless FEM discretization + scale-invariant shift-invert Lanczos + short-range tail."""

    def __init__(
        self,
        graph: MetricGraph,
        num_modes: int = 32,
        length_scale_mode: Literal["median", "total"] = "median",
        shift_sigma0: float = 1e-3,
        rel_tol: float = 1e-12,
        pcg_degree_threshold: float = 12.0,
        force_pcg: bool = False,
        seed: int = 0,
    ) -> None:
        self.graph = graph
        self.num_nodes = graph.num_nodes
        self.length_scale_mode = length_scale_mode

        # 1. Pre-assembly dimensionless normalization
        if length_scale_mode == "median":
            self.L0 = float(np.median(graph.edge_lengths))
        elif length_scale_mode == "total":
            self.L0 = float(np.sum(graph.edge_lengths))
        else:
            raise ValueError(f"Unknown length_scale_mode: {length_scale_mode}")
        if self.L0 <= 0.0:
            raise ValueError("Characteristic length L0 must be positive")

        self.tilde_lengths = graph.edge_lengths / self.L0
        self.L_tilde, self.M_tilde = self._assemble_dimensionless_fem(
            self.num_nodes, graph.edges, self.tilde_lengths
        )

        # 2. Scale-invariant shift-invert Lanczos
        max_k = max(1, min(num_modes, self.num_nodes - 2))
        self.num_modes = max_k
        self.shift_sigma0 = float(shift_sigma0)
        self.rel_tol = float(rel_tol)

        shifted = (self.L_tilde + self.shift_sigma0 * self.M_tilde).tocsc()
        self.si_solver = SymmetricSparseSolver(
            shifted,
            pcg_degree_threshold=pcg_degree_threshold,
            force_pcg=force_pcg,
            pcg_tol=min(rel_tol * 0.1, 1e-12),
        )
        op_inv = spla.LinearOperator(
            (self.num_nodes, self.num_nodes),
            matvec=self.si_solver.solve,
            dtype=np.float64,
        )

        rng = np.random.default_rng(seed)
        v0 = rng.standard_normal(self.num_nodes)

        eigvals, eigvecs = spla.eigsh(
            self.L_tilde,
            k=self.num_modes,
            M=self.M_tilde,
            sigma=-self.shift_sigma0,
            which="LM",
            OPinv=op_inv,
            tol=self.rel_tol,
            v0=v0,
        )

        order = np.argsort(eigvals)
        eigvals = np.maximum(eigvals[order].astype(np.float64), 0.0)
        eigvecs = eigvecs[:, order].astype(np.float64)

        # Canonicalize eigenvector signs deterministically for invariance
        for j in range(self.num_modes):
            idx_max = int(np.argmax(np.abs(eigvecs[:, j])))
            if eigvecs[idx_max, j] < 0.0:
                eigvecs[:, j] *= -1.0

        self.eigvals = eigvals  # dimensionless lambda_tilde
        self.eigvecs = eigvecs  # M_tilde-orthonormal Phi_k, shape (N, k)
        self._M_Phi = self.M_tilde @ self.eigvecs  # cached N x k

        # Dimensionless relative eigenpair residuals
        res = np.empty(self.num_modes, dtype=np.float64)
        for j in range(self.num_modes):
            lv = self.L_tilde @ self.eigvecs[:, j]
            mv = self._M_Phi[:, j]
            num = np.linalg.norm(lv - self.eigvals[j] * mv)
            den = np.linalg.norm(lv) + (abs(self.eigvals[j]) + 1.0) * np.linalg.norm(mv) + 1e-15
            res[j] = num / den
        self.relative_residuals = res
        self.max_relative_residual = float(np.max(res))

        self._smoother_cache: Dict[Tuple[float, str, int], ShortRangeTailSmoother] = {}

    @staticmethod
    def _assemble_dimensionless_fem(
        num_nodes: int, edges: np.ndarray, tilde_lengths: np.ndarray
    ) -> Tuple[sp.csc_matrix, sp.csc_matrix]:
        u = edges[:, 0]
        v = edges[:, 1]
        inv_l = 1.0 / tilde_lengths
        rows = np.concatenate([u, v, u, v])
        cols = np.concatenate([u, v, v, u])

        vals_L = np.concatenate([inv_l, inv_l, -inv_l, -inv_l])
        L_tilde = sp.csc_matrix((vals_L, (rows, cols)), shape=(num_nodes, num_nodes))

        vals_M = np.concatenate(
            [
                tilde_lengths / 3.0,
                tilde_lengths / 3.0,
                tilde_lengths / 6.0,
                tilde_lengths / 6.0,
            ]
        )
        M_tilde = sp.csc_matrix((vals_M, (rows, cols)), shape=(num_nodes, num_nodes))
        return L_tilde, M_tilde

    def scale_kappa(self, kappa: float) -> float:
        """Convert physical kappa to dimensionless kappa_tilde = kappa * L0."""
        return float(kappa) * self.L0

    def get_tail_smoother(
        self,
        kappa_tilde: float,
        smoother: Literal["sgs", "chebyshev", "diagonal"] = "sgs",
        steps: int = 2,
    ) -> ShortRangeTailSmoother:
        key = (round(float(kappa_tilde), 12), smoother, int(steps))
        if key not in self._smoother_cache:
            A = (self.L_tilde + (float(kappa_tilde) ** 2) * self.M_tilde).tocsr()
            max_diag = float(np.max(A.diagonal()))
            tail_lmin = float((self.eigvals[-1] + float(kappa_tilde) ** 2) / max(max_diag, 1e-15))
            self._smoother_cache[key] = ShortRangeTailSmoother(
                A, smoother=smoother, steps=steps, tail_lambda_min=tail_lmin
            )
        return self._smoother_cache[key]

    def apply_P_perp_T(self, X: np.ndarray) -> np.ndarray:
        """Apply P_perp^T = I - M_tilde Phi_k Phi_k^T."""
        return X - self._M_Phi @ (self.eigvecs.T @ X)

    def apply_P_perp(self, X: np.ndarray) -> np.ndarray:
        """Apply P_perp = I - Phi_k Phi_k^T M_tilde."""
        return X - self.eigvecs @ (self._M_Phi.T @ X)

    def apply_component_covariance(
        self,
        V: np.ndarray,
        kappa_tilde: float,
        sigma: float = 1.0,
        alpha: int = 1,
        tail_smoother: Literal["sgs", "chebyshev", "diagonal"] = "sgs",
        tail_steps: int = 2,
    ) -> np.ndarray:
        """Matrix-free action K^{(r)} @ V = (K_low + K_tail) @ V."""
        if alpha not in (1, 2):
            raise ValueError("alpha must be 1 (Matern-1/2) or 2 (Matern-3/2)")
        kt = float(kappa_tilde)
        # Dimensionless 1D Whittle-Matern variance normalization
        c0 = (2.0 * kt) if alpha == 1 else (4.0 * (kt ** 3))
        scale = (float(sigma) ** 2) * c0

        # Low-frequency spectral part
        spec_weights = (self.eigvals + kt * kt) ** (-alpha)
        proj = self.eigvecs.T @ V  # (k, m) or (k,)
        if proj.ndim == 2:
            low = self.eigvecs @ (spec_weights[:, None] * proj)
        else:
            low = self.eigvecs @ (spec_weights * proj)

        # High-frequency short-range tail part
        smoother_op = self.get_tail_smoother(kt, smoother=tail_smoother, steps=tail_steps)
        w = self.apply_P_perp_T(V)
        if alpha == 1:
            w = smoother_op.apply(w)
        else:
            w = smoother_op.apply(w)
            w = self.M_tilde @ w
            w = smoother_op.apply(w)
        tail = self.apply_P_perp(w)

        return scale * (low + tail)


@dataclass(frozen=True)
class KernelComponent:
    """Single spectral Whittle-Matern kernel component on a metric graph."""

    kappa: float
    sigma: float = 1.0
    alpha: int = 1
    weight: float = 1.0
    noise_std: float = 0.05


@dataclass
class GPPosteriorState:
    """GP posterior evaluated on active sets (candidates C and reference M)."""

    mu_M: np.ndarray  # shape (N_M,)
    Sigma_CC: np.ndarray  # shape (N_C, N_C)
    Sigma_MC: np.ndarray  # shape (N_M, N_C)
    noise_var: float
    weight: float = 1.0


class EffectiveResistanceTracker:
    """Candidate-to-observed effective resistance with exact Woodbury incremental updates.

    Uses grounded dimensionless Laplacian L_tilde_g (SPD) so raw resistance
    R_eff(u, v) = L0 * (G_uu + G_vv - 2 G_uv) satisfies exact homogeneity
    R_eff^{(c)} / R_eff^{(1)} = c without forming any N x N dense matrix.
    """

    def __init__(
        self,
        spectrum: SparseMetricGraphSpectrum,
        cand_idx: np.ndarray,
        obs_idx: np.ndarray,
        ground_node: int = 0,
        pcg_degree_threshold: float = 12.0,
        force_pcg: bool = False,
    ) -> None:
        self.spectrum = spectrum
        self.L0 = spectrum.L0
        self.num_nodes = spectrum.num_nodes
        self.ground_node = int(ground_node)
        self.cand_idx = np.asarray(cand_idx, dtype=np.int64)
        self.obs_idx = list(np.asarray(obs_idx, dtype=np.int64).tolist())

        # Build strictly SPD grounded Laplacian on N - 1 nodes
        mask = np.ones(self.num_nodes, dtype=bool)
        mask[self.ground_node] = False
        self._active_map = np.flatnonzero(mask)
        self._inv_map = np.full(self.num_nodes, -1, dtype=np.int64)
        self._inv_map[self._active_map] = np.arange(self.num_nodes - 1, dtype=np.int64)

        L_g = spectrum.L_tilde[self._active_map, :][:, self._active_map].tocsc()
        self.solver = SymmetricSparseSolver(
            L_g,
            pcg_degree_threshold=pcg_degree_threshold,
            force_pcg=force_pcg,
            pcg_tol=1e-12,
        )

        # Solve G[:, u] for candidate nodes (to get diagonal G_uu and Woodbury vectors)
        # and for observed nodes (n back-solves).
        self._g_cand_diag = np.zeros(len(self.cand_idx), dtype=np.float64)
        self._g_cand_cols: Dict[int, np.ndarray] = {}
        self._compute_candidate_diagonals()

        # Maintain Schur-complement conditional variance R_tilde(u, O) and
        # conditional covariance between candidates and any new node.
        self._G_CO: np.ndarray = np.zeros((len(self.cand_idx), 0), dtype=np.float64)
        self._G_OO: np.ndarray = np.zeros((0, 0), dtype=np.float64)
        self._R_tilde_set: np.ndarray = self._g_cand_diag.copy()
        self._L_OO: Optional[np.ndarray] = None  # Cholesky of G_OO (for non-ground obs)
        self._non_ground_obs: List[int] = []
        self._ground_is_observed: bool = False

        # Compute initial pairwise resistance matrix and set resistance
        self._obs_cols: List[np.ndarray] = []
        self._obs_diag: List[float] = []
        for node in self.obs_idx:
            self._add_observed_internal(int(node))

    def _solve_green_col(self, node: int) -> np.ndarray:
        """Compute full column G[:, node] (0 at ground_node) via 1 sparse back-solve."""
        col = np.zeros(self.num_nodes, dtype=np.float64)
        pos = self._inv_map[node]
        if pos < 0:
            return col
        rhs = np.zeros(self.num_nodes - 1, dtype=np.float64)
        rhs[pos] = 1.0
        col[self._active_map] = self.solver.solve(rhs)
        return col

    def _compute_candidate_diagonals(self) -> None:
        # Compute G_uu for u in cand_idx in chunks to avoid large memory
        chunk = 64
        n_c = len(self.cand_idx)
        for start in range(0, n_c, chunk):
            end = min(n_c, start + chunk)
            nodes = self.cand_idx[start:end]
            positions = self._inv_map[nodes]
            valid = positions >= 0
            if not np.any(valid):
                continue
            valid_pos = positions[valid]
            rhs = np.zeros((self.num_nodes - 1, len(valid_pos)), dtype=np.float64)
            rhs[valid_pos, np.arange(len(valid_pos))] = 1.0
            sol = self.solver.solve(rhs)
            diag_vals = sol[valid_pos, np.arange(len(valid_pos))]
            self._g_cand_diag[start:end][valid] = diag_vals

    def _add_observed_internal(self, node: int) -> None:
        col = self._solve_green_col(node)
        self._obs_cols.append(col)
        self._obs_diag.append(float(col[node]))

        if node == self.ground_node:
            self._ground_is_observed = True
            return

        # Woodbury rank-1 update for Schur complement of G_CC given observed non-ground nodes
        g_c_new = col[self.cand_idx]
        g_new_new = float(col[node])

        if len(self._non_ground_obs) == 0:
            self._G_CO = g_c_new[:, None]
            self._G_OO = np.array([[g_new_new]], dtype=np.float64)
            self._L_OO = np.array([[np.sqrt(max(g_new_new, 1e-15))]], dtype=np.float64)
            self._R_tilde_set = np.maximum(
                self._g_cand_diag - (g_c_new ** 2) / max(g_new_new, 1e-15), 0.0
            )
        else:
            g_o_new = np.array([col[o] for o in self._non_ground_obs], dtype=np.float64)
            # Conditional covariance cov(C, new | O_prev) and var(new | O_prev)
            w = sla.solve_triangular(self._L_OO, g_o_new, lower=True)
            schur_var = max(g_new_new - float(np.dot(w, w)), 1e-15)
            # G_CO @ G_OO^{-1} @ g_o_new
            v = sla.solve_triangular(self._L_OO, self._G_CO.T, lower=True)  # (m, N_C)
            cond_cov_c_new = g_c_new - v.T @ w
            # Exact rank-1 Woodbury downdate
            self._R_tilde_set = np.maximum(
                self._R_tilde_set - (cond_cov_c_new ** 2) / schur_var, 0.0
            )

            # Update Cholesky factor L_OO incrementally
            m = self._L_OO.shape[0]
            new_L = np.zeros((m + 1, m + 1), dtype=np.float64)
            new_L[:m, :m] = self._L_OO
            new_L[m, :m] = w
            new_L[m, m] = np.sqrt(schur_var)
            self._L_OO = new_L

            self._G_CO = np.hstack([self._G_CO, g_c_new[:, None]])
            new_G_OO = np.empty((m + 1, m + 1), dtype=np.float64)
            new_G_OO[:m, :m] = self._G_OO
            new_G_OO[:m, m] = g_o_new
            new_G_OO[m, :m] = g_o_new
            new_G_OO[m, m] = g_new_new
            self._G_OO = new_G_OO

        self._non_ground_obs.append(node)

    def update_observed(self, new_node: int) -> np.ndarray:
        """Incrementally add one observed node via Woodbury rank-1 update and return R_eff(C, O)."""
        node = int(new_node)
        if node not in self.obs_idx:
            self.obs_idx.append(node)
            self._add_observed_internal(node)
        return self.set_effective_resistance()

    def pairwise_effective_resistance(self) -> np.ndarray:
        """Return pairwise R_eff(u, v) for u in cand_idx, v in obs_idx, shape (|C|, |O|)."""
        n_c = len(self.cand_idx)
        n_o = len(self.obs_idx)
        out = np.empty((n_c, n_o), dtype=np.float64)
        for j in range(n_o):
            col = self._obs_cols[j]
            g_vv = self._obs_diag[j]
            r_tilde = self._g_cand_diag + g_vv - 2.0 * col[self.cand_idx]
            out[:, j] = self.L0 * np.maximum(r_tilde, 0.0)
        return out

    def set_effective_resistance(self) -> np.ndarray:
        """Return effective resistance R_eff(u, O) from each candidate u to grounded set O.

        Defined when ground_node is included in O (or grounded at ground_node + O).
        """
        return self.L0 * self._R_tilde_set.copy()


class MatrixFreeMetricGraphGP:
    """Matrix-free Gaussian Process on a metric graph with explicit multi-quadrature semantics."""

    def __init__(
        self,
        spectrum: SparseMetricGraphSpectrum,
        components: Sequence[KernelComponent],
        quadrature_mode: Literal["kernel_sum", "hyperparameter_marginalization"] = "kernel_sum",
        tail_smoother: Literal["sgs", "chebyshev", "diagonal"] = "sgs",
        tail_steps: int = 2,
        noise_std: float = 0.05,
        chunk_size: int = 64,
    ) -> None:
        if len(components) == 0:
            raise ValueError("components must be non-empty")
        if quadrature_mode not in ("kernel_sum", "hyperparameter_marginalization"):
            raise ValueError(f"Unknown quadrature_mode: {quadrature_mode}")

        self.spectrum = spectrum
        self.components = list(components)
        self.quadrature_mode = quadrature_mode
        self.tail_smoother = tail_smoother
        self.tail_steps = int(tail_steps)
        self.noise_std = float(noise_std)
        self.chunk_size = int(chunk_size)

        # Normalize weights in hyperparameter_marginalization mode
        raw_w = np.array([c.weight for c in self.components], dtype=np.float64)
        if np.any(raw_w <= 0.0):
            raise ValueError("All component weights must be strictly positive")
        if quadrature_mode == "hyperparameter_marginalization":
            self.weights = raw_w / np.sum(raw_w)
        else:
            self.weights = raw_w

        self._obs_idx: np.ndarray = np.empty(0, dtype=np.int64)
        self._obs_y: np.ndarray = np.empty(0, dtype=np.float64)
        self._chol_factors: List[np.ndarray] = []
        self._alpha_vecs: List[np.ndarray] = []

    def _apply_kernel_block(
        self, V: np.ndarray, component_idx: Optional[int] = None
    ) -> np.ndarray:
        """Apply matrix-free prior covariance K @ V for one component or kernel_sum."""
        if component_idx is not None:
            comp = self.components[component_idx]
            kt = self.spectrum.scale_kappa(comp.kappa)
            return self.spectrum.apply_component_covariance(
                V,
                kappa_tilde=kt,
                sigma=comp.sigma,
                alpha=comp.alpha,
                tail_smoother=self.tail_smoother,
                tail_steps=self.tail_steps,
            )

        out = np.zeros_like(V, dtype=np.float64)
        for w, comp in zip(self.weights, self.components):
            kt = self.spectrum.scale_kappa(comp.kappa)
            out += w * self.spectrum.apply_component_covariance(
                V,
                kappa_tilde=kt,
                sigma=comp.sigma,
                alpha=comp.alpha,
                tail_smoother=self.tail_smoother,
                tail_steps=self.tail_steps,
            )
        return out

    def prior_covariance_submatrix(
        self,
        row_idx: np.ndarray,
        col_idx: np.ndarray,
        component_idx: Optional[int] = None,
    ) -> np.ndarray:
        """Compute K[row_idx, col_idx] matrix-free in chunks without forming N x N arrays."""
        rows = np.asarray(row_idx, dtype=np.int64)
        cols = np.asarray(col_idx, dtype=np.int64)
        n_r = len(rows)
        n_c = len(cols)
        out = np.empty((n_r, n_c), dtype=np.float64)
        N = self.spectrum.num_nodes

        for start in range(0, n_c, self.chunk_size):
            end = min(n_c, start + self.chunk_size)
            c_slice = cols[start:end]
            m = len(c_slice)
            E = np.zeros((N, m), dtype=np.float64)
            E[c_slice, np.arange(m)] = 1.0
            KV = self._apply_kernel_block(E, component_idx=component_idx)
            out[:, start:end] = KV[rows, :]

        if rows.shape == cols.shape and np.array_equal(rows, cols):
            out = 0.5 * (out + out.T)
        return out

    def fit(self, obs_idx: Sequence[int], obs_y: Sequence[float]) -> "MatrixFreeMetricGraphGP":
        """Condition GP posterior(s) on observations (obs_idx, obs_y)."""
        self._obs_idx = np.asarray(obs_idx, dtype=np.int64)
        self._obs_y = np.asarray(obs_y, dtype=np.float64)
        n = len(self._obs_idx)
        self._chol_factors = []
        self._alpha_vecs = []

        if self.quadrature_mode == "kernel_sum":
            if n == 0:
                self._chol_factors.append(np.zeros((0, 0), dtype=np.float64))
                self._alpha_vecs.append(np.zeros(0, dtype=np.float64))
            else:
                K_oo = self.prior_covariance_submatrix(self._obs_idx, self._obs_idx)
                K_oo[np.diag_indices(n)] += self.noise_std ** 2 + 1e-10
                L_oo = sla.cholesky(K_oo, lower=True)
                alpha = sla.cho_solve((L_oo, True), self._obs_y)
                self._chol_factors.append(L_oo)
                self._alpha_vecs.append(alpha)
        else:
            for r, comp in enumerate(self.components):
                if n == 0:
                    self._chol_factors.append(np.zeros((0, 0), dtype=np.float64))
                    self._alpha_vecs.append(np.zeros(0, dtype=np.float64))
                else:
                    K_oo = self.prior_covariance_submatrix(
                        self._obs_idx, self._obs_idx, component_idx=r
                    )
                    K_oo[np.diag_indices(n)] += comp.noise_std ** 2 + 1e-10
                    L_oo = sla.cholesky(K_oo, lower=True)
                    alpha = sla.cho_solve((L_oo, True), self._obs_y)
                    self._chol_factors.append(L_oo)
                    self._alpha_vecs.append(alpha)
        return self

    def _posterior_single(
        self,
        cand_idx: np.ndarray,
        ref_idx: np.ndarray,
        model_idx: int,
        component_idx: Optional[int],
        noise_var: float,
        weight: float,
    ) -> GPPosteriorState:
        # Build union active set A = unique(C U M) so each node is evaluated once
        active, inv = np.unique(
            np.concatenate([cand_idx, ref_idx]), return_inverse=True
        )
        n_c = len(cand_idx)
        c_pos = inv[:n_c]
        m_pos = inv[n_c:]

        K_AA = self.prior_covariance_submatrix(active, active, component_idx=component_idx)

        n_obs = len(self._obs_idx)
        if n_obs > 0:
            K_AO = self.prior_covariance_submatrix(
                active, self._obs_idx, component_idx=component_idx
            )
            L_oo = self._chol_factors[model_idx]
            alpha = self._alpha_vecs[model_idx]
            mu_A = K_AO @ alpha
            V = sla.solve_triangular(L_oo, K_AO.T, lower=True)
            Sigma_AA = K_AA - V.T @ V
            Sigma_AA = 0.5 * (Sigma_AA + Sigma_AA.T)
        else:
            mu_A = np.zeros(len(active), dtype=np.float64)
            Sigma_AA = K_AA

        mu_M = mu_A[m_pos]
        Sigma_CC = Sigma_AA[np.ix_(c_pos, c_pos)]
        Sigma_MC = Sigma_AA[np.ix_(m_pos, c_pos)]
        # Ensure numerical PSD diagonal
        diag_cc = np.diag(Sigma_CC)
        if np.any(diag_cc < 0.0):
            Sigma_CC = Sigma_CC.copy()
            Sigma_CC[np.diag_indices(n_c)] = np.maximum(diag_cc, 1e-12)

        return GPPosteriorState(
            mu_M=mu_M,
            Sigma_CC=Sigma_CC,
            Sigma_MC=Sigma_MC,
            noise_var=noise_var,
            weight=weight,
        )

    def posterior_on_active_set(
        self, cand_idx: Sequence[int], ref_idx: Sequence[int]
    ) -> List[GPPosteriorState]:
        """Return list of weighted GPPosteriorState(s) on (cand_idx, ref_idx)."""
        c_arr = np.asarray(cand_idx, dtype=np.int64)
        m_arr = np.asarray(ref_idx, dtype=np.int64)

        if self.quadrature_mode == "kernel_sum":
            return [
                self._posterior_single(
                    c_arr,
                    m_arr,
                    model_idx=0,
                    component_idx=None,
                    noise_var=self.noise_std ** 2,
                    weight=1.0,
                )
            ]

        states: List[GPPosteriorState] = []
        for r, (w, comp) in enumerate(zip(self.weights, self.components)):
            states.append(
                self._posterior_single(
                    c_arr,
                    m_arr,
                    model_idx=r,
                    component_idx=r,
                    noise_var=comp.noise_std ** 2,
                    weight=float(w),
                )
            )
        return states

    def build_effective_resistance_tracker(
        self,
        cand_idx: Sequence[int],
        obs_idx: Optional[Sequence[int]] = None,
        ground_node: int = 0,
        pcg_degree_threshold: float = 12.0,
        force_pcg: bool = False,
    ) -> EffectiveResistanceTracker:
        obs = self._obs_idx if obs_idx is None else np.asarray(obs_idx, dtype=np.int64)
        return EffectiveResistanceTracker(
            spectrum=self.spectrum,
            cand_idx=np.asarray(cand_idx, dtype=np.int64),
            obs_idx=obs,
            ground_node=ground_node,
            pcg_degree_threshold=pcg_degree_threshold,
            force_pcg=force_pcg,
        )


@dataclass
class SwapRecord:
    round_idx: int
    removed_cand: int
    added_cand: int
    kg_in_before: float
    kg_in_after: float
    kg_oos_before: float
    kg_oos_after: float


@dataclass
class BatchKGResult:
    selected_cand_indices: List[int]
    selected_nodes: Optional[List[int]]
    greedy_cand_indices: List[int]
    greedy_kg_in: float
    greedy_kg_oos: float
    final_kg_in: float
    final_kg_oos: float
    swap_history: List[SwapRecord] = field(default_factory=list)

    @property
    def n_swaps_accepted(self) -> int:
        return len(self.swap_history)


class IncrementalBatchKGOptimizer:
    """Vectorized Full Rank-1 Incremental Greedy + Canonical 1-Swap with Independent OOS QMC."""

    def __init__(
        self,
        n_qmc_in: int = 128,
        n_qmc_oos: int = 256,
        chunk_size: int = 32,
        max_swap_rounds: int = 3,
        swap_top_k: int = 8,
        in_tol: float = 1e-9,
        oos_tol: float = 0.0,
        seed: int = 42,
    ) -> None:
        self.n_qmc_in = int(n_qmc_in)
        self.n_qmc_oos = int(n_qmc_oos)
        self.chunk_size = int(chunk_size)
        self.max_swap_rounds = int(max_swap_rounds)
        self.swap_top_k = int(swap_top_k)
        self.in_tol = float(in_tol)
        self.oos_tol = float(oos_tol)
        self.seed = int(seed)

    @staticmethod
    def _generate_antithetic_sobol_normals(q: int, n_samples: int, seed: int) -> np.ndarray:
        """Generate antithetic scrambled Sobol standard normals of shape (q, n_samples)."""
        half = max(1, n_samples // 2)
        pow2 = 1 << int(np.ceil(np.log2(half)))
        engine = Sobol(d=q, scramble=True, seed=seed)
        u = engine.random(pow2)[:half]  # (half, q)
        u = np.clip(u, 1e-6, 1.0 - 1e-6)
        z_half = norm.ppf(u).T  # (q, half)
        z = np.hstack([z_half, -z_half])  # (q, 2 * half)
        if z.shape[1] < n_samples:
            extra = norm.ppf(np.clip(engine.random(1), 1e-6, 1.0 - 1e-6)).T
            z = np.hstack([z, extra])
        return z[:, :n_samples].astype(np.float64)

    @staticmethod
    def evaluate_batch_kg(
        batch_indices: Sequence[int],
        posteriors: Sequence[GPPosteriorState],
        Z: np.ndarray,
    ) -> float:
        """Evaluate canonical-order QMC q-KG for batch_indices (always sorted ascending)."""
        canon = sorted(int(i) for i in batch_indices)
        q = len(canon)
        if q == 0:
            return 0.0
        Z_q = Z[:q, :]  # (q, S)
        total_kg = 0.0
        for st in posteriors:
            base_max = float(np.max(st.mu_M))
            S_BB = st.Sigma_CC[np.ix_(canon, canon)].copy()
            S_BB[np.diag_indices(q)] += st.noise_var + 1e-12
            L_BB = sla.cholesky(S_BB, lower=True)
            # L_MB = Sigma_MB @ L_BB^{-T}
            S_MB = st.Sigma_MC[:, canon]
            L_MB = sla.solve_triangular(L_BB, S_MB.T, lower=True).T  # (N_M, q)
            U = st.mu_M[:, None] + L_MB @ Z_q  # (N_M, S)
            kg_r = float(np.mean(np.max(U, axis=0))) - base_max
            total_kg += st.weight * kg_r
        return total_kg

    def _score_all_candidates_rank1(
        self,
        unselected: np.ndarray,
        states_U: List[np.ndarray],
        states_SCC: List[np.ndarray],
        states_SMC: List[np.ndarray],
        posteriors: Sequence[GPPosteriorState],
        z_vec: np.ndarray,
    ) -> np.ndarray:
        """Vectorized full evaluation of all unselected candidates via Rank-1 update."""
        n_cand = len(unselected)
        scores = np.zeros(n_cand, dtype=np.float64)

        for st, U, S_CC, S_MC in zip(posteriors, states_U, states_SCC, states_SMC):
            base_max = float(np.max(st.mu_M))
            diag_u = np.maximum(np.diag(S_CC)[unselected] + st.noise_var, 1e-12)
            inv_sqrt = 1.0 / np.sqrt(diag_u)
            ell_all = S_MC[:, unselected] * inv_sqrt[None, :]  # (N_M, n_cand)

            comp_scores = np.empty(n_cand, dtype=np.float64)
            for start in range(0, n_cand, self.chunk_size):
                end = min(n_cand, start + self.chunk_size)
                # (chunk, N_M, S)
                ell_chunk = ell_all[:, start:end].T  # (chunk, N_M)
                cand_U = U[None, :, :] + ell_chunk[:, :, None] * z_vec[None, None, :]
                comp_scores[start:end] = np.mean(np.max(cand_U, axis=1), axis=1) - base_max

            scores += st.weight * comp_scores

        return scores

    def _conditional_state_for_subset(
        self,
        subset: Sequence[int],
        posteriors: Sequence[GPPosteriorState],
        Z_sub: np.ndarray,
    ) -> Tuple[List[np.ndarray], List[np.ndarray], List[np.ndarray]]:
        """Compute exact residual (U, Sigma_CC, Sigma_MC) conditioned on canonically sorted subset."""
        canon = sorted(int(i) for i in subset)
        k = len(canon)
        states_U: List[np.ndarray] = []
        states_SCC: List[np.ndarray] = []
        states_SMC: List[np.ndarray] = []

        for st in posteriors:
            if k == 0:
                states_U.append(np.repeat(st.mu_M[:, None], Z_sub.shape[1], axis=1))
                states_SCC.append(st.Sigma_CC.copy())
                states_SMC.append(st.Sigma_MC.copy())
                continue
            S_BB = st.Sigma_CC[np.ix_(canon, canon)].copy()
            S_BB[np.diag_indices(k)] += st.noise_var + 1e-12
            L_BB = sla.cholesky(S_BB, lower=True)

            S_BC = st.Sigma_CC[canon, :]  # (k, N_C)
            S_MB = st.Sigma_MC[:, canon]  # (N_M, k)
            V_C = sla.solve_triangular(L_BB, S_BC, lower=True)  # (k, N_C)
            L_MB = sla.solve_triangular(L_BB, S_MB.T, lower=True).T  # (N_M, k)

            U = st.mu_M[:, None] + L_MB @ Z_sub[:k, :]
            res_SCC = st.Sigma_CC - V_C.T @ V_C
            res_SMC = st.Sigma_MC - L_MB @ V_C
            states_U.append(U)
            states_SCC.append(res_SCC)
            states_SMC.append(res_SMC)

        return states_U, states_SCC, states_SMC

    def select_batch(
        self,
        posteriors: Union[GPPosteriorState, Sequence[GPPosteriorState]],
        batch_size: int,
        cand_nodes: Optional[Sequence[int]] = None,
    ) -> BatchKGResult:
        """Select a batch of size q via full vectorized Rank-1 greedy + canonical 1-Swap."""
        if isinstance(posteriors, GPPosteriorState):
            post_list = [posteriors]
        else:
            post_list = list(posteriors)
        if len(post_list) == 0:
            raise ValueError("posteriors must be non-empty")

        n_c = post_list[0].Sigma_CC.shape[0]
        q = min(int(batch_size), n_c)
        if q <= 0:
            raise ValueError("batch_size must be positive")

        Z_in = self._generate_antithetic_sobol_normals(q, self.n_qmc_in, seed=self.seed)
        Z_oos = self._generate_antithetic_sobol_normals(
            q, self.n_qmc_oos, seed=self.seed + 10007
        )

        # Phase 1: Full vectorized Rank-1 incremental greedy (NO CELF pruning)
        states_U = [
            np.repeat(st.mu_M[:, None], self.n_qmc_in, axis=1) for st in post_list
        ]
        states_SCC = [st.Sigma_CC.copy() for st in post_list]
        states_SMC = [st.Sigma_MC.copy() for st in post_list]

        selected_mask = np.zeros(n_c, dtype=bool)
        selected: List[int] = []

        for t in range(q):
            unselected = np.flatnonzero(~selected_mask)
            scores = self._score_all_candidates_rank1(
                unselected, states_U, states_SCC, states_SMC, post_list, Z_in[t]
            )
            # Deterministic argmax (first index on ties)
            best_pos = int(np.argmax(scores))
            c_star = int(unselected[best_pos])
            selected.append(c_star)
            selected_mask[c_star] = True

            # Rank-1 Cholesky/Schur update for each posterior model
            for r, st in enumerate(post_list):
                denom = max(float(states_SCC[r][c_star, c_star]) + st.noise_var, 1e-12)
                inv_sd = 1.0 / np.sqrt(denom)
                v_C = states_SCC[r][:, c_star] * inv_sd
                v_M = states_SMC[r][:, c_star] * inv_sd
                states_SCC[r] -= np.outer(v_C, v_C)
                states_SMC[r] -= np.outer(v_M, v_C)
                states_U[r] += np.outer(v_M, Z_in[t])

        greedy_canon = sorted(selected)
        current_batch = list(greedy_canon)
        current_kg_in = self.evaluate_batch_kg(current_batch, post_list, Z_in)
        current_kg_oos = self.evaluate_batch_kg(current_batch, post_list, Z_oos)
        greedy_kg_in = current_kg_in
        greedy_kg_oos = current_kg_oos

        # Phase 2: Canonical 1-Swap with independent out-of-sample QMC verification
        swap_history: List[SwapRecord] = []
        if q < n_c and self.max_swap_rounds > 0:
            for round_idx in range(self.max_swap_rounds):
                improved_in_round = False
                for slot in range(q):
                    removed = current_batch[slot]
                    subset = [c for idx, c in enumerate(current_batch) if idx != slot]
                    in_batch_mask = np.zeros(n_c, dtype=bool)
                    in_batch_mask[current_batch] = True
                    unselected = np.flatnonzero(~in_batch_mask)
                    if len(unselected) == 0:
                        continue

                    # Screen all unselected candidates with vectorized rank-1 on (q-1) subset
                    s_U, s_SCC, s_SMC = self._conditional_state_for_subset(
                        subset, post_list, Z_in
                    )
                    screen_scores = self._score_all_candidates_rank1(
                        unselected, s_U, s_SCC, s_SMC, post_list, Z_in[q - 1]
                    )
                    top_k = min(self.swap_top_k, len(unselected))
                    top_local = np.argsort(-screen_scores)[:top_k]

                    best_cand: Optional[int] = None
                    best_kg_in = current_kg_in
                    best_kg_oos = current_kg_oos

                    for loc in top_local:
                        cand = int(unselected[loc])
                        trial_batch = sorted(subset + [cand])
                        kg_in_trial = self.evaluate_batch_kg(trial_batch, post_list, Z_in)
                        if kg_in_trial > best_kg_in + self.in_tol:
                            kg_oos_trial = self.evaluate_batch_kg(
                                trial_batch, post_list, Z_oos
                            )
                            # Accept only when out-of-sample independent QMC net gain > oos_tol
                            if kg_oos_trial > current_kg_oos + self.oos_tol:
                                best_cand = cand
                                best_kg_in = kg_in_trial
                                best_kg_oos = kg_oos_trial

                    if best_cand is not None:
                        swap_history.append(
                            SwapRecord(
                                round_idx=round_idx,
                                removed_cand=removed,
                                added_cand=best_cand,
                                kg_in_before=current_kg_in,
                                kg_in_after=best_kg_in,
                                kg_oos_before=current_kg_oos,
                                kg_oos_after=best_kg_oos,
                            )
                        )
                        current_batch = sorted(subset + [best_cand])
                        current_kg_in = best_kg_in
                        current_kg_oos = best_kg_oos
                        improved_in_round = True

                if not improved_in_round:
                    break

        selected_nodes = (
            [int(cand_nodes[i]) for i in current_batch]
            if cand_nodes is not None
            else None
        )

        return BatchKGResult(
            selected_cand_indices=current_batch,
            selected_nodes=selected_nodes,
            greedy_cand_indices=greedy_canon,
            greedy_kg_in=greedy_kg_in,
            greedy_kg_oos=greedy_kg_oos,
            final_kg_in=current_kg_in,
            final_kg_oos=current_kg_oos,
            swap_history=swap_history,
        )
