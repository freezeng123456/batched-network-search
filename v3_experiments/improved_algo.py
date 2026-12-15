"""
10_batched-network-search (v3):
Strictly Positive-Definite Kirchhoff Whittle-Matern Graph GP &
Noise-Adaptive Lookahead Batch Knowledge Gradient (LA-KG-GP).

Preserves all v2 P0/P1 mathematical guarantees:
  1. Unique-vertex metric graph discretization (all hubs & leaf endpoints).
  2. Exact P1-FEM Kirchhoff stiffness S and mass M, with strictly SPD
     Whittle-Matern SPDE covariance K_raw = (P^{-1} M)^{alpha-1} P^{-1}
     (unit diagonal, hard-asserted min_eig(K) > 1e-10, ZERO clipping).

Upgrades v2 -> v3 to directly target Simple Regret / Recommendation Loss:
  - Diagnosed v2 ROB-TTTS-GP failure modes:
      (a) Sparse, frozen 96-sample MC p_opt spikes on dense metric graphs;
      (b) Fixed 35% Max-Var Batch 1 over-allocates to 1-sided leaf tips
          and under-resolves the global landscape at sigma >= 1.0;
      (c) Pointwise p_opt * std ignores cross-node covariance and fails to
          optimize expected improvement of the posterior maximum.
  - v3 Algorithm (LA-KG-GP):
      (1) Noise-adaptive 3-batch schedule b1(sigma) smoothly increases
          initial exploration from ~36% (sigma=0.35) to ~45% (sigma=2.0).
      (2) Midpoint-centered equal arc-length Batch 1 minimizes 1D covering
          radius without wasting samples on boundary leaf tips.
      (3) Batches 2 & 3 use Deterministic Remaining-Budget Lookahead
          Knowledge Gradient (11-pt Gauss-Hermite quadrature + Kriging
          Believer Schur-complement updates) over a mesh-invariant active
          contender set (uniform arc-length grid + top-UCB peaks), smoothly
          converging to exact 1-step Bayes-optimal KG at the final query.
"""
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.linalg import cho_factor, cho_solve

# Precompute 11-point Gauss-Hermite nodes and weights for Z ~ N(0, 1)
_GH_X, _GH_W = hermgauss(11)
_GH_Z = _GH_X * np.sqrt(2.0)
_GH_P = _GH_W / np.sqrt(np.pi)


def build_metric_graph_spde(edges, ppu=32, kappa=2.5, alpha=3):
    """
    Constructs a metric graph with unique vertices (including all hubs and
    leaves) and its exact P1-FEM Kirchhoff Whittle-Matern SPDE correlation
    matrix K (unit diagonal, strictly positive definite).
    """
    verts = sorted({u for u, v, _ in edges} | {v for u, v, _ in edges})
    v_to_idx = {v: i for i, v in enumerate(verts)}
    n_nodes = len(verts)

    segments = []  # (i, j, h)
    edge_paths = []
    for u, v, length in edges:
        m = max(2, int(round(length * ppu)))
        h = float(length) / m
        path = [v_to_idx[u]]
        for _ in range(m - 1):
            path.append(n_nodes)
            n_nodes += 1
        path.append(v_to_idx[v])
        edge_paths.append((path, length))
        for k in range(m):
            segments.append((path[k], path[k + 1], h))

    # Assemble exact P1-FEM mass M and Kirchhoff stiffness S
    M = np.zeros((n_nodes, n_nodes), dtype=np.float64)
    S = np.zeros((n_nodes, n_nodes), dtype=np.float64)
    for i, j, h in segments:
        inv_h = 1.0 / h
        S[i, i] += inv_h
        S[j, j] += inv_h
        S[i, j] -= inv_h
        S[j, i] -= inv_h

        m_diag = h / 3.0
        m_off = h / 6.0
        M[i, i] += m_diag
        M[j, j] += m_diag
        M[i, j] += m_off
        M[j, i] += m_off

    P = (kappa ** 2) * M + S
    c_fac = cho_factor(P, lower=True)
    # Build K_raw = (P^{-1} M)^{alpha-1} P^{-1} (strictly SPD)
    K_raw = cho_solve(c_fac, np.eye(n_nodes))
    for _ in range(alpha - 1):
        K_raw = cho_solve(c_fac, M @ K_raw)
    K_raw = 0.5 * (K_raw + K_raw.T)

    # Normalize marginal variance to 1.0
    d = np.sqrt(np.diag(K_raw))
    K = K_raw / np.outer(d, d)
    K = 0.5 * (K + K.T)

    min_eig = float(np.linalg.eigvalsh(K)[0])
    assert min_eig > 1e-10, f"Kernel not strictly PD! min_eig={min_eig}"

    # Arc-length ordered traversal list (unique nodes)
    seen = set()
    arc_order = []
    for path, _ in edge_paths:
        for idx in path:
            if idx not in seen:
                seen.add(idx)
                arc_order.append(idx)

    return K, {
        "n_nodes": n_nodes,
        "min_eig": min_eig,
        "arc_order": np.asarray(arc_order, dtype=int),
    }


def get_topology_edges(name):
    if name == "asymmetric":
        # Asymmetric tree: one long arm + three short branches
        return [(0, 1, 2.5), (1, 2, 0.5), (1, 3, 0.6), (0, 4, 0.4)]
    if name == "star5":
        # 5-arm symmetric star
        return [(0, i, 0.8) for i in range(1, 6)]
    if name == "cycle_network":
        # Cycle with 2 attached spokes (tests non-tree topology)
        return [
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (3, 0, 1.0),
            (0, 4, 0.5),
            (2, 5, 0.5),
        ]
    raise ValueError(f"Unknown topology: {name}")


def gp_posterior(K, obs_idx, obs_y, noise_std):
    """Exact GP posterior mean and covariance given observations."""
    n = K.shape[0]
    if len(obs_idx) == 0:
        return np.zeros(n), K.copy()
    idx = np.asarray(obs_idx, dtype=int)
    y = np.asarray(obs_y, dtype=float)
    K_oo = K[np.ix_(idx, idx)] + (noise_std ** 2 + 1e-10) * np.eye(len(idx))
    c_fac = cho_factor(K_oo, lower=True)
    alpha = cho_solve(c_fac, y)
    K_no = K[:, idx]
    mu = K_no @ alpha
    V = cho_solve(c_fac, K_no.T)
    cov = K - K_no @ V
    cov = 0.5 * (cov + cov.T)
    return mu, cov


def _fantasy_var_update(cov, idx, noise_std):
    """Rank-1 Kriging Believer Schur-complement covariance update."""
    col = cov[:, idx]
    denom = cov[idx, idx] + noise_std ** 2 + 1e-10
    cov_new = cov - np.outer(col, col) / denom
    return 0.5 * (cov_new + cov_new.T)


def _select_max_var_batch(cov, b_size, noise_std):
    """Greedy D-optimal / max-posterior-variance space-filling batch."""
    cur_cov = cov.copy()
    chosen = []
    for _ in range(b_size):
        idx = int(np.argmax(np.diag(cur_cov)))
        chosen.append(idx)
        cur_cov = _fantasy_var_update(cur_cov, idx, noise_std)
    return chosen


def run_static_equal(K, arc_order, f_true, noise_std, budget, rng):
    """Baseline 1: Single-batch static equal arc-length sampling."""
    pos = np.linspace(0, len(arc_order) - 1, budget, dtype=int)
    idx = arc_order[pos]
    y = f_true[idx] + rng.normal(0.0, noise_std, size=budget)
    mu, _ = gp_posterior(K, idx, y, noise_std)
    rec = int(np.argmax(mu))
    return float(np.max(f_true) - f_true[rec])


def run_two_stage_equal(K, arc_order, f_true, noise_std, budget, rng):
    """
    Baseline 2: Two-stage adaptive equal-spacing:
      - Batch 1 (50% budget): equal arc-length grid.
      - Batch 2 (50% budget): posterior-focused equal-spacing on top-25% UCB.
    """
    b1 = budget // 2
    b2 = budget - b1
    pos1 = np.linspace(0, len(arc_order) - 1, b1, dtype=int)
    obs_idx = list(arc_order[pos1])
    obs_y = list(f_true[obs_idx] + rng.normal(0.0, noise_std, size=b1))

    mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    std = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    ucb = mu + 1.5 * std
    thresh = np.quantile(ucb, 0.75)
    active = [idx for idx in arc_order if ucb[idx] >= thresh]
    if len(active) < b2:
        active = list(np.argsort(-ucb)[: max(b2, 1)])
    pos2 = np.linspace(0, len(active) - 1, b2, dtype=int)
    b2_idx = [int(active[p]) for p in pos2]
    b2_y = list(f_true[b2_idx] + rng.normal(0.0, noise_std, size=b2))

    obs_idx.extend(b2_idx)
    obs_y.extend(b2_y)
    mu_fin, _ = gp_posterior(K, obs_idx, obs_y, noise_std)
    rec = int(np.argmax(mu_fin))
    return float(np.max(f_true) - f_true[rec])


def run_batched_gp_ucb(K, f_true, noise_std, budget, rng):
    """Baseline 3: Standard 3-Batch GP-UCB with Kriging Believer."""
    b1 = int(round(0.40 * budget))
    b2 = int(round(0.35 * budget))
    b3 = budget - b1 - b2
    obs_idx, obs_y = [], []

    _, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    batch = _select_max_var_batch(cov, b1, noise_std)
    obs_idx.extend(batch)
    obs_y.extend(f_true[batch] + rng.normal(0.0, noise_std, size=b1))

    for b_size, beta in [(b2, 2.0), (b3, 1.5)]:
        mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
        cur_cov = cov.copy()
        batch = []
        for _ in range(b_size):
            std = np.sqrt(np.maximum(np.diag(cur_cov), 1e-12))
            idx = int(np.argmax(mu + beta * std))
            batch.append(idx)
            cur_cov = _fantasy_var_update(cur_cov, idx, noise_std)
        obs_idx.extend(batch)
        obs_y.extend(f_true[batch] + rng.normal(0.0, noise_std, size=b_size))

    mu_fin, _ = gp_posterior(K, obs_idx, obs_y, noise_std)
    rec = int(np.argmax(mu_fin))
    return float(np.max(f_true) - f_true[rec])


def run_rob_ttts_gp(K, f_true, noise_std, budget, rng, n_ts=96):
    """
    Baseline 4 (v2): Recommendation-Oriented Batched Graph GP
    (MaxVar + Batched TTTS-PE). Retained verbatim from v2 for ablation.
    """
    b1 = int(round(0.35 * budget))
    b2 = int(round(0.35 * budget))
    b3 = budget - b1 - b2
    n = K.shape[0]
    obs_idx, obs_y = [], []

    _, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    batch = _select_max_var_batch(cov, b1, noise_std)
    obs_idx.extend(batch)
    obs_y.extend(f_true[batch] + rng.normal(0.0, noise_std, size=b1))

    for b_size, power_p in [(b2, 0.5), (b3, 1.0)]:
        mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
        L_post = np.linalg.cholesky(cov + 1e-9 * np.eye(n))
        samples = mu[:, None] + L_post @ rng.standard_normal((n, n_ts))
        winners = np.argmax(samples, axis=0)
        p_opt = np.bincount(winners, minlength=n).astype(np.float64) / n_ts
        if power_p < 1.0:
            p_opt = p_opt + 1e-3

        cur_cov = cov.copy()
        batch = []
        for _ in range(b_size):
            std = np.sqrt(np.maximum(np.diag(cur_cov), 1e-12))
            score = (p_opt ** power_p) * std
            idx = int(np.argmax(score))
            batch.append(idx)
            cur_cov = _fantasy_var_update(cur_cov, idx, noise_std)
        obs_idx.extend(batch)
        obs_y.extend(f_true[batch] + rng.normal(0.0, noise_std, size=b_size))

    mu_fin, _ = gp_posterior(K, obs_idx, obs_y, noise_std)
    rec = int(np.argmax(mu_fin))
    return float(np.max(f_true) - f_true[rec])


def _build_mesh_invariant_active_set(mu, cov, arc_order, max_grid=44, top_ucb=20):
    """
    Constructs a mesh-invariant active contender set A for the inner max of KG:
    unions a uniform arc-length strided grid (prevents dropping secondary
    branches on fine meshes like ppu=64) with the top-UCB local contenders.
    """
    n = len(mu)
    if n <= max_grid + top_ucb:
        return np.arange(n, dtype=int)
    pos = np.linspace(0, len(arc_order) - 1, max_grid, dtype=int)
    grid_idx = arc_order[pos]
    std = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    ucb = mu + 2.5 * std
    top_idx = np.argpartition(-ucb, top_ucb - 1)[:top_ucb]
    return np.unique(np.concatenate([grid_idx, top_idx]))


def _select_lookahead_kg_batch(
    mu,
    cov,
    arc_order,
    b_size,
    noise_std,
    rem_after_batch=0,
    la_power=0.35,
):
    """
    Deterministic Remaining-Budget Lookahead Knowledge Gradient (LA-KG) using
    11-point Gauss-Hermite quadrature and Kriging Believer Schur-complement
    covariance updates.

    At step t (0..b_size-1), remaining evaluations including the current query
    is rem = (b_size - t) + rem_after_batch. The effective lookahead noise is
        sigma_eff = noise_std / (rem ** la_power),
    which prevents myopic 1-step KG from under-exploring under high noise
    (sigma >= 1.0) while smoothly converging to exact Bayes-optimal 1-step KG
    at the final query (rem = 1 => sigma_eff = noise_std).
    """
    n = len(mu)
    active = _build_mesh_invariant_active_set(mu, cov, arc_order)
    mu_A = mu[active]

    cur_cov = cov.copy()
    chosen = []
    for step in range(b_size):
        rem = (b_size - step) + rem_after_batch
        eff_noise2 = (noise_std ** 2) / (rem ** (2.0 * la_power)) + 1e-10
        denom = np.sqrt(np.maximum(np.diag(cur_cov), 0.0) + eff_noise2)
        C_A = cur_cov[active, :] / denom[None, :]

        best_val = -np.inf
        best_q = 0
        chunk = 64
        for start in range(0, n, chunk):
            end = min(n, start + chunk)
            vals_z = (
                mu_A[None, :, None]
                + C_A[:, start:end].T[:, :, None] * _GH_Z[None, None, :]
            )
            kg = vals_z.max(axis=1) @ _GH_P
            loc = int(np.argmax(kg))
            if kg[loc] > best_val:
                best_val = float(kg[loc])
                best_q = start + loc
        chosen.append(best_q)
        cur_cov = _fantasy_var_update(cur_cov, best_q, noise_std)
    return chosen


def run_lakg_gp(K, arc_order, f_true, noise_std, budget, rng, la_power=0.35):
    """
    Ours (v3): Noise-Adaptive Lookahead Batch Knowledge Gradient Graph GP
    (LA-KG-GP).
      - Batch 1: Noise-adaptive fraction b1(sigma) in [36%, 45%] placed via
        midpoint-centered equal arc-length design (optimal 1D covering radius,
        zero wasted boundary leaf tips).
      - Batch 2: Remaining-budget Lookahead KG (rem_after_batch = b3) balancing
        exploration of uncertain branches and resolution of leading peaks.
      - Batch 3: Final-batch Lookahead KG (rem_after_batch = 0) focusing on
        high-posterior contenders and converging to exact 1-step Bayes-optimal
        simple-regret minimization on the final query.
    """
    frac1 = 0.33 + 0.14 * (noise_std ** 2) / (noise_std ** 2 + 0.5)
    b1 = int(round(frac1 * budget))
    b2 = (budget - b1) // 2
    b3 = budget - b1 - b2

    obs_idx, obs_y = [], []

    # Batch 1: Midpoint-centered equal arc-length design
    pos = np.floor(((np.arange(b1) + 0.5) / b1) * len(arc_order)).astype(int)
    pos = np.clip(pos, 0, len(arc_order) - 1)
    batch1 = [int(arc_order[p]) for p in pos]
    obs_idx.extend(batch1)
    obs_y.extend(f_true[batch1] + rng.normal(0.0, noise_std, size=b1))

    # Batch 2: Remaining-budget Lookahead KG
    mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    batch2 = _select_lookahead_kg_batch(
        mu, cov, arc_order, b2, noise_std, rem_after_batch=b3, la_power=la_power
    )
    obs_idx.extend(batch2)
    obs_y.extend(f_true[batch2] + rng.normal(0.0, noise_std, size=b2))

    # Batch 3: Final-batch Lookahead KG
    mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    batch3 = _select_lookahead_kg_batch(
        mu, cov, arc_order, b3, noise_std, rem_after_batch=0, la_power=la_power
    )
    obs_idx.extend(batch3)
    obs_y.extend(f_true[batch3] + rng.normal(0.0, noise_std, size=b3))

    mu_fin, _ = gp_posterior(K, obs_idx, obs_y, noise_std)
    rec = int(np.argmax(mu_fin))
    return float(np.max(f_true) - f_true[rec])
