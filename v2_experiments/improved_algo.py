"""
10_batched-network-search (v2):
Strictly Positive-Definite Kirchhoff Whittle-Matern Graph GP &
Recommendation-Oriented Batched Search (MaxVar + Batched TTTS-PE).

Fixes all P0/P1 flaws from the adversarial audit:
  1. Correct Metric Graph Discretization: unique vertices (no duplicated hubs,
     all leaf endpoints preserved) + exact P1-FEM Kirchhoff stiffness S and mass M.
  2. Strictly Positive-Definite Whittle-Matern SPDE Kernel:
        P = kappa^2 M + S,   K_raw = P^{-1} M P^{-1} M P^{-1}  (alpha = 3, Matern-5/2 on 1D graph)
     Guaranteed SPD on arbitrary trees, stars, and cyclic graphs (ZERO negative eigenvalues,
     ZERO eigenvalue clipping!). Hard-asserted via min_eig(K) > 0.
  3. Solid Baselines: Static Equal-Spacing, Two-Stage Adaptive Equal-Spacing (matching
     original repo's adaptive baseline), 3-Batch GP-UCB (Kriging Believer), and our
     v2 Recommendation-Oriented Batched GP (MaxVar + Batched Top-Two Thompson Sampling
     + Pure-Exploration Best-Arm Identification).
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve


def build_metric_graph_spde(edges, ppu=32, kappa=2.5, alpha=3):
    """
    Constructs a metric graph with unique vertices (including all hubs and leaves)
    and its exact P1-FEM Kirchhoff Whittle-Matern SPDE covariance matrix K.
    Args:
        edges: list of (u, v, length) tuples with vertex IDs 0..V-1.
        ppu: points per unit length.
        kappa: inverse correlation range parameter.
        alpha: SPDE smoothness order (2 -> Matern-3/2, 3 -> Matern-5/2 on 1D edges).
    Returns:
        K: (N, N) strictly positive-definite correlation matrix (unit diagonal).
        meta: dict with node count, min eigenvalue, and arc-length ordering.
    """
    verts = sorted({u for u, v, _ in edges} | {v for u, v, _ in edges})
    v_to_idx = {v: i for i, v in enumerate(verts)}
    n_nodes = len(verts)

    segments = []  # (i, j, h)
    # Track ordered node indices along each edge for arc-length equal spacing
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
    # Build K_raw = (P^{-1} M)^{alpha-1} P^{-1} (symmetric positive definite!)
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

    # Build arc-length ordered traversal list (unique nodes) for equal-spacing baseline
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
        # Cycle with 2 attached spokes (tests non-tree topology!)
        return [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 0, 1.0), (0, 4, 0.5), (2, 5, 0.5)]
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
    """Rank-1 Kriging Believer covariance update after observing node idx."""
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
    Baseline 2: Two-stage adaptive equal-spacing (faithful to original repo's L baseline):
      - Batch 1 (50% budget): equal arc-length grid.
      - Batch 2 (50% budget): posterior-focused sampling on top high-UCB / high-prob nodes.
    """
    b1 = budget // 2
    b2 = budget - b1
    pos1 = np.linspace(0, len(arc_order) - 1, b1, dtype=int)
    obs_idx = list(arc_order[pos1])
    obs_y = list(f_true[obs_idx] + rng.normal(0.0, noise_std, size=b1))

    mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    std = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    # Focus batch 2 on the active top-25% posterior contender region via equal spacing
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

    # Batch 1: Max-Var initialization (same strong start for fair comparison)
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
    Ours (v2): Recommendation-Oriented Batched Graph GP (MaxVar + Batched TTTS-PE).
      - Batch 1 (35%): D-optimal Max-Variance graph design.
      - Batch 2 (35%): Posterior-Optimal Probability x Variance (Thompson Sampling
        empirical p*(x) via Cholesky draws + Kriging Believer variance reduction).
      - Batch 3 (30%): Pure-Exploration Best-Arm Identification (focus exclusively
        on minimizing uncertainty of the top posterior-optimal contenders).
    """
    b1 = int(round(0.35 * budget))
    b2 = int(round(0.35 * budget))
    b3 = budget - b1 - b2
    n = K.shape[0]
    obs_idx, obs_y = [], []

    # Batch 1: D-optimal Max-Var
    _, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
    batch = _select_max_var_batch(cov, b1, noise_std)
    obs_idx.extend(batch)
    obs_y.extend(f_true[batch] + rng.normal(0.0, noise_std, size=b1))

    # Batches 2 & 3: Thompson Sampling Best-Arm Distribution + Kriging Believer PE
    for b_size, power_p in [(b2, 0.5), (b3, 1.0)]:
        mu, cov = gp_posterior(K, obs_idx, obs_y, noise_std)
        # Draw n_ts posterior samples cleanly via jittered Cholesky
        L_post = np.linalg.cholesky(cov + 1e-9 * np.eye(n))
        samples = mu[:, None] + L_post @ rng.standard_normal((n, n_ts))
        winners = np.argmax(samples, axis=0)
        p_opt = np.bincount(winners, minlength=n).astype(np.float64) / n_ts
        # Smooth tiny floor to keep near-optimal runners-up eligible in Batch 2
        if power_p < 1.0:
            p_opt = p_opt + 1e-3

        cur_cov = cov.copy()
        batch = []
        for _ in range(b_size):
            std = np.sqrt(np.maximum(np.diag(cur_cov), 1e-12))
            # Expected posterior value of information proxy: p*(x)^alpha * std(x)
            score = (p_opt ** power_p) * std
            idx = int(np.argmax(score))
            batch.append(idx)
            cur_cov = _fantasy_var_update(cur_cov, idx, noise_std)
        obs_idx.extend(batch)
        obs_y.extend(f_true[batch] + rng.normal(0.0, noise_std, size=b_size))

    mu_fin, _ = gp_posterior(K, obs_idx, obs_y, noise_std)
    rec = int(np.argmax(mu_fin))
    return float(np.max(f_true) - f_true[rec])
