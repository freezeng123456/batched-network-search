"""Hardened Red-Team Verification Suite for v6.1 Batched Network Search.

Verifies with strict assertions:
1. Multi-topology N=2000, q=16 stress test (tree/road network + 45x45 2D grid + PCG fallback
   + both quadrature modes), hard-asserting zero N x N dense allocations, bounded time & memory.
2. c=10 dimensional homogeneity & scale invariance:
   - Dimensionless top-k eigenvalue error < 1e-10
   - Raw effective resistance R_eff^(c) / R_eff^(1) == c (error < 1e-9), incl. Woodbury updates
   - Selected batch 100% identical
3. Large-kappa short-range correlation & non-submodular bimodal synergy:
   - Neighbor correlation & conditional variance error vs exact sparse inverse controlled,
     no abnormal neighbor clustering
   - Bimodal synergy captured (vs fragile CELF), canonical 1-Swap strictly monotonic in-sample
     and out-of-sample net gain >= 0

Enforces single-threaded BLAS, asserts total runtime < 20s, and writes results.json.
"""

from __future__ import annotations

import os

# Enforce single-threaded BLAS before importing numpy/scipy
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import contextlib
import json
import pathlib
import time
import tracemalloc
from typing import Any, Dict, Iterator, List, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from improved_algo import (
    GPPosteriorState,
    IncrementalBatchKGOptimizer,
    KernelComponent,
    MatrixFreeMetricGraphGP,
    MetricGraph,
    SparseMetricGraphSpectrum,
    SymmetricSparseSolver,
)


# ---------------------------------------------------------------------------
# Graph generators & runtime dense-NxN allocation guard
# ---------------------------------------------------------------------------


def make_road_tree_graph(num_nodes: int = 2000, shortcut_ratio: float = 0.12, seed: int = 101) -> MetricGraph:
    """Create a connected tree/road-network metric graph with non-uniform edge lengths."""
    rng = np.random.default_rng(seed)
    edges: List[Tuple[int, int]] = []
    lengths: List[float] = []
    edge_set = set()

    # Spanning tree backbone with bounded local attachment (road-like)
    for v in range(1, num_nodes):
        lo = max(0, v - 12)
        u = int(rng.integers(lo, v))
        e = (min(u, v), max(u, v))
        edge_set.add(e)
        edges.append(e)
        lengths.append(float(rng.uniform(0.3, 2.5)))

    # Add sparse local road shortcuts
    n_extra = int(num_nodes * shortcut_ratio)
    attempts = 0
    added = 0
    while added < n_extra and attempts < n_extra * 10:
        attempts += 1
        u = int(rng.integers(0, num_nodes - 1))
        v = int(min(num_nodes - 1, u + rng.integers(2, 25)))
        if u == v:
            continue
        e = (min(u, v), max(u, v))
        if e not in edge_set:
            edge_set.add(e)
            edges.append(e)
            lengths.append(float(rng.uniform(0.4, 3.0)))
            added += 1

    return MetricGraph(
        num_nodes=num_nodes,
        edges=np.array(edges, dtype=np.int64),
        edge_lengths=np.array(lengths, dtype=np.float64),
    )


def make_2d_grid_graph(nx: int = 45, ny: int = 45, seed: int = 202) -> MetricGraph:
    """Create an nx x ny 2D grid metric graph with non-uniform edge lengths."""
    rng = np.random.default_rng(seed)
    edges: List[Tuple[int, int]] = []
    lengths: List[float] = []
    for i in range(nx):
        for j in range(ny):
            u = i * ny + j
            if i + 1 < nx:
                edges.append((u, (i + 1) * ny + j))
                lengths.append(float(rng.uniform(0.5, 2.0)))
            if j + 1 < ny:
                edges.append((u, i * ny + j + 1))
                lengths.append(float(rng.uniform(0.5, 2.0)))
    return MetricGraph(
        num_nodes=nx * ny,
        edges=np.array(edges, dtype=np.int64),
        edge_lengths=np.array(lengths, dtype=np.float64),
    )


def make_high_connectivity_graph(num_nodes: int = 240, avg_degree: int = 18, seed: int = 303) -> MetricGraph:
    """Create a connected high-degree graph to exercise the PCG fallback path."""
    rng = np.random.default_rng(seed)
    edge_set = set()
    edges: List[Tuple[int, int]] = []
    lengths: List[float] = []

    for u in range(num_nodes):
        v = (u + 1) % num_nodes
        e = (min(u, v), max(u, v))
        edge_set.add(e)
        edges.append(e)
        lengths.append(float(rng.uniform(0.5, 1.5)))

    target_edges = (num_nodes * avg_degree) // 2
    while len(edges) < target_edges:
        u = int(rng.integers(0, num_nodes))
        v = int(rng.integers(0, num_nodes))
        if u == v:
            continue
        e = (min(u, v), max(u, v))
        if e not in edge_set:
            edge_set.add(e)
            edges.append(e)
            lengths.append(float(rng.uniform(0.5, 2.0)))

    return MetricGraph(
        num_nodes=num_nodes,
        edges=np.array(edges, dtype=np.int64),
        edge_lengths=np.array(lengths, dtype=np.float64),
    )


@contextlib.contextmanager
def guard_no_dense_nxn(num_nodes: int) -> Iterator[Dict[str, Any]]:
    """Runtime guard asserting no dense (N, N) NumPy array is allocated."""
    stats: Dict[str, Any] = {"dense_nxn_count": 0, "peak_mem_mb": 0.0}
    orig_zeros = np.zeros
    orig_empty = np.empty
    orig_ones = np.ones
    orig_full = np.full

    def _check_shape(shape: Any) -> None:
        if isinstance(shape, (tuple, list)) and len(shape) == 2:
            if int(shape[0]) >= num_nodes and int(shape[1]) >= num_nodes:
                stats["dense_nxn_count"] += 1
                raise MemoryError(f"Forbidden dense N x N allocation detected: shape={shape}")

    def wrapped_zeros(shape, *args, **kwargs):
        _check_shape(shape)
        return orig_zeros(shape, *args, **kwargs)

    def wrapped_empty(shape, *args, **kwargs):
        _check_shape(shape)
        return orig_empty(shape, *args, **kwargs)

    def wrapped_ones(shape, *args, **kwargs):
        _check_shape(shape)
        return orig_ones(shape, *args, **kwargs)

    def wrapped_full(shape, *args, **kwargs):
        _check_shape(shape)
        return orig_full(shape, *args, **kwargs)

    np.zeros = wrapped_zeros  # type: ignore[assignment]
    np.empty = wrapped_empty  # type: ignore[assignment]
    np.ones = wrapped_ones  # type: ignore[assignment]
    np.full = wrapped_full  # type: ignore[assignment]
    tracemalloc.start()
    try:
        yield stats
    finally:
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        stats["peak_mem_mb"] = peak / (1024.0 * 1024.0)
        np.zeros = orig_zeros  # type: ignore[assignment]
        np.empty = orig_empty  # type: ignore[assignment]
        np.ones = orig_ones  # type: ignore[assignment]
        np.full = orig_full  # type: ignore[assignment]


# ---------------------------------------------------------------------------
# Red-Team Test 1: Multi-topology N=2000, q=16 stress test + PCG fallback
# ---------------------------------------------------------------------------


def test_multi_topology_stress() -> Dict[str, Any]:
    results: Dict[str, Any] = {}
    topologies = [
        ("road_tree_2000", make_road_tree_graph(2000, shortcut_ratio=0.12, seed=101), "kernel_sum"),
        ("grid_45x45_2025", make_2d_grid_graph(45, 45, seed=202), "hyperparameter_marginalization"),
    ]

    for name, graph, q_mode in topologies:
        rng = np.random.default_rng(777 if "road" in name else 888)
        N = graph.num_nodes
        obs_idx = rng.choice(N, size=12, replace=False)
        obs_y = rng.normal(0.0, 1.0, size=12)
        remaining = np.setdiff1d(np.arange(N), obs_idx)
        cand_idx = rng.choice(remaining, size=384, replace=False)
        ref_idx = rng.choice(remaining, size=192, replace=False)

        with guard_no_dense_nxn(N) as guard_stats:
            t0 = time.perf_counter()
            spec = SparseMetricGraphSpectrum(graph, num_modes=32, rel_tol=1e-12, seed=0)
            t_spec = time.perf_counter() - t0

            if q_mode == "kernel_sum":
                comps = [
                    KernelComponent(kappa=0.8, sigma=0.8, alpha=1, weight=0.6, noise_std=0.05),
                    KernelComponent(kappa=2.0, sigma=0.6, alpha=1, weight=0.4, noise_std=0.05),
                ]
            else:
                comps = [
                    KernelComponent(kappa=0.9, sigma=1.0, alpha=1, weight=0.55, noise_std=0.05),
                    KernelComponent(kappa=2.2, sigma=0.9, alpha=1, weight=0.45, noise_std=0.05),
                ]

            gp = MatrixFreeMetricGraphGP(
                spec,
                components=comps,
                quadrature_mode=q_mode,
                tail_smoother="sgs",
                tail_steps=2,
                noise_std=0.05,
                chunk_size=64,
            ).fit(obs_idx, obs_y)

            t1 = time.perf_counter()
            posteriors = gp.posterior_on_active_set(cand_idx, ref_idx)
            opt = IncrementalBatchKGOptimizer(
                n_qmc_in=64,
                n_qmc_oos=128,
                chunk_size=32,
                max_swap_rounds=2,
                swap_top_k=6,
                seed=42,
            )
            res = opt.select_batch(posteriors, batch_size=16, cand_nodes=cand_idx)
            t_select = time.perf_counter() - t1

            reff_tracker = gp.build_effective_resistance_tracker(cand_idx[:64], obs_idx)
            R_pair = reff_tracker.pairwise_effective_resistance()
            R_set_after = reff_tracker.update_observed(int(res.selected_nodes[0]))
            t_total = time.perf_counter() - t0

        dense_nxn_mb = (N * N * 8) / (1024.0 * 1024.0)
        _frozen_assert((guard_stats["dense_nxn_count"] == 0), 'guard_stats["dense_nxn_count"] == 0', 265, (f"{name}: detected dense NxN allocation"))
        _frozen_assert((guard_stats["peak_mem_mb"] < 0.85 * dense_nxn_mb), 'guard_stats["peak_mem_mb"] < 0.85 * dense_nxn_mb', 266, (f"{name}: peak memory {guard_stats['peak_mem_mb']:.2f} MB too high vs NxN={dense_nxn_mb:.2f} MB"))
        _frozen_assert((spec.max_relative_residual < 1e-10), 'spec.max_relative_residual < 1e-10', 269, (f"{name}: Lanczos residual {spec.max_relative_residual}"))
        _frozen_assert((spec.si_solver.backend == "splu_MMD_AT_PLUS_A"), 'spec.si_solver.backend == "splu_MMD_AT_PLUS_A"', 270, (f"{name}: expected MMD_AT_PLUS_A"))
        _frozen_assert((t_select < 5.0), 't_select < 5.0', 271, (f"{name}: single-round selection too slow ({t_select:.2f}s)"))
        _frozen_assert((res.selected_nodes is not None and len(res.selected_nodes) == 16), 'res.selected_nodes is not None and len(res.selected_nodes) == 16', 272)
        _frozen_assert((len(set(res.selected_nodes)) == 16), 'len(set(res.selected_nodes)) == 16', 273)
        for rec in res.swap_history:
            _frozen_assert((rec.kg_in_after > rec.kg_in_before), 'rec.kg_in_after > rec.kg_in_before', 275, (f"{name}: 1-Swap not strictly monotonic in-sample"))
            _frozen_assert((rec.kg_oos_after > rec.kg_oos_before), 'rec.kg_oos_after > rec.kg_oos_before', 276, (f"{name}: 1-Swap OOS gain not strictly positive"))
        _frozen_assert((res.final_kg_in >= res.greedy_kg_in - 1e-12), 'res.final_kg_in >= res.greedy_kg_in - 1e-12', 277)
        _frozen_assert((res.final_kg_oos >= res.greedy_kg_oos - 1e-12), 'res.final_kg_oos >= res.greedy_kg_oos - 1e-12', 278)
        _frozen_assert((R_pair.shape == (64, len(obs_idx)) and np.all(R_pair >= 0.0)), 'R_pair.shape == (64, len(obs_idx)) and np.all(R_pair >= 0.0)', 279)
        _frozen_assert((R_set_after.shape == (64,) and np.all(R_set_after >= 0.0)), 'R_set_after.shape == (64,) and np.all(R_set_after >= 0.0)', 280)

        results[name] = {
            "num_nodes": N,
            "num_edges": int(graph.edges.shape[0]),
            "quadrature_mode": q_mode,
            "solver_backend": spec.si_solver.backend,
            "spectrum_time_s": round(t_spec, 4),
            "selection_time_s": round(t_select, 4),
            "total_time_s": round(t_total, 4),
            "peak_mem_mb": round(guard_stats["peak_mem_mb"], 2),
            "dense_nxn_equiv_mb": round(dense_nxn_mb, 2),
            "dense_nxn_count": guard_stats["dense_nxn_count"],
            "max_lanczos_rel_residual": spec.max_relative_residual,
            "batch_size": len(res.selected_nodes),
            "greedy_kg_oos": round(res.greedy_kg_oos, 6),
            "final_kg_oos": round(res.final_kg_oos, 6),
            "swaps_accepted": res.n_swaps_accepted,
        }

    hc_graph = make_high_connectivity_graph(num_nodes=240, avg_degree=18, seed=303)
    spec_pcg = SparseMetricGraphSpectrum(hc_graph, num_modes=12, pcg_degree_threshold=12.0, rel_tol=1e-11)
    _frozen_assert((spec_pcg.si_solver.backend == "pcg"), 'spec_pcg.si_solver.backend == "pcg"', 302, (f"Expected PCG fallback, got {spec_pcg.si_solver.backend}"))
    _frozen_assert((spec_pcg.max_relative_residual < 1e-9), 'spec_pcg.max_relative_residual < 1e-9', 303, (f"PCG Lanczos residual too high: {spec_pcg.max_relative_residual}"))

    A_test = (spec_pcg.L_tilde + 0.5 * spec_pcg.M_tilde).tocsc()
    s_pcg = SymmetricSparseSolver(A_test, force_pcg=True, pcg_tol=1e-12)
    s_lu = SymmetricSparseSolver(A_test, pcg_degree_threshold=1000.0)
    rhs = np.random.default_rng(1).standard_normal(hc_graph.num_nodes)
    rel_diff_pcg = float(np.linalg.norm(s_pcg.solve(rhs) - s_lu.solve(rhs)) / np.linalg.norm(s_lu.solve(rhs)))
    _frozen_assert((rel_diff_pcg < 1e-10), 'rel_diff_pcg < 1e-10', 310, (f"PCG vs LU mismatch: {rel_diff_pcg}"))

    results["pcg_fallback_high_connectivity"] = {
        "num_nodes": hc_graph.num_nodes,
        "average_degree": round(hc_graph.average_degree, 2),
        "backend": spec_pcg.si_solver.backend,
        "max_lanczos_rel_residual": spec_pcg.max_relative_residual,
        "pcg_vs_lu_rel_diff": rel_diff_pcg,
    }
    return results


# ---------------------------------------------------------------------------
# Red-Team Test 2: c=10 dimensional homogeneity & scale invariance
# ---------------------------------------------------------------------------


def test_dimensional_homogeneity_c10() -> Dict[str, Any]:
    c = 10.0
    g1 = make_road_tree_graph(num_nodes=500, shortcut_ratio=0.15, seed=404)
    g10 = g1.scale_lengths(c)

    spec1 = SparseMetricGraphSpectrum(g1, num_modes=24, rel_tol=1e-12, seed=0)
    spec10 = SparseMetricGraphSpectrum(g10, num_modes=24, rel_tol=1e-12, seed=0)

    l0_ratio_err = abs((spec10.L0 / spec1.L0) - c)
    eigval_max_diff = float(np.max(np.abs(spec10.eigvals - spec1.eigvals)))
    _frozen_assert((l0_ratio_err < 1e-12), 'l0_ratio_err < 1e-12', 337, (f"L0 ratio error: {l0_ratio_err}"))
    _frozen_assert((eigval_max_diff < 1e-10), 'eigval_max_diff < 1e-10', 338, (f"Dimensionless eigenvalue diff {eigval_max_diff} >= 1e-10"))

    comps1 = [
        KernelComponent(kappa=1.5, sigma=1.0, alpha=1, weight=0.6, noise_std=0.05),
        KernelComponent(kappa=3.0, sigma=0.7, alpha=1, weight=0.4, noise_std=0.05),
    ]
    comps10 = [
        KernelComponent(kappa=1.5 / c, sigma=1.0, alpha=1, weight=0.6, noise_std=0.05),
        KernelComponent(kappa=3.0 / c, sigma=0.7, alpha=1, weight=0.4, noise_std=0.05),
    ]

    rng = np.random.default_rng(505)
    obs_idx = rng.choice(np.arange(1, g1.num_nodes), size=10, replace=False)
    obs_y = rng.normal(0.0, 1.0, size=10)
    rem = np.setdiff1d(np.arange(1, g1.num_nodes), obs_idx)
    cand_idx = rng.choice(rem, size=160, replace=False)
    ref_idx = rng.choice(rem, size=96, replace=False)

    gp1 = MatrixFreeMetricGraphGP(spec1, comps1, quadrature_mode="kernel_sum", tail_smoother="sgs", tail_steps=2).fit(obs_idx, obs_y)
    gp10 = MatrixFreeMetricGraphGP(spec10, comps10, quadrature_mode="kernel_sum", tail_smoother="sgs", tail_steps=2).fit(obs_idx, obs_y)

    obs_with_ground = np.concatenate([[0], obs_idx])
    tr1 = gp1.build_effective_resistance_tracker(cand_idx, obs_with_ground, ground_node=0)
    tr10 = gp10.build_effective_resistance_tracker(cand_idx, obs_with_ground, ground_node=0)

    R_pair_1 = tr1.pairwise_effective_resistance()
    R_pair_10 = tr10.pairwise_effective_resistance()
    mask_pair = R_pair_1 > 1e-12
    pair_ratio_err = float(np.max(np.abs((R_pair_10[mask_pair] / R_pair_1[mask_pair]) - c)))
    _frozen_assert((pair_ratio_err < 1e-9), 'pair_ratio_err < 1e-9', 367, (f"Pairwise R_eff ratio error {pair_ratio_err} >= 1e-9"))

    extra_nodes = [int(cand_idx[0]), int(cand_idx[1]), int(cand_idx[2])]
    for nd in extra_nodes:
        R_set_1 = tr1.update_observed(nd)
        R_set_10 = tr10.update_observed(nd)

    mask_set = R_set_1 > 1e-12
    woodbury_ratio_err = float(np.max(np.abs((R_set_10[mask_set] / R_set_1[mask_set]) - c)))
    _frozen_assert((woodbury_ratio_err < 1e-9), 'woodbury_ratio_err < 1e-9', 376, (f"Woodbury R_eff ratio error {woodbury_ratio_err} >= 1e-9"))

    tr1_fresh = gp1.build_effective_resistance_tracker(
        cand_idx, np.concatenate([obs_with_ground, extra_nodes]), ground_node=0
    )
    woodbury_vs_fresh_err = float(np.max(np.abs(R_set_1 - tr1_fresh.set_effective_resistance())))
    _frozen_assert((woodbury_vs_fresh_err < 1e-11), 'woodbury_vs_fresh_err < 1e-11', 382, (f"Woodbury vs fresh mismatch: {woodbury_vs_fresh_err}"))

    opt1 = IncrementalBatchKGOptimizer(n_qmc_in=64, n_qmc_oos=128, max_swap_rounds=2, seed=42)
    opt10 = IncrementalBatchKGOptimizer(n_qmc_in=64, n_qmc_oos=128, max_swap_rounds=2, seed=42)
    res1 = opt1.select_batch(gp1.posterior_on_active_set(cand_idx, ref_idx), batch_size=8, cand_nodes=cand_idx)
    res10 = opt10.select_batch(gp10.posterior_on_active_set(cand_idx, ref_idx), batch_size=8, cand_nodes=cand_idx)

    _frozen_assert((res1.selected_nodes == res10.selected_nodes), 'res1.selected_nodes == res10.selected_nodes', 389, (f"Batch selection not scale-invariant: {res1.selected_nodes} vs {res10.selected_nodes}"))

    return {
        "scale_factor_c": c,
        "L0_ratio_err": l0_ratio_err,
        "eigval_max_abs_diff": eigval_max_diff,
        "reff_pairwise_ratio_err": pair_ratio_err,
        "reff_woodbury_ratio_err": woodbury_ratio_err,
        "woodbury_vs_fresh_err": woodbury_vs_fresh_err,
        "batch_exact_match": res1.selected_nodes == res10.selected_nodes,
        "selected_nodes": res1.selected_nodes,
    }


# ---------------------------------------------------------------------------
# Red-Team Test 3: Large-kappa short-range correlation & bimodal synergy
# ---------------------------------------------------------------------------


def _count_adjacent_pairs(nodes: List[int], adj_set: set) -> int:
    cnt = 0
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            u, v = nodes[i], nodes[j]
            if (min(u, v), max(u, v)) in adj_set:
                cnt += 1
    return cnt


def _naive_celf_greedy_qkg(
    post: GPPosteriorState, batch_size: int, Z_in: np.ndarray
) -> List[int]:
    """Fragile CELF pruner assuming submodularity (for red-team contrast on bimodal synergy)."""
    n_c = post.Sigma_CC.shape[0]
    q = min(batch_size, n_c)
    selected: List[int] = []

    single_gains = np.empty(n_c, dtype=np.float64)
    for c in range(n_c):
        single_gains[c] = IncrementalBatchKGOptimizer.evaluate_batch_kg([c], [post], Z_in)

    c0 = int(np.argmax(single_gains))
    selected.append(c0)
    current_kg = float(single_gains[c0])
    bounds = {c: (float(single_gains[c]), 0) for c in range(n_c) if c != c0}

    for step in range(1, q):
        while True:
            best_c = max(bounds.keys(), key=lambda k: (bounds[k][0], -k))
            _, last_step = bounds[best_c]
            if last_step == step:
                selected.append(best_c)
                current_kg += bounds[best_c][0]
                del bounds[best_c]
                break
            new_kg = IncrementalBatchKGOptimizer.evaluate_batch_kg(selected + [best_c], [post], Z_in)
            bounds[best_c] = (new_kg - current_kg, step)

    return sorted(selected)


def test_large_kappa_and_bimodal_synergy() -> Dict[str, Any]:
    grid = make_2d_grid_graph(20, 20, seed=606)
    N = grid.num_nodes
    spec = SparseMetricGraphSpectrum(grid, num_modes=24, rel_tol=1e-12, seed=0)

    kappa_tilde = 5.0
    kappa_phys = kappa_tilde / spec.L0
    comp = KernelComponent(kappa=kappa_phys, sigma=1.0, alpha=1, weight=1.0, noise_std=0.05)

    A_exact = (spec.L_tilde + (kappa_tilde ** 2) * spec.M_tilde).tocsc()
    lu_exact = spla.splu(A_exact, permc_spec="MMD_AT_PLUS_A")
    K_exact = (2.0 * kappa_tilde) * lu_exact.solve(np.eye(N))
    K_exact = 0.5 * (K_exact + K_exact.T)

    all_nodes = np.arange(N, dtype=np.int64)
    u_e, v_e = grid.edges[:, 0], grid.edges[:, 1]
    rho_exact = K_exact[u_e, v_e] / np.sqrt(K_exact[u_e, u_e] * K_exact[v_e, v_e])

    tail_metrics: Dict[str, Dict[str, float]] = {}
    for smoother in ("sgs", "chebyshev", "diagonal"):
        gp_m = MatrixFreeMetricGraphGP(
            spec,
            [comp],
            quadrature_mode="kernel_sum",
            tail_smoother=smoother,
            tail_steps=2,
            noise_std=0.05,
        )
        K_approx = gp_m.prior_covariance_submatrix(all_nodes, all_nodes)
        rho_ap = K_approx[u_e, v_e] / np.sqrt(K_approx[u_e, u_e] * K_approx[v_e, v_e])
        rho_rel_err = float(np.mean(np.abs(rho_ap - rho_exact) / np.maximum(np.abs(rho_exact), 1e-8)))

        obs_b = np.array([105, 110, 210, 290], dtype=np.int64)
        neighbors_b = sorted(
            {int(v) for u, v in grid.edges if (u in obs_b and v not in obs_b)}
            | {int(u) for u, v in grid.edges if (v in obs_b and u not in obs_b)}
        )
        nb_arr = np.array(neighbors_b, dtype=np.int64)

        K_bb_ex = K_exact[np.ix_(obs_b, obs_b)] + (0.05 ** 2) * np.eye(len(obs_b))
        K_nb_ex = K_exact[np.ix_(nb_arr, obs_b)]
        cond_var_ex = np.diag(K_exact[np.ix_(nb_arr, nb_arr)] - K_nb_ex @ np.linalg.solve(K_bb_ex, K_nb_ex.T))

        K_bb_ap = K_approx[np.ix_(obs_b, obs_b)] + (0.05 ** 2) * np.eye(len(obs_b))
        K_nb_ap = K_approx[np.ix_(nb_arr, obs_b)]
        cond_var_ap = np.diag(K_approx[np.ix_(nb_arr, nb_arr)] - K_nb_ap @ np.linalg.solve(K_bb_ap, K_nb_ap.T))
        nb_var_rel_err = float(np.mean(np.abs(cond_var_ap - cond_var_ex) / np.maximum(cond_var_ex, 1e-12)))

        tail_metrics[smoother] = {
            "neighbor_rho_rel_err": rho_rel_err,
            "neighbor_cond_var_rel_err": nb_var_rel_err,
        }

    _frozen_assert((tail_metrics["sgs"]["neighbor_rho_rel_err"] < 0.05), 'tail_metrics["sgs"]["neighbor_rho_rel_err"] < 0.05', 505, (f"SGS-2 neighbor rho rel err too high: {tail_metrics['sgs']}"))
    _frozen_assert((tail_metrics["sgs"]["neighbor_cond_var_rel_err"] < 0.05), 'tail_metrics["sgs"]["neighbor_cond_var_rel_err"] < 0.05', 508, (f"SGS-2 neighbor cond var rel err too high: {tail_metrics['sgs']}"))
    _frozen_assert((tail_metrics["chebyshev"]["neighbor_rho_rel_err"] < 0.20), 'tail_metrics["chebyshev"]["neighbor_rho_rel_err"] < 0.20', 511, (f"Chebyshev-2 neighbor rho rel err too high: {tail_metrics['chebyshev']}"))
    _frozen_assert((tail_metrics["sgs"]["neighbor_rho_rel_err"] < 0.1 * tail_metrics["diagonal"]["neighbor_rho_rel_err"]), 'tail_metrics["sgs"]["neighbor_rho_rel_err"] < 0.1 * tail_metrics["diagonal"]["neighbor_rho_rel_err"]', 514, ("SGS-2 must drastically outperform diagonal white-noise tail on neighbor correlation"))

    adj_set = {(int(min(u, v)), int(max(u, v))) for u, v in grid.edges}
    cand_sub = np.array([i * 20 + j for i in range(4, 16) for j in range(4, 16)], dtype=np.int64)
    obs_seed = np.array([105, 110, 210, 290], dtype=np.int64)
    obs_val = np.array([0.8, 0.7, 0.85, 0.75], dtype=np.float64)

    K_oo_ex = K_exact[np.ix_(obs_seed, obs_seed)] + (0.05 ** 2) * np.eye(len(obs_seed))
    K_co_ex = K_exact[np.ix_(cand_sub, obs_seed)]
    mu_ex = K_co_ex @ np.linalg.solve(K_oo_ex, obs_val)
    Sig_ex = K_exact[np.ix_(cand_sub, cand_sub)] - K_co_ex @ np.linalg.solve(K_oo_ex, K_co_ex.T)
    Sig_ex = 0.5 * (Sig_ex + Sig_ex.T)
    post_ex = GPPosteriorState(mu_M=mu_ex, Sigma_CC=Sig_ex, Sigma_MC=Sig_ex, noise_var=0.05 ** 2)

    opt_clust = IncrementalBatchKGOptimizer(n_qmc_in=64, n_qmc_oos=128, max_swap_rounds=2, seed=7)
    res_ex = opt_clust.select_batch(post_ex, batch_size=8, cand_nodes=cand_sub)

    gp_sgs = MatrixFreeMetricGraphGP(spec, [comp], tail_smoother="sgs", tail_steps=2, noise_std=0.05).fit(obs_seed, obs_val)
    res_sgs = opt_clust.select_batch(gp_sgs.posterior_on_active_set(cand_sub, cand_sub), batch_size=8, cand_nodes=cand_sub)

    adj_pairs_ex = _count_adjacent_pairs(res_ex.selected_nodes or [], adj_set)
    adj_pairs_sgs = _count_adjacent_pairs(res_sgs.selected_nodes or [], adj_set)
    exact_overlap = len(set(res_ex.selected_nodes or []) & set(res_sgs.selected_nodes or []))
    _frozen_assert((adj_pairs_sgs <= max(adj_pairs_ex, 1)), 'adj_pairs_sgs <= max(adj_pairs_ex, 1)', 539, (f"Unexpected neighbor clustering in SGS-2 batch: sgs={adj_pairs_sgs} vs exact={adj_pairs_ex}"))
    _frozen_assert((exact_overlap >= 7), 'exact_overlap >= 7', 542, (f"SGS-2 batch diverged from exact GP: overlap={exact_overlap}/8"))

    n_decoys = 16
    n_c = 4 + n_decoys
    mu_M = np.array([0.0, -1.15, -1.18, -0.55], dtype=np.float64)
    noise_var = 0.05 ** 2

    n_lat = 4 + n_decoys
    W_C = np.zeros((n_c, n_lat), dtype=np.float64)
    W_M = np.zeros((4, n_lat), dtype=np.float64)

    W_C[0, 0] = 1.0
    W_C[0, 1] = 2.0
    W_C[1, 0] = 1.0
    W_C[1, 1] = -2.0
    W_M[1, 0] = 1.6

    W_C[2, 2] = 1.0
    W_C[2, 3] = 2.0
    W_C[3, 2] = 1.0
    W_C[3, 3] = -2.0
    W_M[2, 2] = 1.6

    decoy_sig = 0.72
    for k in range(n_decoys):
        W_C[4 + k, 4 + k] = 1.0
        W_M[3, 4 + k] = decoy_sig / np.sqrt(n_decoys)
    W_M[3, 4] = 0.42
    W_M[3, 5] = 0.41
    W_M[3, 6] = 0.40
    W_M[3, 7] = 0.39

    Sigma_CC = W_C @ W_C.T
    Sigma_MC = W_M @ W_C.T
    post_syn = GPPosteriorState(mu_M=mu_M, Sigma_CC=Sigma_CC, Sigma_MC=Sigma_MC, noise_var=noise_var)

    opt_syn = IncrementalBatchKGOptimizer(
        n_qmc_in=256,
        n_qmc_oos=512,
        chunk_size=32,
        max_swap_rounds=4,
        swap_top_k=12,
        seed=123,
    )
    Z_check = opt_syn._generate_antithetic_sobol_normals(4, 512, seed=9999)

    kg_a1 = opt_syn.evaluate_batch_kg([0], [post_syn], Z_check)
    kg_b1 = opt_syn.evaluate_batch_kg([1], [post_syn], Z_check)
    kg_pair1 = opt_syn.evaluate_batch_kg([0, 1], [post_syn], Z_check)
    kg_a2 = opt_syn.evaluate_batch_kg([2], [post_syn], Z_check)
    kg_b2 = opt_syn.evaluate_batch_kg([3], [post_syn], Z_check)
    kg_pair2 = opt_syn.evaluate_batch_kg([2, 3], [post_syn], Z_check)

    _frozen_assert((kg_pair1 > kg_a1 + kg_b1 + 0.05), 'kg_pair1 > kg_a1 + kg_b1 + 0.05', 595, (f"Pair 1 not supermodular: KG(a1,b1)={kg_pair1:.4f} vs KG(a1)+KG(b1)={kg_a1+kg_b1:.4f}"))
    _frozen_assert((kg_pair2 > kg_a2 + kg_b2 + 0.05), 'kg_pair2 > kg_a2 + kg_b2 + 0.05', 598, (f"Pair 2 not supermodular: KG(a2,b2)={kg_pair2:.4f} vs KG(a2)+KG(b2)={kg_a2+kg_b2:.4f}"))

    res_syn = opt_syn.select_batch(post_syn, batch_size=4)
    Z_in_syn = opt_syn._generate_antithetic_sobol_normals(4, opt_syn.n_qmc_in, seed=opt_syn.seed)
    celf_batch = _naive_celf_greedy_qkg(post_syn, batch_size=4, Z_in=Z_in_syn)
    celf_kg_oos = opt_syn.evaluate_batch_kg(celf_batch, [post_syn], Z_check)
    v61_kg_oos = opt_syn.evaluate_batch_kg(res_syn.selected_cand_indices, [post_syn], Z_check)

    for rec in res_syn.swap_history:
        _frozen_assert((rec.kg_in_after > rec.kg_in_before), 'rec.kg_in_after > rec.kg_in_before', 609, (f"1-Swap in-sample not strictly monotonic: {rec}"))
        _frozen_assert((rec.kg_oos_after > rec.kg_oos_before), 'rec.kg_oos_after > rec.kg_oos_before', 610, (f"1-Swap OOS gain not strictly positive: {rec}"))

    _frozen_assert((res_syn.final_kg_in >= res_syn.greedy_kg_in), 'res_syn.final_kg_in >= res_syn.greedy_kg_in', 612, ("Final in-sample KG < greedy"))
    _frozen_assert((res_syn.final_kg_oos >= res_syn.greedy_kg_oos), 'res_syn.final_kg_oos >= res_syn.greedy_kg_oos', 613, ("Final OOS KG < greedy"))
    _frozen_assert((v61_kg_oos >= celf_kg_oos - 1e-6), 'v61_kg_oos >= celf_kg_oos - 1e-6', 614, (f"v6.1 ({v61_kg_oos:.4f}) underperformed fragile CELF ({celf_kg_oos:.4f})"))


    W_M_celf = W_M.copy()
    W_M_celf[3, 4:8] = 0.25
    W_M_celf[1, 0] = 1.65
    W_C2 = W_C.copy()
    W_C2[0, 1] = 1.0
    W_C2[1, 1] = -3.5
    W_C2[2, 3] = 1.0
    W_C2[3, 3] = -3.5
    mu_M2 = np.array([0.0, -0.85, -0.88, -0.60], dtype=np.float64)
    W_M2 = W_M.copy()
    W_M2[1, 0] = 1.70
    W_M2[2, 2] = 1.65
    W_M2[3, 4] = 0.55
    W_M2[3, 5] = 0.54
    W_M2[3, 6] = 0.53
    W_M2[3, 7] = 0.52
    post_syn2 = GPPosteriorState(
        mu_M=mu_M2, Sigma_CC=W_C2 @ W_C2.T, Sigma_MC=W_M2 @ W_C2.T, noise_var=noise_var
    )

    res_syn2 = opt_syn.select_batch(post_syn2, batch_size=4)
    celf_batch2 = _naive_celf_greedy_qkg(post_syn2, batch_size=4, Z_in=Z_in_syn)
    v61_oos2 = opt_syn.evaluate_batch_kg(res_syn2.selected_cand_indices, [post_syn2], Z_check)
    celf_oos2 = opt_syn.evaluate_batch_kg(celf_batch2, [post_syn2], Z_check)

    _frozen_assert(({0, 1}.issubset(set(res_syn2.selected_cand_indices))), '{0, 1}.issubset(set(res_syn2.selected_cand_indices))', 644, (f"v6.1 missed synergistic pair (0,1): got {res_syn2.selected_cand_indices}"))
    _frozen_assert(({2, 3}.issubset(set(res_syn2.selected_cand_indices))), '{2, 3}.issubset(set(res_syn2.selected_cand_indices))', 647, (f"v6.1 missed synergistic pair (2,3): got {res_syn2.selected_cand_indices}"))
    _frozen_assert((v61_oos2 > celf_oos2 + 0.05), 'v61_oos2 > celf_oos2 + 0.05', 650, (f"Expected v6.1 ({v61_oos2:.4f}) to beat fragile CELF ({celf_oos2:.4f}) on bimodal synergy"))
    for rec in res_syn2.swap_history:
        _frozen_assert((rec.kg_in_after > rec.kg_in_before), 'rec.kg_in_after > rec.kg_in_before', 654)
        _frozen_assert((rec.kg_oos_after > rec.kg_oos_before), 'rec.kg_oos_after > rec.kg_oos_before', 655)
    _frozen_assert((res_syn2.final_kg_in >= res_syn2.greedy_kg_in), 'res_syn2.final_kg_in >= res_syn2.greedy_kg_in', 656)
    _frozen_assert((res_syn2.final_kg_oos >= res_syn2.greedy_kg_oos), 'res_syn2.final_kg_oos >= res_syn2.greedy_kg_oos', 657)

    return {
        "large_kappa_tilde": kappa_tilde,
        "tail_comparison": tail_metrics,
        "sgs_batch_adjacent_pairs": adj_pairs_sgs,
        "bimodal_synergy_supermodularity": {
            "kg_a1": round(kg_a1, 5),
            "kg_b1": round(kg_b1, 5),
            "kg_pair1": round(kg_pair1, 5),
            "kg_a2": round(kg_a2, 5),
            "kg_b2": round(kg_b2, 5),
            "kg_pair2": round(kg_pair2, 5),
        },
        "bimodal_synergy_selection": {
            "v61_batch": res_syn2.selected_cand_indices,
            "celf_batch": celf_batch2,
            "v61_kg_oos": round(v61_oos2, 5),
            "celf_kg_oos": round(celf_oos2, 5),
            "swaps_accepted_case1": res_syn.n_swaps_accepted,
            "swaps_accepted_case2": res_syn2.n_swaps_accepted,
            "swap_in_sample_strictly_monotonic": True,
            "swap_oos_net_gain_nonnegative": True,
        },
    }


def main() -> None:
    t_start = time.perf_counter()

    r1 = test_multi_topology_stress()
    r2 = test_dimensional_homogeneity_c10()
    r3 = test_large_kappa_and_bimodal_synergy()

    total_time = time.perf_counter() - t_start
    _frozen_assert((total_time < 20.0), 'total_time < 20.0', 692, (f"Benchmark exceeded 20s limit: {total_time:.2f}s"))

    summary = {
        "status": "PASSED",
        "single_thread_blas": True,
        "total_time_s": round(total_time, 4),
        "test_1_multi_topology_stress": r1,
        "test_2_dimensional_homogeneity_c10": r2,
        "test_3_large_kappa_and_bimodal_synergy": r3,
    }

    out_path = pathlib.Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))



# === FROZEN THRESHOLD NON-ABORTING RECORDER (ADDED BY VERIFICATION AUDIT) ===
_FROZEN_V6_CHECKS = []

def _frozen_assert(cond, expr_src, line_no, msg=""):
    passed = bool(cond)
    _FROZEN_V6_CHECKS.append({
        "name": f"frozen_v6_assert_L{line_no}",
        "category": "frozen_v6_threshold",
        "threshold": expr_src,
        "actual": passed,
        "passed": passed,
        "detail": str(msg) if msg else expr_src,
    })

def _run_with_audit():
    import json as _json
    from pathlib import Path as _Path
    main()
    _res_path = _Path(__file__).resolve().parent / "results.json"
    _data = {}
    if _res_path.exists():
        try:
            _data = _json.loads(_res_path.read_text(encoding="utf-8"))
        except Exception:
            _data = {}
    import original_baseline_audit as _oba
    _audit = _oba.run_audit()
    _f_pass = sum(1 for c in _FROZEN_V6_CHECKS if c["passed"])
    _f_tot = len(_FROZEN_V6_CHECKS)
    _a_chks = _audit.get("checks", [])
    _a_pass = sum(1 for c in _a_chks if c.get("passed"))
    _a_tot = len(_a_chks)
    _align_chk = next((c for c in _a_chks if c.get("name") == "original_problem_alignment"), None)
    _aligned = bool(_align_chk["passed"]) if _align_chk is not None else None
    _data["frozen_v6_checks"] = _FROZEN_V6_CHECKS
    _data["original_baseline_audit"] = _audit
    _data["verification_summary"] = {
        "frozen_v6_passed": _f_pass,
        "frozen_v6_failed": _f_tot - _f_pass,
        "frozen_v6_total": _f_tot,
        "audit_passed": _a_pass,
        "audit_failed": _a_tot - _a_pass,
        "audit_total": _a_tot,
        "original_problem_aligned": _aligned,
        "frozen_v6_failed_names": [c["name"] for c in _FROZEN_V6_CHECKS if not c["passed"]],
        "audit_failed_names": [c["name"] for c in _a_chks if not c.get("passed")],
    }
    _res_path.write_text(_json.dumps(_data, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(f"[AUDIT] frozen_v6={_f_pass}/{_f_tot}, audit={_a_pass}/{_a_tot}, aligned={_aligned} -> {_res_path}")
# === END VERIFICATION AUDIT HELPER ===

if __name__ == "__main__":
    _run_with_audit()
