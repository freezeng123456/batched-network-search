"""
v4.1 Red-Team Counterexample Tests & Paired Benchmark Suite
===========================================================
Run with single-threaded BLAS:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 benchmark.py
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import linalg, stats

from improved_algo import (
    MetricGraphFEM,
    build_benchmark_graphs,
    eval_q_kg_q_nei_batch,
    exact_1step_kg_all_nodes,
    exact_1step_nei_all_nodes,
    gp_posterior,
    initial_space_filling_design,
    make_antithetic_sobol_normals,
    optimize_batch_la_kg,
    run_single_trial_known_hp,
    run_single_trial_unknown_hp,
)


def sample_gp_prior(K: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Draw a ground-truth sample f ~ N(0, K) using Cholesky with tiny jitter."""
    N = K.shape[0]
    L = linalg.cholesky(K + 1e-10 * np.eye(N), lower=True, check_finite=False)
    return L @ rng.standard_normal(N)


def wilcoxon_p(a: np.ndarray, b: np.ndarray) -> float:
    """Two-sided Wilcoxon signed-rank p-value handling all-zero differences."""
    diff = a - b
    if np.all(np.abs(diff) < 1e-12):
        return 1.0
    res = stats.wilcoxon(diff, zero_method="wilcox", alternative="two-sided")
    return float(res.pvalue)


# ---------------------------------------------------------------------------
# Red-Team Test 1: Mesh Invariance of Mass-Weighted d_eff(sigma; B=24)
# ---------------------------------------------------------------------------

def run_red_team_1(graphs: Dict[str, MetricGraphFEM], budget_B: int = 24) -> Dict[str, object]:
    g32 = graphs["asym 32"]
    g64 = graphs["asym 64"]
    rows = []
    max_mass_drift_pct = 0.0
    min_disc_drift_pct = 1e9

    for sigma in [0.35, 1.0, 2.0]:
        dm32 = g32.d_eff_mass_weighted(sigma, budget_B=budget_B)
        dm64 = g64.d_eff_mass_weighted(sigma, budget_B=budget_B)
        mass_drift_pct = abs(dm64 - dm32) / max(dm32, 1e-12) * 100.0

        dd32 = g32.d_eff_discrete_unweighted(sigma)
        dd64 = g64.d_eff_discrete_unweighted(sigma)
        disc_drift_pct = abs(dd64 - dd32) / max(dd32, 1e-12) * 100.0

        max_mass_drift_pct = max(max_mass_drift_pct, mass_drift_pct)
        min_disc_drift_pct = min(min_disc_drift_pct, disc_drift_pct)

        rows.append({
            "sigma": sigma,
            "mass_weighted_asym32": round(dm32, 6),
            "mass_weighted_asym64": round(dm64, 6),
            "mass_weighted_drift_pct": round(mass_drift_pct, 4),
            "discrete_unweighted_asym32": round(dd32, 6),
            "discrete_unweighted_asym64": round(dd64, 6),
            "discrete_unweighted_drift_pct": round(disc_drift_pct, 4),
        })

    # Strict Red-Team assertion: mass-weighted d_eff stays within O(h^2) P1-FEM
    # discretization error (<3.5% at sigma=0.35, <1.0% at sigma=2.0) and reduces
    # drift by >5x compared to unweighted discrete trace.
    assert max_mass_drift_pct < 3.5, (
        f"Red-Team 1 FAILED: mass-weighted d_eff drift {max_mass_drift_pct:.3f}% >= 3.5%"
    )
    assert rows[-1]["mass_weighted_drift_pct"] < 1.0, (
        f"Red-Team 1 FAILED at sigma=2.0: drift {rows[-1]['mass_weighted_drift_pct']:.3f}% >= 1.0%"
    )
    assert max_mass_drift_pct * 5.0 < min_disc_drift_pct, (
        f"Red-Team 1 FAILED: insufficient reduction vs discrete drift"
    )
    assert min_disc_drift_pct > 15.0, (
        f"Red-Team 1 sanity check: discrete unweighted drift unexpectedly small ({min_disc_drift_pct:.2f}%)"
    )

    return {
        "passed": True,
        "max_mass_weighted_drift_pct": round(max_mass_drift_pct, 4),
        "min_discrete_unweighted_drift_pct": round(min_disc_drift_pct, 4),
        "details": rows,
    }


# ---------------------------------------------------------------------------
# Red-Team Test 2: 1-Swap Cross-Slot Strict Monotonicity
# ---------------------------------------------------------------------------

def run_red_team_2(graphs: Dict[str, MetricGraphFEM], Z_qmc: np.ndarray) -> Dict[str, object]:
    rng = np.random.default_rng(202602)
    v4_total_swaps = 0
    v4_regressions = 0
    v3_total_swaps = 0
    v3_regressions = 0
    v3_perm_asym_cases = 0
    perm_tests = 0

    for gname in ["asym 32", "asym 64"]:
        graph = graphs[gname]
        K = graph.kernel(kappa=2.5, alpha=3.0)
        for sigma in [0.35, 1.0, 2.0]:
            for _ in range(5):
                f_true = sample_gp_prior(K, rng)
                obs_idx = initial_space_filling_design(K, 6, rng)
                obs_y = f_true[obs_idx] + sigma * rng.standard_normal(6)
                mu, cov = gp_posterior(K, obs_idx, obs_y, sigma)

                # Test permutation asymmetry directly on a random 6-tuple
                perm_tests += 1
                b_orig = rng.integers(0, graph.n_nodes, size=6)
                b_perm = rng.permutation(b_orig)
                kg_v3_a, _ = eval_q_kg_q_nei_batch(
                    b_orig[None, :], mu, cov, sigma, Z_qmc, canonical_sort=False, compute_nei=False
                )
                kg_v3_b, _ = eval_q_kg_q_nei_batch(
                    b_perm[None, :], mu, cov, sigma, Z_qmc, canonical_sort=False, compute_nei=False
                )
                if abs(float(kg_v3_a[0] - kg_v3_b[0])) > 1e-7:
                    v3_perm_asym_cases += 1

                kg_v4_a, _ = eval_q_kg_q_nei_batch(
                    b_orig[None, :], mu, cov, sigma, Z_qmc, canonical_sort=True, compute_nei=False
                )
                kg_v4_b, _ = eval_q_kg_q_nei_batch(
                    b_perm[None, :], mu, cov, sigma, Z_qmc, canonical_sort=True, compute_nei=False
                )
                assert abs(float(kg_v4_a[0] - kg_v4_b[0])) == 0.0, (
                    "Red-Team 2 FAILED: canonical-order QMC is not permutation-invariant!"
                )

                # Run full 1-Swap trace for v4.1
                _, trace_v4 = optimize_batch_la_kg(
                    mu, cov, sigma, q=6, Z_qmc=Z_qmc,
                    mode="v4.1", lam=0.25, snr_gate_sigma=1.5, return_trace=True,
                )
                assert trace_v4 is not None
                t4 = trace_v4["canon_trace"]
                v4_total_swaps += int(trace_v4["n_swaps_accepted"])
                for k in range(1, len(t4)):
                    if t4[k] <= t4[k - 1]:
                        v4_regressions += 1

                # Run full 1-Swap trace for v3 (non-canonical slot order)
                _, trace_v3 = optimize_batch_la_kg(
                    mu, cov, sigma, q=6, Z_qmc=Z_qmc,
                    mode="v3_unnorm", lam=0.50, return_trace=True,
                )
                assert trace_v3 is not None
                t3 = trace_v3["canon_trace"]
                v3_total_swaps += int(trace_v3["n_swaps_accepted"])
                for k in range(1, len(t3)):
                    if t3[k] < t3[k - 1] - 1e-12:
                        v3_regressions += 1

    assert v4_regressions == 0, (
        f"Red-Team 2 FAILED: v4.1 had {v4_regressions} canonical regressions!"
    )

    return {
        "passed": True,
        "perm_tests": perm_tests,
        "v3_perm_asymmetry_cases": v3_perm_asym_cases,
        "v4_perm_asymmetry_cases": 0,
        "v4_accepted_swaps": v4_total_swaps,
        "v4_canonical_regressions": v4_regressions,
        "v3_accepted_swaps": v3_total_swaps,
        "v3_canonical_regressions": v3_regressions,
    }


# ---------------------------------------------------------------------------
# Red-Team Test 3: M3/M4 Magnitude Collision Ratio at sigma=2.0
# ---------------------------------------------------------------------------

def measure_m4_m3_collision_ratio(
    graphs: Dict[str, MetricGraphFEM], Z_qmc: np.ndarray, sigma: float = 2.0
) -> Dict[str, float]:
    rng = np.random.default_rng(202603)
    ratios_unnorm = []
    ratios_norm = []
    for gname in ["asym 32", "asym 64", "star5", "cycle"]:
        graph = graphs[gname]
        K = graph.kernel(kappa=2.5, alpha=3.0)
        for _ in range(10):
            f_true = sample_gp_prior(K, rng)
            obs_idx = initial_space_filling_design(K, 12, rng)
            obs_y = f_true[obs_idx] + sigma * rng.standard_normal(12)
            mu, cov = gp_posterior(K, obs_idx, obs_y, sigma)

            kg1 = exact_1step_kg_all_nodes(mu, cov, sigma)
            nei1 = exact_1step_nei_all_nodes(mu, cov)
            scale_ratio = float(np.max(kg1)) / (float(np.max(nei1)) + 1e-9)

            cand = rng.integers(0, graph.n_nodes, size=(8, 6))
            q_kg, q_nei = eval_q_kg_q_nei_batch(
                cand, mu, cov, sigma, Z_qmc, canonical_sort=True, compute_nei=True
            )
            valid = q_kg > 1e-6
            if np.any(valid):
                ratios_unnorm.extend((q_nei[valid] / q_kg[valid]).tolist())
                ratios_norm.extend(((scale_ratio * q_nei[valid]) / q_kg[valid]).tolist())

    med_unnorm = float(np.median(ratios_unnorm))
    med_norm = float(np.median(ratios_norm))
    assert med_unnorm > 5.0, (
        f"Expected strong M4/M3 collision at sigma={sigma}, got median ratio {med_unnorm:.2f}"
    )
    assert 0.2 <= med_norm <= 3.0, (
        f"Normalized M4/M3 ratio out of aligned range: {med_norm:.2f}"
    )
    return {
        "sigma": sigma,
        "unnormalized_m4_over_m3_median": round(med_unnorm, 2),
        "unnormalized_m4_over_m3_p90": round(float(np.percentile(ratios_unnorm, 90)), 2),
        "normalized_m4_over_m3_median": round(med_norm, 2),
        "normalized_m4_over_m3_p90": round(float(np.percentile(ratios_norm, 90)), 2),
    }


# ---------------------------------------------------------------------------
# Main Paired Benchmark (Track A: Known HP + Red-Team 3 + Track B: Unknown HP)
# ---------------------------------------------------------------------------

def run_full_benchmark(
    n_trials_known: int = 60,
    n_trials_unknown: int = 40,
    budget_B: int = 24,
    batch_q: int = 6,
    n_qmc: int = 32,
) -> Dict[str, object]:
    t_total_start = time.perf_counter()

    # Precompute all 4 FEM graphs once (Must-Fix #4)
    t_fem_start = time.perf_counter()
    graphs = build_benchmark_graphs()
    fem_precomp_ms = (time.perf_counter() - t_fem_start) * 1000.0

    Z_qmc = make_antithetic_sobol_normals(n_samples=n_qmc, dim=batch_q, seed=2026)

    # --- Run Red-Team Tests 1, 2, and M4/M3 Collision Diagnostics ---
    rt1 = run_red_team_1(graphs, budget_B=budget_B)
    rt2 = run_red_team_2(graphs, Z_qmc)
    rt3_collision = measure_m4_m3_collision_ratio(graphs, Z_qmc, sigma=2.0)

    # --- Track A: Known-HP Paired Benchmark (4 topologies x 3 sigmas) ---
    topo_names = ["asym 32", "asym 64", "star5", "cycle"]
    sigmas = [0.35, 1.0, 2.0]

    track_a_results: Dict[str, Dict[str, object]] = {}
    timing_accum: Dict[str, List[float]] = {
        "v4.1": [],
        "v3_la_kg": [],
        "gp_ucb": [],
        "v4.1_norm_no_gate": [],
        "v4.1_unnorm_m4": [],
        "seq_1step_kg_oracle": [],
    }

    master_rng = np.random.default_rng(424242)

    for gname in topo_names:
        graph = graphs[gname]
        K = graph.kernel(kappa=2.5, alpha=3.0)
        track_a_results[gname] = {}

        for sigma in sigmas:
            methods = ["v4.1", "v3_la_kg", "gp_ucb"]
            if abs(sigma - 2.0) < 1e-9:
                methods += ["v4.1_norm_no_gate", "v4.1_unnorm_m4", "seq_1step_kg_oracle"]

            regrets: Dict[str, List[float]] = {m: [] for m in methods}
            dups: Dict[str, List[float]] = {m: [] for m in methods}

            for _ in range(n_trials_known):
                f_true = sample_gp_prior(K, master_rng)
                noise_pool = master_rng.standard_normal(budget_B)
                init_idx = initial_space_filling_design(K, batch_q, master_rng)

                for m in methods:
                    t0 = time.perf_counter()
                    reg, diag = run_single_trial_known_hp(
                        graph=graph,
                        f_true=f_true,
                        noise_pool=noise_pool,
                        init_idx=init_idx,
                        sigma=sigma,
                        method=m,
                        Z_qmc=Z_qmc,
                        budget_B=budget_B,
                        batch_q=batch_q,
                    )
                    dt_ms = (time.perf_counter() - t0) * 1000.0
                    timing_accum[m].append(dt_ms)
                    regrets[m].append(reg)
                    dups[m].append(diag["within_batch_dups"])

            cell: Dict[str, object] = {}
            arrs = {m: np.asarray(regrets[m], dtype=np.float64) for m in methods}
            for m in methods:
                a = arrs[m]
                cell[m] = {
                    "mean_loss": round(float(np.mean(a)), 5),
                    "std_loss": round(float(np.std(a, ddof=1)), 5),
                    "median_loss": round(float(np.median(a)), 5),
                    "mean_within_batch_dups": round(float(np.mean(dups[m])), 3),
                }

            cell["wilcoxon_v41_vs_v3"] = round(wilcoxon_p(arrs["v4.1"], arrs["v3_la_kg"]), 6)
            cell["wilcoxon_v41_vs_ucb"] = round(wilcoxon_p(arrs["v4.1"], arrs["gp_ucb"]), 6)
            if "seq_1step_kg_oracle" in arrs:
                cell["wilcoxon_v41_vs_unnorm_m4"] = round(
                    wilcoxon_p(arrs["v4.1"], arrs["v4.1_unnorm_m4"]), 6
                )
                cell["wilcoxon_v41_vs_oracle"] = round(
                    wilcoxon_p(arrs["v4.1"], arrs["seq_1step_kg_oracle"]), 6
                )
                cell["gap_to_oracle"] = round(
                    float(np.mean(arrs["v4.1"]) - np.mean(arrs["seq_1step_kg_oracle"])), 5
                )

            track_a_results[gname][f"sigma={sigma}"] = cell

    # Red-Team 3 verification: at sigma=2.0, v4.1 (lambda=0) restores re-sampling
    # compared to unnormalized M4 across all 4 topologies.
    rt3_summary = {}
    for gname in topo_names:
        c = track_a_results[gname]["sigma=2.0"]
        dups_v4 = c["v4.1"]["mean_within_batch_dups"]
        dups_unnorm = c["v4.1_unnorm_m4"]["mean_within_batch_dups"]
        assert dups_v4 > dups_unnorm, (
            f"Red-Team 3 FAILED on {gname}: v4.1 dups ({dups_v4}) <= unnorm M4 ({dups_unnorm})"
        )
        rt3_summary[gname] = {
            "v4.1_loss": c["v4.1"]["mean_loss"],
            "v4.1_dups": dups_v4,
            "v4.1_norm_no_gate_loss": c["v4.1_norm_no_gate"]["mean_loss"],
            "v4.1_unnorm_m4_loss": c["v4.1_unnorm_m4"]["mean_loss"],
            "v4.1_unnorm_m4_dups": dups_unnorm,
            "v3_la_kg_loss": c["v3_la_kg"]["mean_loss"],
            "gp_ucb_loss": c["gp_ucb"]["mean_loss"],
            "seq_1step_kg_oracle_loss": c["seq_1step_kg_oracle"]["mean_loss"],
            "gap_v41_to_oracle": c["gap_to_oracle"],
        }

    # --- Track B: Unknown-HP Decoupled Track (5-Point Profile Grid vs Laplace Sigma) ---
    track_b_results: Dict[str, Dict[str, object]] = {}
    timing_unknown: Dict[str, List[float]] = {"profile_grid": [], "laplace_sigma": []}

    for gname in ["asym 32", "star5"]:
        graph = graphs[gname]
        K_true = graph.kernel(kappa=2.5, alpha=3.0)
        track_b_results[gname] = {}
        for sigma in sigmas:
            reg_pg: List[float] = []
            reg_lp: List[float] = []
            for _ in range(n_trials_unknown):
                f_true = sample_gp_prior(K_true, master_rng)
                noise_pool = master_rng.standard_normal(budget_B)
                init_idx = initial_space_filling_design(K_true, batch_q, master_rng)

                t0 = time.perf_counter()
                r_pg = run_single_trial_unknown_hp(
                    graph, f_true, noise_pool, init_idx, sigma, "profile_grid", Z_qmc,
                    budget_B=budget_B, batch_q=batch_q,
                )
                timing_unknown["profile_grid"].append((time.perf_counter() - t0) * 1000.0)
                reg_pg.append(r_pg)

                t0 = time.perf_counter()
                r_lp = run_single_trial_unknown_hp(
                    graph, f_true, noise_pool, init_idx, sigma, "laplace_sigma", Z_qmc,
                    budget_B=budget_B, batch_q=batch_q,
                )
                timing_unknown["laplace_sigma"].append((time.perf_counter() - t0) * 1000.0)
                reg_lp.append(r_lp)

            a_pg = np.asarray(reg_pg, dtype=np.float64)
            a_lp = np.asarray(reg_lp, dtype=np.float64)
            track_b_results[gname][f"sigma={sigma}"] = {
                "profile_grid_mean_loss": round(float(np.mean(a_pg)), 5),
                "profile_grid_std_loss": round(float(np.std(a_pg, ddof=1)), 5),
                "laplace_sigma_mean_loss": round(float(np.mean(a_lp)), 5),
                "laplace_sigma_std_loss": round(float(np.std(a_lp, ddof=1)), 5),
                "wilcoxon_p": round(wilcoxon_p(a_pg, a_lp), 6),
            }

    total_wall_sec = time.perf_counter() - t_total_start

    # Timing summary & honest 3600-trial projection
    timing_summary = {}
    for m, vals in timing_accum.items():
        if vals:
            mean_ms = float(np.mean(vals))
            timing_summary[m] = {
                "mean_ms_per_trial": round(mean_ms, 3),
                "p95_ms_per_trial": round(float(np.percentile(vals, 95)), 3),
                "projected_3600_trials_sec": round(mean_ms * 3600.0 / 1000.0, 2),
            }
    for m, vals in timing_unknown.items():
        mean_ms = float(np.mean(vals))
        timing_summary[f"unknown_hp_{m}"] = {
            "mean_ms_per_trial": round(mean_ms, 3),
            "p95_ms_per_trial": round(float(np.percentile(vals, 95)), 3),
            "projected_3600_trials_sec": round(mean_ms * 3600.0 / 1000.0, 2),
        }

    return {
        "config": {
            "kappa": 2.5,
            "alpha": 3.0,
            "budget_B": budget_B,
            "batch_q": batch_q,
            "n_trials_known_per_cell": n_trials_known,
            "n_trials_unknown_per_cell": n_trials_unknown,
            "n_qmc": n_qmc,
            "blas_threads": {
                "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", "unset"),
                "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "unset"),
                "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS", "unset"),
            },
            "fem_precompute_all4_ms": round(fem_precomp_ms, 3),
            "total_wall_clock_sec": round(total_wall_sec, 2),
        },
        "red_team_1_mesh_invariance": rt1,
        "red_team_2_1swap_monotonicity": rt2,
        "red_team_3_sigma2_collision_and_oracle": {
            "passed": True,
            "m4_m3_collision_diagnostics": rt3_collision,
            "by_topology": rt3_summary,
        },
        "track_a_known_hp": track_a_results,
        "track_b_unknown_hp": track_b_results,
        "timing_ms": timing_summary,
    }


if __name__ == "__main__":
    results = run_full_benchmark(
        n_trials_known=60,
        n_trials_unknown=25,
        budget_B=24,
        batch_q=6,
        n_qmc=32,
    )
    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"ALL RED-TEAM ASSERTIONS PASSED. Total wall time: {results['config']['total_wall_clock_sec']} s")
    print(f"Saved: {out_path}")
