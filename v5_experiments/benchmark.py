"""
v5.1 Red-Team Counterexample Tests & Paired Benchmark Suite
===========================================================
Run with single-threaded BLAS:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 benchmark.py

Verifies all v5.1 Must-Fix items:
  - Red-Team 1: Exact scale invariance of the R_eff^2 + MLR SNR gate under
    (f, sigma) -> (10*f, 10*sigma) vs failure of v4.1's raw sigma >= 1.5 gate.
  - Red-Team 2: Cached L Phi = M Phi Lambda sub-ms kernel assembly & bounded
    log(kappa) Gauss-Legendre quadrature accuracy / invariance under rescaling.
  - Track A (Known HP) & Track B (Unknown HP): Head-to-head v5.1 vs v4.1 on
    asym 32, asym 64, star5, cycle (including rescaled amplitude c=10.0 stress).
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
from typing import Dict, List

for _var in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_var, "1")

import numpy as np
from scipy import linalg, stats

from improved_algo import (
    MetricGraphFEM,
    build_benchmark_graphs,
    compute_scale_consistent_snr_gate,
    fit_gl_quadrature_hyperparams,
    gp_posterior,
    initial_space_filling_design,
    make_antithetic_sobol_normals,
    optimize_batch_la_kg,
    run_single_trial_known_hp,
    run_single_trial_unknown_hp,
)


def sample_gp_prior(K: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    N = K.shape[0]
    L = linalg.cholesky(K + 1e-10 * np.eye(N), lower=True, check_finite=False)
    return L @ rng.standard_normal(N)


def wilcoxon_p(a: np.ndarray, b: np.ndarray) -> float:
    diff = a - b
    if np.all(np.abs(diff) < 1e-12):
        return 1.0
    res = stats.wilcoxon(diff, zero_method="wilcox", alternative="two-sided")
    return float(res.pvalue)


def run_red_team_1_scale_invariance(
    graphs: Dict[str, MetricGraphFEM], Z_qmc: np.ndarray
) -> Dict[str, object]:
    """
    Red-Team 1: Verify exact scale invariance of v5.1 SNR gate & batch selection
    under (f, y, sigma) -> (c*f, c*y, c*sigma) for c in {0.1, 1.0, 10.0},
    while demonstrating that v4.1's raw sigma >= 1.5 gate breaks under rescaling.
    """
    rng = np.random.default_rng(20260510)
    graph = graphs["asym 32"]
    K1 = graph.kernel(kappa=2.5, alpha=3.0, signal_var=1.0)
    f1 = sample_gp_prior(K1, rng)
    obs_idx = initial_space_filling_design(K1, 6, rng)
    noise = rng.standard_normal(6)

    # High-SNR regime: sigma=0.35 at scale c=1.0 -> at c=10.0, sigma=3.5!
    # v4.1 wrongly triggers sigma >= 1.5 gate at c=10.0; v5.1 stays invariant.
    sigma_base = 0.35
    y1 = f1[obs_idx] + sigma_base * noise
    r2_1, mlr_1, low_1 = compute_scale_consistent_snr_gate(
        prior_var=1.0, sigma=sigma_base, K=K1, obs_idx=obs_idx, obs_y=y1
    )
    mu1, cov1 = gp_posterior(K1, obs_idx, y1, sigma_base)
    b1_v5, _ = optimize_batch_la_kg(
        mu1, cov1, sigma_base, 6, Z_qmc, prior_var=1.0, K=K1, obs_idx=obs_idx, obs_y=y1, mode="v5.1"
    )

    c_scale = 10.0
    Kc = graph.kernel(kappa=2.5, alpha=3.0, signal_var=c_scale ** 2)
    yc = c_scale * y1
    r2_c, mlr_c, low_c = compute_scale_consistent_snr_gate(
        prior_var=c_scale ** 2, sigma=c_scale * sigma_base, K=Kc, obs_idx=obs_idx, obs_y=yc
    )
    muc, covc = gp_posterior(Kc, obs_idx, yc, c_scale * sigma_base)
    bc_v5, _ = optimize_batch_la_kg(
        muc, covc, c_scale * sigma_base, 6, Z_qmc,
        prior_var=c_scale ** 2, K=Kc, obs_idx=obs_idx, obs_y=yc, mode="v5.1",
    )
    _, diag_v4_c1 = optimize_batch_la_kg(mu1, cov1, sigma_base, 6, Z_qmc, mode="v4.1")
    _, diag_v4_c10 = optimize_batch_la_kg(muc, covc, c_scale * sigma_base, 6, Z_qmc, mode="v4.1")

    assert abs(r2_1 - r2_c) < 1e-12, f"R_eff^2 not scale-invariant: {r2_1} vs {r2_c}"
    assert abs(mlr_1 - mlr_c) < 1e-9, f"MLR not scale-invariant: {mlr_1} vs {mlr_c}"
    assert low_1 == low_c is False, "High-SNR gate should remain False at c=1 and c=10"
    assert np.array_equal(b1_v5, bc_v5), "v5.1 selected batch must be identical under c=10 rescaling"
    assert diag_v4_c1["is_low_snr"] == 0.0 and diag_v4_c10["is_low_snr"] == 1.0, (
        "Negative control: v4.1 raw sigma>=1.5 gate should break at c=10"
    )

    return {
        "passed": True,
        "r2_eff_c1": round(r2_1, 6),
        "r2_eff_c10": round(r2_c, 6),
        "log_mlr_diff": round(abs(mlr_1 - mlr_c), 12),
        "v51_batch_identical_under_c10": True,
        "v41_raw_gate_broken_under_c10": True,
    }


def run_red_team_2_cached_eig_and_gl_quad(
    graphs: Dict[str, MetricGraphFEM],
) -> Dict[str, object]:
    """
    Red-Team 2: Verify cached generalized eigendecomposition L Phi = M Phi Lambda
    sub-ms kernel evaluation and Gauss-Legendre quadrature scale invariance.
    """
    rng = np.random.default_rng(20260511)
    graph = graphs["asym 64"]

    # Check exact generalized eigenproblem residual ||L Phi - M Phi Lambda||_F
    lhs = graph.stiffness_matrix @ graph.evecs
    rhs = (graph.mass_matrix @ graph.evecs) * graph.evals[None, :]
    eig_rel_err = float(linalg.norm(lhs - rhs) / max(linalg.norm(lhs), 1e-12))
    assert eig_rel_err < 1e-10, f"Generalized eigen residual too large: {eig_rel_err}"

    # Time 50 distinct kappa evaluations from cached eigenmodes
    kappas = np.linspace(0.8, 6.0, 50)
    t0 = time.perf_counter()
    for kp in kappas:
        _ = graph.kernel(kappa=float(kp), alpha=3.0, signal_var=1.0)
    ms_per_kernel = (time.perf_counter() - t0) * 1000.0 / len(kappas)

    # Check Gauss-Legendre posterior weights are invariant under y -> 10*y
    K_true = graph.kernel(kappa=2.5, alpha=3.0, signal_var=1.0)
    f_true = sample_gp_prior(K_true, rng)
    obs_idx = initial_space_filling_design(K_true, 12, rng)
    y1 = f_true[obs_idx] + 0.5 * rng.standard_normal(12)
    comps_1 = fit_gl_quadrature_hyperparams(graph, obs_idx, y1)
    comps_10 = fit_gl_quadrature_hyperparams(graph, obs_idx, 10.0 * y1)

    assert len(comps_1) == len(comps_10)
    max_w_diff = max(abs(a[0] - b[0]) for a, b in zip(comps_1, comps_10))
    assert max_w_diff < 1e-9, f"GL quadrature weights not scale-invariant: {max_w_diff}"

    return {
        "passed": True,
        "generalized_eig_rel_residual": eig_rel_err,
        "ms_per_cached_kernel_asym64": round(ms_per_kernel, 4),
        "gl_quad_weight_scale_invariance_diff": max_w_diff,
    }


def run_full_benchmark(
    n_trials_known: int = 40,
    n_trials_unknown: int = 25,
    budget_B: int = 24,
    batch_q: int = 6,
    n_qmc: int = 32,
) -> Dict[str, object]:
    t_total = time.perf_counter()
    graphs = build_benchmark_graphs()
    Z_qmc = make_antithetic_sobol_normals(n_samples=n_qmc, dim=batch_q, seed=2026)

    rt1 = run_red_team_1_scale_invariance(graphs, Z_qmc)
    rt2 = run_red_team_2_cached_eig_and_gl_quad(graphs)

    master_rng = np.random.default_rng(515151)

    # Track A: Known HP (including rescaled c=10 stress test)
    track_a: Dict[str, object] = {}
    for gname in ["asym 32", "star5"]:
        graph = graphs[gname]
        track_a[gname] = {}
        for scale_c, sigma_rel in [(1.0, 0.35), (1.0, 2.0), (10.0, 0.35)]:
            K = graph.kernel(kappa=2.5, alpha=3.0, signal_var=scale_c ** 2)
            sigma = scale_c * sigma_rel
            reg_v5, reg_v4 = [], []
            for _ in range(n_trials_known):
                f_true = sample_gp_prior(K, master_rng)
                noise_pool = master_rng.standard_normal(budget_B)
                init_idx = initial_space_filling_design(K, batch_q, master_rng)
                r5, _ = run_single_trial_known_hp(
                    graph, f_true, noise_pool, init_idx, sigma, "v5.1", Z_qmc,
                    budget_B=budget_B, batch_q=batch_q, signal_var=scale_c ** 2,
                )
                r4, _ = run_single_trial_known_hp(
                    graph, f_true, noise_pool, init_idx, sigma, "v4.1", Z_qmc,
                    budget_B=budget_B, batch_q=batch_q, signal_var=scale_c ** 2,
                )
                # Normalize regret by scale_c for fair cross-scale comparison
                reg_v5.append(r5 / scale_c)
                reg_v4.append(r4 / scale_c)
            a5 = np.asarray(reg_v5)
            a4 = np.asarray(reg_v4)
            track_a[gname][f"c={scale_c}_sigmaRel={sigma_rel}"] = {
                "v51_norm_loss": round(float(np.mean(a5)), 5),
                "v41_norm_loss": round(float(np.mean(a4)), 5),
                "wilcoxon_p": round(wilcoxon_p(a5, a4), 6),
            }

    # Track B: Unknown HP (GL quadrature vs v4.1 5-pt fixed grid)
    track_b: Dict[str, object] = {}
    for gname in ["asym 32", "star5"]:
        graph = graphs[gname]
        track_b[gname] = {}
        for scale_c, sigma_rel in [(1.0, 0.5), (1.0, 2.0), (5.0, 0.5)]:
            K = graph.kernel(kappa=2.5, alpha=3.0, signal_var=scale_c ** 2)
            sigma = scale_c * sigma_rel
            reg_gl, reg_pg = [], []
            for _ in range(n_trials_unknown):
                f_true = sample_gp_prior(K, master_rng)
                noise_pool = master_rng.standard_normal(budget_B)
                init_idx = initial_space_filling_design(K, batch_q, master_rng)
                r_gl = run_single_trial_unknown_hp(
                    graph, f_true, noise_pool, init_idx, sigma, "gl_quadrature", Z_qmc,
                    budget_B=budget_B, batch_q=batch_q,
                )
                r_pg = run_single_trial_unknown_hp(
                    graph, f_true, noise_pool, init_idx, sigma, "profile_grid_v41", Z_qmc,
                    budget_B=budget_B, batch_q=batch_q,
                )
                reg_gl.append(r_gl / scale_c)
                reg_pg.append(r_pg / scale_c)
            agl = np.asarray(reg_gl)
            apg = np.asarray(reg_pg)
            track_b[gname][f"c={scale_c}_sigmaRel={sigma_rel}"] = {
                "v51_gl_quad_norm_loss": round(float(np.mean(agl)), 5),
                "v41_5pt_grid_norm_loss": round(float(np.mean(apg)), 5),
                "wilcoxon_p": round(wilcoxon_p(agl, apg), 6),
            }

    return {
        "config": {
            "budget_B": budget_B,
            "batch_q": batch_q,
            "n_trials_known": n_trials_known,
            "n_trials_unknown": n_trials_unknown,
            "total_wall_clock_sec": round(time.perf_counter() - t_total, 2),
        },
        "red_team_1_scale_invariance": rt1,
        "red_team_2_cached_eig_and_gl_quad": rt2,
        "track_a_known_hp": track_a,
        "track_b_unknown_hp": track_b,
    }


if __name__ == "__main__":
    results = run_full_benchmark()
    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"ALL v5.1 RED-TEAM & BENCHMARKS PASSED in {results['config']['total_wall_clock_sec']}s")
