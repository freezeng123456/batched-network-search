"""
Reproducible v3 Benchmark for 10_batched-network-search.

Protocol:
  - Strictly SPD P1-FEM Kirchhoff Whittle-Matern SPDE kernel (asserts min_eig > 1e-10).
  - Noise grid: sigma in {0.35, 1.0, 2.0} (SNR = 1/sigma^2 in {8.16, 1.00, 0.25}).
  - 4 topologies: asymmetric (ppu=32, 64), star5 (ppu=32), cycle_network (ppu=32).
  - Large sample size n_fields = 300 per configuration (3,600 total fields).
  - 5 algorithms evaluated on identical f_true fields with independent obs noise:
      1. Static Equal-Spacing (`static_equal`)
      2. Two-Stage Adaptive Equal-Spacing (`two_stage_equal`)
      3. 3-Batch GP-UCB (`batched_gp_ucb`)
      4. v2 ROB-TTTS-GP (`rob_ttts_gp`)
      5. v3 LA-KG-GP (`lakg_gp`)
  - Paired 5,000-resample Bootstrap 95% CI for mean loss ratio + paired
    Wilcoxon signed-rank p-values comparing v3 against UCB, Two-Stage, v2 ROB,
    and Static.
"""
import json
import os
import time
import numpy as np
from scipy.stats import wilcoxon
from improved_algo import (
    build_metric_graph_spde,
    get_topology_edges,
    run_static_equal,
    run_two_stage_equal,
    run_batched_gp_ucb,
    run_rob_ttts_gp,
    run_lakg_gp,
)


def paired_ratio_ci(a, b, n_boot=5000, seed=0):
    """Paired bootstrap 95% CI for mean(a) / mean(b) and Wilcoxon p-value."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    rng = np.random.default_rng(seed)
    n = len(a)
    idx = rng.integers(0, n, size=(n_boot, n))
    ratios = np.mean(a[idx], axis=1) / np.maximum(np.mean(b[idx], axis=1), 1e-12)
    lo, hi = np.percentile(ratios, [2.5, 97.5])
    diff = a - b
    if np.all(np.abs(diff) < 1e-15):
        pval = 1.0
    else:
        _, pval = wilcoxon(a, b)
    return {
        "ratio": round(float(np.mean(a) / max(np.mean(b), 1e-12)), 3),
        "ci95": [round(float(lo), 3), round(float(hi), 3)],
        "wilcoxon_p": float(f"{pval:.3e}"),
        "mean_diff": round(float(np.mean(diff)), 4),
    }


def run_benchmarks():
    assert os.environ.get("OPENBLAS_NUM_THREADS") == "1", (
        "Please run with OPENBLAS_NUM_THREADS=1 for reproducible single-thread BLAS."
    )
    configs = [
        ("asymmetric", 32, 24),
        ("asymmetric", 64, 24),
        ("star5", 32, 24),
        ("cycle_network", 32, 24),
    ]
    n_fields = 300
    results = []
    t_total = time.time()

    for noise_std in [0.35, 1.0, 2.0]:
        snr = round(1.0 / (noise_std ** 2), 3)
        for topo, ppu, budget in configs:
            t0 = time.time()
            edges = get_topology_edges(topo)
            K, meta = build_metric_graph_spde(edges, ppu=ppu, kappa=2.5, alpha=3)
            L_chol = np.linalg.cholesky(K + 1e-11 * np.eye(meta["n_nodes"]))
            arc_order = meta["arc_order"]

            l_stat, l_two, l_ucb, l_rob, l_v3 = [], [], [], [], []
            rng_fields = np.random.default_rng(2026 + ppu + int(noise_std * 100))
            for s in range(n_fields):
                f_true = L_chol @ rng_fields.standard_normal(meta["n_nodes"])
                l_stat.append(
                    run_static_equal(
                        K, arc_order, f_true, noise_std, budget,
                        np.random.default_rng(10000 + s),
                    )
                )
                l_two.append(
                    run_two_stage_equal(
                        K, arc_order, f_true, noise_std, budget,
                        np.random.default_rng(20000 + s),
                    )
                )
                l_ucb.append(
                    run_batched_gp_ucb(
                        K, f_true, noise_std, budget,
                        np.random.default_rng(30000 + s),
                    )
                )
                l_rob.append(
                    run_rob_ttts_gp(
                        K, f_true, noise_std, budget,
                        np.random.default_rng(40000 + s),
                    )
                )
                l_v3.append(
                    run_lakg_gp(
                        K, arc_order, f_true, noise_std, budget,
                        np.random.default_rng(50000 + s),
                    )
                )

            vs_ucb = paired_ratio_ci(l_v3, l_ucb, seed=1)
            vs_two = paired_ratio_ci(l_v3, l_two, seed=2)
            vs_rob = paired_ratio_ci(l_v3, l_rob, seed=3)
            vs_stat = paired_ratio_ci(l_v3, l_stat, seed=4)
            dt = round(time.time() - t0, 2)

            row = {
                "noise_std": noise_std,
                "snr": snr,
                "topology": topo,
                "ppu": ppu,
                "n_nodes": meta["n_nodes"],
                "min_eig_K": float(f"{meta['min_eig']:.3e}"),
                "n_fields": n_fields,
                "budget": budget,
                "elapsed_sec": dt,
                "mean_loss": {
                    "static_equal": round(float(np.mean(l_stat)), 4),
                    "two_stage_equal": round(float(np.mean(l_two)), 4),
                    "batched_gp_ucb": round(float(np.mean(l_ucb)), 4),
                    "rob_ttts_gp_v2": round(float(np.mean(l_rob)), 4),
                    "lakg_gp_v3": round(float(np.mean(l_v3)), 4),
                },
                "v3_vs_ucb": vs_ucb,
                "v3_vs_two_stage": vs_two,
                "v3_vs_rob_v2": vs_rob,
                "v3_vs_static": vs_stat,
            }
            results.append(row)
            print(
                f"[sig={noise_std:.2f} {topo:13s} p={ppu:2d} N={meta['n_nodes']:3d} "
                f"eig={meta['min_eig']:.1e} {dt:5.1f}s] "
                f"Stat={row['mean_loss']['static_equal']:.4f} "
                f"2Stg={row['mean_loss']['two_stage_equal']:.4f} "
                f"UCB={row['mean_loss']['batched_gp_ucb']:.4f} "
                f"v2={row['mean_loss']['rob_ttts_gp_v2']:.4f} "
                f"v3={row['mean_loss']['lakg_gp_v3']:.4f} | "
                f"v3/UCB={vs_ucb['ratio']:.3f}x {vs_ucb['ci95']} p={vs_ucb['wilcoxon_p']:.2e} | "
                f"v3/2Stg={vs_two['ratio']:.3f}x {vs_two['ci95']} p={vs_two['wilcoxon_p']:.2e}",
                flush=True,
            )

    with open("results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"10 v3 benchmark complete in {time.time() - t_total:.1f}s.")


if __name__ == "__main__":
    run_benchmarks()
