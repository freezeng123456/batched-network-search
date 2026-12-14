"""
Reproducible v2 Benchmark for 10_batched-network-search.

Addresses all P0/P1 findings from the adversarial audit:
  - Uses strictly SPD Kirchhoff Whittle-Matern SPDE kernel (asserts min_eig > 0).
  - Tests BOTH sigma = 0.35 and sigma = 1.0 on asymmetric (ppu=32, 64), star5 (ppu=32),
    and cycle_network (ppu=32).
  - Large sample size n_fields = 200 per setting with paired 5,000-resample Bootstrap
    95% CI and paired Wilcoxon signed-rank p-values against Batched-GP-UCB and
    Two-Stage Adaptive Equal-Spacing.
"""
import json
import numpy as np
from scipy.stats import wilcoxon
from improved_algo import (
    build_metric_graph_spde,
    get_topology_edges,
    run_static_equal,
    run_two_stage_equal,
    run_batched_gp_ucb,
    run_rob_ttts_gp,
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
    }


def run_benchmarks():
    configs = [
        ("asymmetric", 32, 24),
        ("asymmetric", 64, 24),
        ("star5", 32, 24),
        ("cycle_network", 32, 24),
    ]
    n_fields = 200
    results = []

    for noise_std in [0.35, 1.0]:
        for topo, ppu, budget in configs:
            edges = get_topology_edges(topo)
            K, meta = build_metric_graph_spde(edges, ppu=ppu, kappa=2.5, alpha=3)
            L_chol = np.linalg.cholesky(K + 1e-11 * np.eye(meta["n_nodes"]))
            arc_order = meta["arc_order"]

            l_stat, l_two, l_ucb, l_rob = [], [], [], []
            rng_fields = np.random.default_rng(2026 + ppu + int(noise_std * 100))
            for s in range(n_fields):
                f_true = L_chol @ rng_fields.standard_normal(meta["n_nodes"])
                l_stat.append(run_static_equal(K, arc_order, f_true, noise_std, budget, np.random.default_rng(10000 + s)))
                l_two.append(run_two_stage_equal(K, arc_order, f_true, noise_std, budget, np.random.default_rng(20000 + s)))
                l_ucb.append(run_batched_gp_ucb(K, f_true, noise_std, budget, np.random.default_rng(30000 + s)))
                l_rob.append(run_rob_ttts_gp(K, f_true, noise_std, budget, np.random.default_rng(40000 + s)))

            vs_ucb = paired_ratio_ci(l_rob, l_ucb, seed=1)
            vs_two = paired_ratio_ci(l_rob, l_two, seed=2)
            row = {
                "noise_std": noise_std,
                "topology": topo,
                "ppu": ppu,
                "n_nodes": meta["n_nodes"],
                "min_eig_K": float(f"{meta['min_eig']:.3e}"),
                "n_fields": n_fields,
                "budget": budget,
                "mean_loss": {
                    "static_equal": round(float(np.mean(l_stat)), 4),
                    "two_stage_equal": round(float(np.mean(l_two)), 4),
                    "batched_gp_ucb": round(float(np.mean(l_ucb)), 4),
                    "rob_ttts_gp": round(float(np.mean(l_rob)), 4),
                },
                "rob_vs_ucb": vs_ucb,
                "rob_vs_two_stage": vs_two,
            }
            results.append(row)
            print(
                f"[sigma={noise_std:.2f} {topo:13s} ppu={ppu:2d} N={meta['n_nodes']:3d} min_eig={meta['min_eig']:.1e}] "
                f"Stat={row['mean_loss']['static_equal']:.4f} 2Stg={row['mean_loss']['two_stage_equal']:.4f} "
                f"UCB={row['mean_loss']['batched_gp_ucb']:.4f} ROB={row['mean_loss']['rob_ttts_gp']:.4f} | "
                f"vsUCB={vs_ucb['ratio']:.3f}x {vs_ucb['ci95']} (p={vs_ucb['wilcoxon_p']:.2e})"
            )

    with open("results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("10 v2 benchmark complete.")


if __name__ == "__main__":
    run_benchmarks()
