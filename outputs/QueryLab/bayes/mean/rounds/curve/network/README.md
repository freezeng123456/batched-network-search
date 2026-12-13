# Does the network design improve finite searches?

**No gain was established on the independently selected graph.** With a fifth of the budget spent before feedback, the learned first density gave 1.133 times the best-visit loss of equal arclength. The paired 95% interval was **0.897–1.491**. This interval includes both improvement and harm. The five-arm star gave **1.316 (1.051–1.668)**, favoring equal spacing. For these budgets I would start with equal spacing, including all vertices.

The clearest gain came from changing the first **count**. On the asymmetric graph at 100 visits, taking 50 equally spaced first visits in place of 20 cut mean best-visit loss by 46.0%. The paired interval for the reduction is 31.0%–57.8%, obtained by inverting the length/tuned ratio. At 200 visits, the star-tuned comparator already used 40 first visits, so that comparison was an exact tie. Both observations are secondary. No first fraction is claimed optimal at finite T.

[Protocol](protocol.md) · [Independent graph choice](held_graph.json) · [Design theorem](../DESIGN.md) · [Blinded code audit](trial_code_review.md) · [All paired intervals](records/contrasts.json)



## What was measured

The score of [Li, Sanz-Alonso and Yang, equation (13)](https://arxiv.org/pdf/2510.27643#page=7) credits the highest true value visited. The learner never sees that score during search. We also score the single visited site it would actually recommend by maximizing the posterior mean after all noisy readings. Both losses compare against the continuous maximum. Here the function is a full Kirchhoff Matérn draw of smoothness 2.5. The paper's sequential bounded-RKHS guarantee does not predict this trial's outcome.

Each graph has length five and six vertices. One is a five-arm star. The other has a triangular core with three unequal pendant arms. Both policies measured all six vertices first, including them in the first count. One spread the remaining first visits by length. The other used a histogram of inverse curvature at interior global winners raised to power 2/3, estimated from 65,536 separate prior paths per graph. Both used the same posterior simulation and quantile placement code in the second batch. The prior has inverse range parameter seven and average variance one. Noise SD is 0.35. We shared the latent paths, visit-index noise and posterior random numbers across policies.

The comparator selected among 12 designs per budget on 1,024 separate star paths, including greedy posterior variance, density and length at shares 20%, 35%, 50% and 65%. The [choices](records/chosen.json) were locked before both evaluations. Neither its settings nor the density estimator were tuned on the asymmetric graph. The primary statistic averages the two ratios of means on that graph equally. We resampled 128 paired blocks of 64 trajectories together across policies and budgets, with 20,000 bootstrap draws. The intervals condition on the fitted density and the development run. Other comparisons are descriptive without multiplicity adjustment.

## Results

The entries are mean losses in millionths of a field unit. D uses the learned density, L uses length and C uses the star-tuned comparator. A ratio above one favors L. The intervals in the last column compare best visits only.

| Graph | Visits | Best D | Best L | Best C | Recommend D | Recommend L | Recommend C | Best D/L, 95% interval |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Star | 100 | 761 | 465 | 301 | 27,892 | 26,092 | 26,989 | 1.636 (1.251–2.102) |
| Star | 200 | 99.4 | 99.8 | 99.8 | 14,920 | 15,010 | 15,010 | 0.996 (0.636–1.554) |
| Asymmetric | 100 | 761 | 659 | 356 | 28,634 | 28,585 | 28,409 | 1.155 (0.863–1.533) |
| Asymmetric | 200 | 97.1 | 87.4 | 87.4 | 15,662 | 15,610 | 15,610 | 1.111 (0.732–1.732) |

The average D/L **recommendation** ratio was 1.003 (0.971–1.035) on the asymmetric graph and 1.032 (0.998–1.066) on the star. Reaching a good location and identifying it from noisy measurements gave very different errors. On the asymmetric graph D/C for best visits was 1.625 (1.340–2.011). When both spatial policies used the same alternative split chosen on the star, 50% then 35% across the two budgets, D/L was 1.351 (1.119–1.667).

## Why the asymptotic prediction did not transfer

The [checks](diagnostic_plan.md) separate several explanations. The ratios below compare the trained density to length. They describe successive approximations to the problem and cannot establish a unique cause.

| Quantity | Star | Asymmetric |
|---|---:|---:|
| Large-budget coefficient estimated on independent winners | 0.840 | 0.866 |
| Same coefficient excluding the largest inverse curvature | 0.849 | 0.887 |
| Actual weighted posterior derivative variance at 100 visits | 1.147 | 1.044 |
| Actual weighted posterior derivative variance at 200 visits | 1.065 | 1.030 |
| Loss after the first list, average ratio | 1.429 | 1.183 |
| Loss after both batches, average ratio | 1.316 | 1.133 |

* **Model.** The [prior check](network_prior_check.md) with [numerical results](records/network_prior_check.json) found no mismatch. An independent spectral sum and the kernel agreed within \(7.55\times10^{-15}\) on 81 locations. All 16,384 evaluation paths, including their first two derivatives, matched at common knots across the two sampler resolutions. The learned density would improve the asymptotic coefficient even on independent winners. This comparison does not bound uncertainty under retraining.
* **Allocation.** Replacing the asymptotic local variance by the actual finite posterior gradient variance reverses the predicted direction on both graphs. This check weights by inverse curvature at the true interior winner. The finite first list has large holes near junctions. At 100 visits the maximum unmeasured interval on a star arm was 0.47 with density and 0.33 with length. Six of just 20 first readings were committed to vertices. The nominal first fraction alone cannot describe the resolution of those measurements.
* **Feedback and placement.** On the asymmetric graph the adaptive second list beat the fixed equal-count second list by 0.00572 (0.00547–0.00597) for D and 0.00610 (0.00586–0.00632) for L at 100 visits. At 200 the corresponding reductions were 0.00176 and 0.00174. This tests the complete decision rule against a particular fixed list. The realized losses were still 29–44 times the local single-peak quadratic proxy there. The worst 1% of paths accounted for 50–60% of those mean losses. Feedback helped substantially while occasional placement errors still mattered. [Diagnostic values](records/diagnosis.json)

An [independent replay](network_study_replay.md) reproduced 2,715 estimates and interval endpoints to within \(6.22\times10^{-15}\). Dropping any one block gave a held-out combined ratio between 1.058 and 1.195. The 200-visit result alone could change direction after dropping a single block.

The [post hoc location audit](network_tail.md) found that completely skipping the winning edge accounted for less than 6% of held-out loss. A broader failure occurred when no actual visit came as close to the peak along its edge as the preset second list would guarantee. Just 11 to 29 of 8,192 paths per one-fifth policy and budget met this test, accounting for **36–44% of mean loss**. Some of these occurred on the triangular core. This is a description of the recorded misses, not an estimate of the benefit of a repair.

## Numerical checks and limitations

The [bridge sampler](exact_graph_draw.md) and [independent resolvent calculation](exact_graph_cov.md) implement the full prior. [Bolin, Simas and Wallin](https://arxiv.org/abs/2609.18375) describe the bridge approach. Latent extrema and site values use quintic interpolation. Replaying the same decisions on 512 paths per graph at 1,024 in place of 512 intervals per unit changed individual best gaps by at most 0.00000121. The D/L ratios shifted by less than 0.00004.

Changing the **decision** grid from 64 to 128 intervals per unit moved the subset ratio from 2.191 to 1.873 on the star and from 0.737 to 0.695 on the asymmetric graph. The latter subset even favored the opposite policy to the full sample. These replay ratios do not replace the full trial. Direct covariance evaluation changed 8 of 256 star recommendations and 13 of 256 asymmetric recommendations relative to the interpolated kernel. The largest change in a checked group mean was 0.000403 on the star and 0.0000941 on the other graph. Avoid interpreting small recommendation differences as precise effects. [Star replay](records/checks_star.json) · [Asymmetric replay](records/checks_held.json)


## Cost and reproducibility

All six vertices and every repeat count toward T. The program reuses common posterior simulation draws within each block of 64 trajectories and evaluates identical configurations once. Times are process CPU seconds including Python startup and shutdown, followed by wall seconds on a heavily loaded shared machine. Several tasks ran concurrently. Summing wall times would double count that overlap.

| Task | CPU seconds | Wall seconds |
|---|---:|---:|
| Compile covariance interpolation helper | 0.21 | 0.18 |
| Star density learning and 24 development runs | 38.88 | 45.98 |
| Star evaluation | 138.79 | 661.29 |
| Asymmetric density learning and evaluation | 167.67 | 753.29 |
| Star sensitivity checks | 13.59 | 22.68 |
| Asymmetric sensitivity checks | 26.69 | 269.99 |
| Paired score intervals | 4.89 | 40.06 |
| Allocation and feedback checks | 5.47 | 40.85 |
| Independent prior verification | 35.18 | 339.11 |

The listed tasks took **431.37 CPU seconds**. Density learning alone used 14.05 CPU seconds on the star and 21.96 on the asymmetric graph, included above. Equal spacing required no training. On the asymmetric graph, the shared posterior bank used 1.31 ms per trajectory. Averaged across distinct settings, posterior updating used 0.167 ms, second placement 1.065 ms, scoring 0.089 ms and recommendation 0.413 ms per trajectory. Separate charges for sampling, preprocessing, tuning and storage appear in the [timing breakdown](records/costs.json). The independent statistical replay took a further 3.48 CPU seconds internally, and the audit of rare misses took 3.38 CPU seconds. The chart also took 10.18 CPU seconds after an initial 54.78 CPU seconds spent on an unsuccessful system font scan. The corrected render used bundled fonts. These timings exclude researcher inference and development work outside the trial.

The [source lock](records/code.sha256), [trained comparator lock](records/development.sha256) and [selection record](records/chosen.json) preserve the tested implementation. Use Python 3.12 with NumPy 2.3.5 and SciPy 1.18.1. The figure uses Matplotlib 3.11.2. To reproduce in a **new copy** of this folder, preserve the registered files and replace only the copy's generated outputs. The original command used macOS Accelerate with one thread. On Linux replace the compiler option `-dynamiclib` by `-shared` and keep the output name.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c records/plan.sha256 records/code.sha256
clang -O3 -fPIC -dynamiclib bilinear.c -o records/bilinear.dylib
python -B run.py development
shasum -a 256 records/chosen.json > records/chosen.sha256
python -B run.py star
python -B run.py held
python -B sensitivity.py star
python -B sensitivity.py held
python -B network_score.py
python -B diagnose.py
python -B network_prior_check.py
python -B figure.py
```

The two primary raw files are star trajectories (archived path `records/eval_star.npz`) and asymmetric trajectories (archived path `records/eval_held.npz`). The budget axis is 100 then 200. The policy axis is density, length, tuned, density at the common fraction and length at the common fraction. Raw first coordinates are in the design JSON files. The list archives store second locations as cumulative arclength in edge order. A design remains eligible when the posterior point it selects is suboptimal. No candidates were revised after viewing results.
