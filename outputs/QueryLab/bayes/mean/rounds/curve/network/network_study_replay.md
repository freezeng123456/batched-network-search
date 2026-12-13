# Independent replay of the connected-network trial

The held-out transfer test is inconclusive. Density divided by equal arclength gave a best-visited loss ratio of **1.133 [0.897, 1.491]** at the one-fifth split. The registered upper endpoint had to fall below one. No single omitted block changes the direction of the combined estimate.

## Method and scope

Run `python -B network_study_replay.py` from the trial directory. The script reads frozen data, saves `records/network_study_replay.json`, and uses one numerical thread. It independently computes the empirical means and ratios from loss arrays. It resamples 128 whole blocks of 64 paths 20,000 times per graph, with shared multiplicities across policies and budgets. Seeds were 371752 for star and 371753 for held-out. For interior-only means the denominator counts eligible paths in each resample. Intervals are percentile 95%, conditional on the learned designs. All combined ratios are equal averages of the two budget-specific ratios of means.

The initial calculation preceded reading `records/contrasts.json`. The final script checks all 2,715 published estimates and endpoints after computing results. Maximum absolute discrepancy was 6.22 × 10⁻¹⁵. The complete verified replay took 11.665 seconds wall and 3.478 seconds CPU on this run. This is additional statistical verification time. The original field, posterior and recommendation values were taken from the saved arrays.

Development data recover the equal-length winners (first fractions 0.50 and 0.20 for 100 and 200 visits) and the common fractions 0.50 and 0.35. Registered hashes, the two first-list reconstructions from lengths and training histograms, and duplicate policies' losses and recommendation indices pass. Geometric leaf flags agree for all paths. On 2,746 star and 1,848 held-out leaf maxima every best-visited gap was zero. Recommendation gaps were zero exactly when the learner recommended the winning vertex on those paths.

## Descriptive comparisons

| Graph | Split and outcome | Density / length, 100 | 200 | Combined with interval |
|---|---|---:|---:|---:|
| Star | One fifth, visited | 1.636 | 0.996 | 1.316 [1.051, 1.668] |
| Held | One fifth, visited | 1.155 | 1.111 | 1.133 [0.897, 1.491] |
| Star | Common, visited | 1.316 | 1.085 | 1.201 [0.933, 1.643] |
| Held | Common, visited | 1.266 | 1.436 | 1.351 [1.119, 1.667] |
| Star | One fifth, recommendation | 1.069 | 0.994 | 1.032 [0.998, 1.066] |
| Held | One fifth, recommendation | 1.002 | 1.003 | 1.003 [0.971, 1.035] |
| Star | Common, recommendation | 0.977 | 0.958 | 0.968 [0.932, 1.00027] |
| Held | Common, recommendation | 0.942 | 0.995 | 0.968 [0.939, 0.99945] |

On the held graph the one-fifth density and length policies had 1.625 [1.340, 2.011] and 1.426 [1.225, 1.685] times the tuned policy's combined best-visited loss. Their recommendation ratios against tuned were 1.006 [0.974, 1.039] and 1.003 [0.979, 1.029]. The common-split recommendation contrast mostly reflects 100 visits. Its endpoint close to one and the many secondary comparisons warrant caution.

## Influence checks

Each marginal share below uses the largest 82 of 8,192 losses for that policy. For the trimmed ratio both policies lose the same 82 paths with largest absolute paired loss differences at each budget. These are descriptive diagnostics on the original trial.

| Graph | Visits | Top 1% share, density | Length | Ratio omitting any one block | Trimmed ratio |
|---|---:|---:|---:|---:|---:|
| Star | 100 | 52.52% | 53.91% | 1.562–1.795 | 1.474 |
| Star | 200 | 63.95% | 73.44% | 0.850–1.097 | 1.202 |
| Held | 100 | 50.48% | 52.53% | 1.095–1.267 | 1.158 |
| Held | 200 | 55.84% | 59.58% | 0.961–1.238 | 1.152 |

Omitting any one block jointly gave combined ratios of 1.257–1.395 on star and 1.058–1.195 on held. At 200 visits alone, 17 star and one held omission reversed the direction. On held, density won 2,953 paths and lost 3,345 at 100 visits, then won 2,979 and lost 3,340 at 200. The rest were ties. Extreme losses contribute heavily to uncertainty, but the held-out direction persists under paired trimming. Trimming changes the estimand and cannot replace the registered interval.
