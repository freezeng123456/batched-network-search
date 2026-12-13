# Blinded implementation review of the connected-network trial

I reviewed the protocol, network, run, scoring, C interpolation, and three model and Hermite modules statically. I saw no outcomes and ran no benchmark. **No critical defect found in the primary comparison.** I could not verify graph selection, actual file hashes, run provenance, timings, or convergence from these sources alone.

## Checks passed

* The generator and kernel target the same Kirchhoff model. Squaring the dimensionless innovation operator (D+1)³ and integrating by parts yields interior weights 1, 3, 3, 1 and the boundary matrix B in exact_graph_draw.py. The signs in the endpoint precision remove that boundary term. The basis shares values and second derivatives and enforces zero total outward slope. The resolvent's second Taylor coefficient divided by κ⁴ gives the inverse cube. Draws and covariances use the same normalization.
* The density, development and evaluation streams have separate tags. Each 64-path block shares latent fields, visit-index noise, posterior draws and synthetic observation noise across budgets and policies. The posterior residual uses independent prior draws and simulated observation noise. Only first readings enter the second list. Tuning is confined to the star. Prior integration on the held graph is prescribed.
* All first lists start with one copy of each vertex. Density and length use the same count rounding and interior quantile rule. The posterior placement algorithm is shared. The Hermite maximum routine checks knots and potentially winning stationary points. Recommendations select an observed site using all noisy readings. The C upper triangle becomes the lower triangle passed to LAPACK, with observation variance added once.
* The primary statistic is the arithmetic mean of the two budget-specific ratios of mean losses. Resampling all 128 blocks jointly preserves dependence from shared posterior banks and paths. Conditional denominators are recomputed in each replicate. Inference concerns these trained designs and this held graph. Percentile intervals are approximate, especially if a few rare misses dominate means.

## Reporting cautions

* The gains label in network_score.py line 116 overstates the feedback evidence. First loss minus final loss is nonnegative by construction. The open-loop contrast compares adaptive placement against one fixed second list. It combines using observations and changing placement.
* The leaf flag in run.py line 95 tests for any endpoint. At a junction, a maximum would require all outward derivatives to be nonpositive and sum to zero, a probability-zero event under the model. Check recorded endpoint degrees before calling all such flags leaves.
* Timers are aggregated over calls, with shared posterior banks and duplicated settings computed once. Report amortized times and include density learning, development, verification, scoring and any separately timed preparation. Individual trajectory timings are unavailable in the reviewed code.
* The program checks the chosen policy file. The star density file is reloaded separately. Verify its provenance and the registered graph hash outside this review. Distinguish the spatial approximation checks from uncertainty in the learned density. A mesh check at fixed design cannot establish robustness to retraining.
