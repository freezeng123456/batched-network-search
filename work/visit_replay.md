# Independent audit of the locked five-site trial

**Scope.** I read the protocol, simulator and analysis as text. I neither imported nor ran the trial sources. The replay used the existing seed once, with no fitting or new data. The initial four-entry source and seed lock verified while only the first panel was present. I pinned both manifest digests when the results manifest arrived. The replay checks all eight files before and after. This establishes consistency with those files. The files alone cannot prove a historical absence of other runs.

**Reproduce** with `work/venv/bin/python -I -B work/visit_replay.py` at the workspace root. See [replay details](visit_replay.json) for the digests, counts, package versions and all independently computed numbers. The only output from the script is in the work directory.

## Model and decisions

I addressed the four PCG64 streams directly by panel and purpose. Within a stream the flattened innovations and errors have a fixed catalog order. A unit-variance Gaussian initial value and independent innovations scaled by √(1 − ρ²) give covariance ρ to the power of path distance. The independent-group model has no residual cross-group covariance. Both panels have 16,384 fields. Each policy shares its replicate's exact latent field and noise with the others. Decisions receive the readings for queried site indices only.

| Visits | Two and Exceed centers | Two center pairs selected | Three and Hidden centers | Neighbor pairs | Last endpoints |
|---:|---:|---:|---:|---:|---:|
| 256 | 188 | 34 | 171 | 37 | 11 |
| 4,096 | 3,016 | 540 | 2,733 | 584 | 195 |

One uses all centers. I fully sorted the initial observed center values for Two, Three and Hidden. I formed Hidden's last batch before reading any neighbor, using the left endpoint first for the final odd visit. Three ranked only readings from visited neighbors. In the frozen implementation, slicing to the first g centers occurs before ranking that set. Its Hidden branch uses only the center-based ranking despite running after Three. The frozen generator constructs all potential readings in advance, but no policy decision depends on an unvisited reading.

For Exceed the center reading has variance 2 and covariance c = ρᵈ with a candidate at distance d. Its posterior tail probability at b is Φ((c y − 2b)/√(4 − 2c²)). I sorted individual candidates by this probability, with fresh sites at 1/k and ties in catalog order. The frozen code instead ranks equal-probability pairs by the standardized excess. Even remaining budgets make the paired choice feasible. When fewer pairs beat the fresh-site threshold, the code fills consecutive fresh catalog entries starting at 5h. There are 5(k−h) such sites for at most k−h slots.

## Findings

The first verifier execution passed. No verifier correction or retry was needed. All eight frozen files verified again after replay.

* All 163,840 plans had exactly k distinct, valid sites. All 2,560 SHA-256 digests matched, one per policy per block of 64 fields. The archive hashes sorted site IDs, so they establish final visit sets. The access and batch-order checks also rely on static source inspection and the separate, feasible construction above.
* All 196,608 maxima matched bit for bit, including 32,768 global maxima. Direct winner membership agreed with zero gap throughout. Both distances occurred for Exceed. No fresh-site fallback occurred in either panel, so only source inspection covers that branch.
* I subtracted the achieved true maximum under Three from the comparator's achieved maximum. This cancels the shared global maximum. I used compensated sums, the sample variance of the paired differences and a separate normal quantile implementation. The variance of the equally weighted mean is one quarter of the sum of the two within-panel variances of the mean. All 85 reported numeric fields agreed within 5.56 × 10⁻¹⁷, and both gate decisions agreed.

| Three minus comparator, true gap | Mean | Paired 99% normal interval | Status |
|---|---:|---:|---|
| Two | −0.028706 | [−0.031659, −0.025753] | Primary passed |
| Hidden | −0.023004 | [−0.025157, −0.020850] | Gated secondary passed |
| Exceed | −0.019793 | [−0.023075, −0.016512] | Descriptive |

The Hidden contrast isolates use of the second batch's observations at the frozen counts. The Two comparison also changes those counts. The intervals describe Monte Carlo uncertainty for these two independent-group Gaussian panels. The experiment leaves finite-budget optimality, performance on real data, and the value of different research workflows unresolved.
