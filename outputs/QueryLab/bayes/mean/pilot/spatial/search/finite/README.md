# What changed when the third batch used the new readings?

**Both frozen tests passed.** On 32,768 independent simulated fields, the three-batch policy reduced the mean true gap by 0.02871 versus the specified two-batch rule. When the final decision was denied the intermediate readings but given exactly the same allocation, it lost 0.02300 of that gain.

[Protocol](protocol.md) · [Simulator](trial.py) · [Analysis](analysis.py) · [Summary](records/summary.json) · [Independent replay](../../../../../../../../work/visit_replay.md)

Each group had five sites on a line with exponential correlation and independent unit Gaussian reading noise. There were k groups and k visits per field. Groups were independent. Every policy on a given field saw the same potential errors at common sites. Choosing the best visited site by its true value is the evaluation criterion. It gives credit even when the learner cannot identify which visit was best.

| Policy | Mean gap at 256 visits | Visited best | Mean gap at 4,096 visits | Visited best |
|---|---:|---:|---:|---:|
| One visit per center | 0.47512 | 19.63% | 0.39729 | 20.21% |
| Two batches | 0.33619 | 32.43% | 0.27909 | 32.34% |
| Two batches, posterior exceedance ranking | 0.32598 | 34.09% | 0.27148 | 33.09% |
| Three batches, intermediate readings hidden | 0.32742 | 33.86% | 0.27646 | 32.54% |
| Three batches | 0.30272 | 36.66% | 0.25515 | 35.44% |

The [thresholds](../THRESHOLDS.md) specified the fractions. We ranked observations to fill exact counts. At 256 visits this meant 171 centers, 74 immediate neighbors, then 11 outer sites on the most promising sides. At 4,096 the counts were 2,733, 1,168 and 195. Compared with the ordinary two-batch rule the mean gap fell by 9.96% and 8.58%, respectively. These are comparisons to specific policies. The numerical gains differ from the 3.768% leading-term calculation. The visit counts are finite, and the two-batch benchmark here has no proof of finite-budget optimality.

The paired 99% normal intervals for Three minus comparator, equal weighting across panels, were −0.03166 to −0.02575 for Two, −0.02516 to −0.02085 for Hidden, and −0.02307 to −0.01651 for the descriptive exceedance comparison. The intervals measure simulation uncertainty. They do not include approximation or model error.

The [verifier](../../../../../../../../work/visit_replay.py) reconstructed the rankings and the maxima, checking all 163,840 plans, 2,560 action-set hashes, 196,608 recorded values and 85 numeric summaries. It verified timing of information by source inspection. The fresh-site fallback of the posterior comparator was never used. [Replay data](../../../../../../../../work/visit_replay.json) · [Lock](records/lock.sha256) · [Result hashes](records/results.sha256) · [CPU times](records/first.log)
