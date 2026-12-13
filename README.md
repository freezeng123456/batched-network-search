# Batched search on lines, manifolds and networks

Internal AI-assisted research draft. The proofs and simulation results have not received external peer review.

The primary loss is the difference between the field maximum and the largest **true value visited**. The learner sees noisy values. Choosing a single point to recommend from those values gives a separate loss. The studies below use different search spaces and budgets.

| Setting | Finding and evidence |
|---|---|
| Independent groups of five line sites | In [32,768 simulated fields](outputs/QueryLab/bayes/mean/pilot/spatial/search/finite/README.md), three batches reduced mean gap by .02871 versus the specified two-batch rule. Hiding the intermediate readings cost .02300. The [3.768% calculation](outputs/QueryLab/bayes/mean/pilot/spatial/search/THRESHOLDS.md) concerns an asymptotic coefficient on a designed family. |
| Fixed compact domain | For the [two-dimensional torus](outputs/QueryLab/bayes/mean/rounds/README.md) with Matérn smoothness 2.5 and unit Gaussian noise, the proposed optimal mean gap orders with one, two and at least three batches are $T^{-1}$, $T^{-10/7}$ and $T^{-8/5}$. See the [lower bound](outputs/QueryLab/bayes/mean/rounds/compact_lower.md), [upper bound](outputs/QueryLab/bayes/mean/rounds/UPPER.md) and [unknown manifold analysis](outputs/QueryLab/bayes/mean/rounds/manifold_rounds.md). |
| Metric network | The [learned design](outputs/QueryLab/bayes/mean/rounds/curve/DESIGN.md) failed to establish a finite advantage. On the [held-out graph](outputs/QueryLab/bayes/mean/rounds/curve/network/README.md), learned density divided by equal spacing gave a loss ratio of 1.133 with a 95% interval of 0.897–1.491. On the star it was 1.316 with interval 1.051–1.668. The secondary change from 20 to 50 equally spaced pilot visits at budget 100 helped best-visit loss on the held-out graph, with little change in recommendation loss. |

## Reproduce

Use a working copy with CPython 3.12, NumPy 2.3.5 and SciPy. The line experiment includes its seed, [archived statistics](outputs/QueryLab/bayes/mean/pilot/spatial/search/finite/records/summary.json) and [replay report](work/visit_replay.md). To regenerate arrays and print paired statistics, run from the repository root.

```sh
base=outputs/QueryLab/bayes/mean
python3 -B "$base/pilot/spatial/search/finite/trial.py"
python3 -B "$base/pilot/spatial/search/finite/analysis.py"
python3 -B "$base/rounds/curve/network/test_net_quintic.py"
```

The threshold certificate uses python-flint. The [graph study](outputs/QueryLab/bayes/mean/rounds/curve/network/README.md) includes build commands for the C helper, the frozen protocol and the full run sequence. Matplotlib is optional for figures. See [paired contrasts](outputs/QueryLab/bayes/mean/rounds/curve/network/records/contrasts.json) and the [tail audit](outputs/QueryLab/bayes/mean/rounds/curve/network/network_tail.md). Large simulation arrays, generated graphics and compiled libraries are omitted. Regenerate arrays before using the replay scripts. Archived hashes include generated files and may require the original numerical stack.
