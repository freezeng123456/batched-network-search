# The value of a second and third batch

**Two batches attain the fully sequential optimum within \(O(1/\sqrt{\log k})\) on every finite Matérn cloud. A third batch can improve the result by exactly that order.** These are research results with internal proof checks. We assume a centered stationary Gaussian field of known covariance, fixed dimension and smoothness, and fixed independent Gaussian reading noise. The cloud size and diameter can grow without bound. We count k visits and score the highest true value visited. This is [Kim, Sanz-Alonso and Yang's best-visit objective](https://arxiv.org/pdf/2210.10962#page=4) under a different domain regime.

[Every-cloud proof](FEEDBACK.md) · [Independent check](coverage_audit.md) · [Strict round comparison](BLOCKS.md) · [Path proof](line_gap.md) · [Audit and exact hit probability](blocks_falsify.md) · [Matched study 12](rounds/README.md)

## What to do

1. Measure spatial separation in units of the prior range. Retain representatives whose field differences have standard deviation roughly \(1/\sqrt{\log k}\). This prevents a dense cluster of almost identical sites from dominating the count.
2. Choose initial visits that cover many of these representatives. On the scale of the theorem the useful radius grows like \(\log\log k\). After observing this batch, spend further visits in neighborhoods of exceptionally high readings. Keep some visits for broad coverage. The [full prescription](FEEDBACK.md) specifies radii, thresholds, counts and how to respect the budget.
3. For the [five-site group example](THRESHOLDS.md), the first reading at a group center screens both its neighbors. If either neighbor is also high, the third batch can check the next site along that side. In one explicit model this improves the **leading expected gap by 3.768%** over the optimal two-batch policy and raises the **limiting** chance of visiting the best site from 30.404% to 31.799%. These numbers are analytic limits on a designed family. They are not measured finite-budget gains.

## What is proved

| Question | Result |
|---|---|
| What does feedback buy on an arbitrary layout? | [Net coverage](FEEDBACK.md) gives the optimal mean and root mean squared gaps to additive \(O(1/\sqrt{\log k})\) with any number of early readings. A matching strategy needs only two batches. |
| How much can a single fixed list lose? | For a sufficiently large catalog the worst loss relative to sequential search is asymptotic to \(d\log\log k/(2\min(\nu,1)\sqrt{2\log k})\). The [finite-size cap](adaptive_skeptic.md) matters when the catalog is small. |
| Can every extra batch help? | On the line, use k groups of L sites whose adjacent correlations are proportional to \(1/\sqrt{\log k}\). For fixed R and \(L\ge2R\), [one more batch strictly improves the limiting coefficient](BLOCKS.md). For each R, a local optimization gives the optimal probability of visiting the best site, all fixed positive gap moments and the mean score. |
| What if the error distribution is unknown? | A [sequential screening rule](coverage_audit.md) works without moments. A finite positive moment on the upper tail suffices for two batches. A [single long-tailed law](NOISE.md) gives a larger penalty for each fixed round count along one very sparse sequence. [Audit](noise_review.md) · [Independent derivation](noise_hierarchy.md), where V denotes expected maximum and higher is better. |
| Is precise last-batch optimization computationally easy? | [Inverse-polynomial approximation is NP-hard](power2_hard.md) even for a fixed exponential covariance in the plane. The [audit](hardness_attack.md) distinguishes nearly half the sites from exactly half. [Greedy and every smaller exchange can fail](greedy_arbitrary.md), though that particular gap vanishes. |
| Can we use only spatial information after one pilot? | [Farthest-first traversal](packing_skeptic.md) is within the same inverse square-root logarithmic order of the best final list, uniformly in the number of candidates. This order is sharp for that traversal. |

## Scope and previous work

The domain can grow in correlation-length units. The theorem does not establish these rates for a fixed compact manifold with a fixed range, an empirical graph covariance, or estimated hyperparameters. Exact visitation means the best site was among the visits. It does not mean the learner could name that site from noisy observations.

[Comparison with GP optimization and extremes](adaptive_prior_papers.md) · [Prior work on round complexity and hitting the maximum](round_literature.md) · [Earlier statements of hardness](hard_prior.md). The candidate contributions concern the structured Gaussian model, uniform access to extremes, and the sharp cost of observation timing. There is no claim of priority for the objective, generic hardness, or the use of repeated filtering.

## A separate finite-budget test

In the [frozen simulation](finite/README.md) the third batch reduced the mean gap by 9.96% at 256 visits and 8.58% at 4,096 visits against the specified two-batch rule. Both prespecified tests passed. An independent replay verified all saved action sets and scores. These results use independent groups and fixed counts.
