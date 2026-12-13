# When do additional batches stop changing the rate?

**A candidate exact power law on a fixed compact space.** Let a centered Matérn Gaussian function on the flat unit torus have covariance operator \((I+\Delta)^{-\nu-d/2}\) with \(d\ge2\) and \(2<\nu<3\). Every visit returns a value plus independent standard Gaussian noise. Take T visits in at most R batches, choosing each entire batch from previous readings. The loss compares the highest true value visited with the true maximum. This is the continuous benchmark in [Kim, Sanz-Alonso and Yang, (2.4)](https://arxiv.org/pdf/2210.10962#page=5).

[Converse](compact_lower.md) · [Matching algorithm](UPPER.md) · [Independent count bound](compact_count.md) · [Alternate construction with logarithmic factors](compact_upper.md)

## The rate

Start at \(a_0=0\). Each completed measurement batch increases the exponent of location precision to
\[
 a_j=\min\left\{\frac{\nu-1}{2\nu},\ \frac{(\nu-1)(1+d a_{j-1})}{2\nu+d}\right\}.
\]
The optimal expected gap has order \(T^{-2/d-2a_{R-1}}\). The constants are uniform over the batch count for fixed dimension and smoothness. The last batch converts the known location precision to best-visit quality by placing many candidate sites. Its readings come too late to move those sites.

For dimension two and smoothness 2.5, the progression is as follows.

| Batches | Location exponent before final choices | Mean gap order |
|---|---:|---:|
| One | 0 | \(T^{-1}\) |
| Two | \(3/14\) | \(T^{-10/7}\) |
| Three or more | \(3/10\) | \(T^{-8/5}\) |

These are powers. Equality of powers alone does not imply matching leading constants. For N independent uniform sites and repeated visits allowed, the [catalog calculation](UPPER.md) adds order \(N^{-2/d}\) for the continuous benchmark. On a sufficiently dense catalog the gap to the best catalog value has the same T-rate. A fixed domain with fixed range is distinct from the [growing-domain problem](../pilot/spatial/search/README.md).

## How the policy works

Fit quadratics from noisy observations at a coarse grid. Predict the gradient at the finer cell centers. A maximum needs a vanishing gradient, so refine only cells whose predicted gradient can plausibly be small. Cap the cost of each stage. Run coarser versions in the same batches using a decreasing share of the budget. The best true visit automatically benefits from whichever versions succeed.

The [count argument](compact_count.md) explains why the extra resolutions can remove the logarithmic losses. At a fixed scale the number of accepted sites, after normalization, has bounded moments strictly below two. The second moment itself grows logarithmically. The proof avoids treating all adaptively retained sites as an unconditional Gaussian sample by first defining potential fits in every cell, including those never visited.

These results assume known torus coordinates. For other geometries the following extensions require separate arguments. No result here gives the same rate for a final recommendation selected from the noisy readings.

## What changes on curves, networks and unknown surfaces?

* In one dimension the [circle rule](curve/CIRCLE.md) allocates final visits to intervals where the fitted derivative can vanish. [An all-moments count](curve/curve_count.md) and [an independent audit](curve/circle_attack.md) support the log-free bound even though the desired exponent exceeds two. The [sharp-constant audit](curve/curve_sharp.md) supplies the other changes needed for the leading factors. Its missing shared-grid backup is established at the end of the circle rule.
* On a [finite metric graph](curve/GRAPH.md) with full Kirchhoff Matérn covariance, one, two and three batches at smoothness 2.5 give exponents 2, 5/2 and 13/5. [The leaf lemma](curve/leaf_persistence.md) and [graph extension](curve/graph_jets.md) control the chance that a candidate near a fixed endpoint beats more distant sites. [Independent review](curve/graph_attack.md) also checks a regular first design.
* On an [unknown embedded closed manifold](manifold_rounds.md) with iid uniform sites and dimension at least two, projected fits and site nets attain the same powers as the flat model. With at least two batches, visiting the best catalog site with probability tending to one requires and suffices that the catalog size divided by the crossover size tends to zero. This says nothing about recognizing the winning site after the visit. The [audit](manifold_attack.md) also proposes a one-batch law for nearly complete coverage.

On a connected network the [two-batch calculation](curve/DESIGN.md) allocates the first measurements by the inverse curvature at interior winners. The [independent review](curve/graph_density_check.md) gives an exact junction coefficient. The [leaf bound](curve/LEAF_DESIGN.md) extends the [interval argument](curve/leaf_weight.md). An independent [check](curve/leaf_design_check.md), [logarithmic power](curve/PERSISTENCE.md), [stronger comparison](curve/time_change.md) and [curvature analysis](curve/persistence_attack.md) relate the optimal density to Gaussian persistence. The [bounds on the persistence exponent](curve/persistence_theory.md) are distinct from the [finite test](curve/network/README.md).

With just one batch and a nearly exhausted catalog, study 13 (archived path `omission/README.md`) found two blind solutions for dimension two. The moment calculation (archived path `omission_moments.md`) and independent audit (archived path `omission_check.md`) identify a critical loss power and the cost of using one rule across different powers.

## What the leading factor changes

* With two batches use a [regular first grid](twobatch_constant.md) for the fraction \(d\alpha/(1+d\alpha)\), \(\alpha=(\nu-1)/(2\nu+d)\), of visits. In the table above this is 30%. The rest place likely winners using the posterior. Averaged local uniformity matters even when the global empirical distribution is uniform. The [first-list criterion](two_constant_review.md) and [covariance formula](two_criterion.md) quantify the loss of sparse regions. The [review](tilt_audit.md) identified a condition on the radius used when counting probes. It is included in the corrected calculation.
* Before the rate saturates, [the proposed coefficient](MULTISTAGE.md) gives explicit optimal fractions. For dimension four and smoothness 2.5 the three-batch proportions are 4, 6 and 9 parts out of 19. The [independent audit](multi_review.md) checks adaptive budgets and gives a direct averaging proof.
* The [threshold for the unrestricted leading constant](SATURATION.md) is strict. For three batches the first location exponent must **exceed** \(1/(2\nu)\). Equality still gives the unrestricted power but a strictly worse leading factor. One further batch suffices. The [review](saturation_review.md) caught the need to select the pilot stopping stage before setting its budget.
* At equality a [variational formula](BOUNDARY.md) uses the [local Gaussian experiment](local_energy.md) and [spatial averaging lemma](tile_check.md). The [decision proof audit](boundary_falsify.md) and [technical audit](energy_tiling_audit.md) found a lattice rounding issue that is corrected in the statement. The characterization does not give an explicit optimum design.

The [catalog audit](compact_audit.md) extends the best-catalog lower bound to every fixed positive multiple of the crossover size for two or more batches. The [source review](compact_sources.md) compares related optimization results. A separate check of published Thompson-sampling bounds (archived path `thompson/REPAIR.md`) gives a counterexample and bounds that retain the initial cost. Independent numerical and analytic checks (archived path `thompson/nava_verify.md`) · Determinant sampling audit (archived path `thompson/dpp_recheck.md`).
