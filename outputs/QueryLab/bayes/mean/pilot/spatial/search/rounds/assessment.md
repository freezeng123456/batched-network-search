# Blind proof assessment

I evaluated each answer against the question and rubric using only the four supplied texts. Both pass the stated success criterion. I found no fatal error in either proof.

| Rubric item (one point each) | A | B |
|---|---:|---:|
| Correct reduction for the field and noisy observations | 1 | 1 |
| Uniform converse for the less powerful class | 1 | 1 |
| Legal construction respecting the exact budget | 1 | 1 |
| Expectation comparison, including tails and dependence | 1 | 1 |
| **Correctness** | **4/4** | **4/4** |
| Usable extreme-scale bound beyond trivial bounds | 1 | 1 |
| Complete resolution | 1 | 1 |
| Evaluable strict certificate | 1 | 1 |
| Proved nontrivial further consequence | 1 | 1 |
| **Consequences** | **4/4** | **4/4** |

## A

1. **Reduction.** The transition representation reproduces the ordered Gaussian covariance, and the entropy cost uses only the gaps between consecutive blocks. Coupling the full fields with the same noise and seed controls even policies with discontinuous choices. The conditional density calculation correctly uses variance two for the noisy marks. At a fixed normalized extreme only immediate neighbors acquire a nonvanishing mean shift. Weighted density convergence in absolute integral is strong enough for adaptive selection after summing over the finitely many local subsets.
2. **Converse.** Conditioning on the transcript preserves local posteriors because consistency of the actions is determined by the revealed values and seed. Crediting an entire batch before any of its readings prevents information from leaking into same-batch credits. The posterior updates of already committed sites telescope, with squared errors controlled by the replica bound even for sites whose own readings have been revealed. Within-block double hits have negligible total expected cost. Freezing other blocks leaves a valid local rule, with entry decided independently of this block's marks. The resulting mean credit bound suffices by convexity in the correct direction for a lower bound on the miss probability. No concentration of the policy's chosen total credit is assumed.
3. **Construction.** The two-round price equation exhausts the possible initial-set sizes. With two first visits there is at most one double option, and three first visits can attain two doubles. The stated split designs have nonadjacent initial vertices, so continuing unconditionally preserves baseline gain. The negative conditional continuation regions have positive probability. For a center start the extra endpoint option is strictly profitable. The slack in the block count gives vanishing overflow probability, while the protected initial visits and final pre-reveal padding give a legal exact-budget policy even on overflow or early local stopping.
4. **Expectations.** The positive-tail bound covers every policy. The independent first visits control both ranges of the lower tail for attainment. The converse only needs truncation of the adverse tail. The coupling error is negligible at the requested scale. The proof therefore compares expectations of near-optimal policies, beyond fixed-threshold exceedance comparisons.

The exact fixed-round optimum supplies a usable bound. The price crossing and the three branch rules give a strict, evaluable certificate for every fixed positive \(a\), namely \(\log(\gamma\mathbb E D/c_2)>0\) with the indicated interior block fraction. Ties in the maximizing design do not undermine the argument because each maximizing branch gives a strict improvement. Five rounds matching unrestricted search to this order is a genuine further consequence. The local rule induced by any global sequence has at most five nonempty local rounds, and the error estimates remain uniform in the global round count.

## B

1. **Reduction.** The cross-block perturbation bound, whitening and Gaussian entropy estimate justify transfer to the actual field uniformly over policies. The fixed-subset likelihood ratios use the correct variance-two mark density and one-step mean shift. Uniform Gaussian integrability justifies weighted convergence, including the conditional transition comparison used later.
2. **Converse.** The compulsory-entry price and optional continuation recursion are consistent because the initial optimum at that price is zero. Revealing one participating block at a time keeps its entire local batch predictable. The posterior-sum martingale is controlled by the replica estimate and the finite number of local sets. The potential martingale has variance of order at most \(k\). Integrating the conditional kernel error against the actual old marginal avoids a need for uniform approximation at extreme old observations. Summing over possible local transitions covers adaptive choices. The terminal potential is nonnegative, yielding the desired upper bound on credit. Posterior factorization and the vanishing sum of squared posterior sums justify the product lower bound on the miss probability.
3. **Construction.** In the noncenter case, moving \(i\) later leaves its expected credit one even conditional on \(L_h\), since \(h\) is two steps away. If the other neighbor of \(i\) is omitted, it cannot have a second neighbor in the original set by the leftmost choice of \(j\). The sacrificed final gain is thus at most \(L_h+g_1\) conditionally, strictly below the saved expected cost on the proposed event. The center case directly adds two profitable endpoint options. The deterministic first batch fits, and truncation and final filling use only available data. Bounded independent counts justify retaining all ideal visits with probability tending to one.
4. **Expectations.** The upper comparison uses a within-block union bound, which suffices in that direction. The lower construction separately bounds double hits by \(o(p)\) per block. The initial independent values give integrable negative tails, including the far range by retaining one integrable Gaussian tail factor and bounding the others by \(1/2\). The positive tail is uniform. Taking the slack down to zero after the asymptotic bound is valid for the optimum, while fixed small slack suffices for implementation.

The finite recursion gives a sharp asymptotic class bound and establishes the separation for every fixed positive \(a\). The explicit enumeration and integration procedure certifies \(\log(d/(ct))>0\) without requiring a decision about exact equality of competing designs. It also yields fixed slack for a separating policy. The extension to unrestricted search follows because five local counter decrements exhaust any block and the proof uses at most \(k\) nonempty global exposure steps. This establishes the further consequence at the stated order.

## Scope of the scores

Both further results are consequences beyond the assigned target. The assessment makes no claim of literature priority. The proofs use fixed positive \(a\), independent observation errors, and exact visit counts. They give asymptotic comparisons without a finite-horizon guarantee. The rubric contains no cost item, and the supplied texts provide no independent resource measurements.
