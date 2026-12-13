# Independent check of FEEDBACK.md

**Verdict.** I found no counterexample to the stated additive-error theorem or (6). I used only FEEDBACK.md. Neither conclusion gives a nonzero leading advantage when the displayed logarithm is bounded.

* **Feedback accounting.** For fixed z, exterior values, seed and noises determine whether the policy first proposes any of its m probes within R. Simulation stops before observing that probe. If none is proposed, these inputs determine the final list. This proves measurability of the enlarged event, not of an actual visit. The same proof works with at most m revealed readings, even queried retrospectively in arbitrary order, if a reading is tied to a visited site and no other field information is available. Stop upon any visit to the cell or any proposed reveal within R. Count at most k visited cells plus the union of the m reveal neighborhoods. Counting m *rounds* with unbounded readings per round would not justify this bound.
* **Projection.** The cutoff kernel agrees with the covariance on the exterior. Its Sobolev norm, including that of one derivative in x, costs only a polynomial times exp(−R), since every point where the cutoff is nonzero stays at distance at least R−2 from x. For the increment integrate along the segment in the q-ball. This proves the projection bound with no condition number. A band is independent of the exterior at the **larger** radius, so multiplying its tail by the probability of the corresponding enlarged event is valid. The dyadic sum starts at exp(−6 log b), against a square-root logarithm bounded by O(b + √log(1+R)). No union over n is needed.
* **Global cap.** For t = b_L/b > 1, subdivision contributes at most C t^(2d/a) to the upper-tail prefactor. Integrating the tail capped by 1 costs O((1+log t)/(bt)), uniformly O(1/b). The separated lower estimate only improves with t. For L < √k the farthest-first increment bound is O(k^(−a/(4d))). Neither step requires n polynomial in k.
* **Worst case.** In the lower construction the m balls cover every extra net site. Padding within q of an existing center preserves maximality. Thus N_m = L and L/k is within a fixed factor of min(n/k, 1+m D_b/k), including m=0. The upper expansion only needs N_m/k ≤ 1+C D_b. The normal hazard expansion has error O((1+log b)^2/b³) in that range. The ν=1 correction follows from q of order 1/(b√log b).

## Extension to arbitrary independent additive noise

Replace the Gaussian errors by iid real errors of any fixed law, independent of the field and policy. The same formula, including (6), holds with m sequential readings. No moments, symmetry, repeated visits or knowledge of the law are needed. The lower bound already applies. The following changes only the attaining policy. All asymptotics are for each fixed law.

When m < √k, C_m ≤ √k poly(b) = o(k), so the one-batch net suffices. Otherwise use h = ⌊m/16⌋ greedy centers only to define their disjoint assigned groups. Reserve ⌊k/4⌋ net sites (or all if fewer), removing them from the groups. Their union B with the groups still has J comparable to N. Each group has size at most D = poly(b) and diameter ≤ 2r. Set θ = b^(1/3).

Visit group members in fixed order. Within a group start at zero, adding +1 for a reading above θ and −1 otherwise. Leave at the first negative score or exhaustion. Stop this whole phase after ⌊m/2⌋ visits. Visit the reserved sites and pad as needed, ignoring spare readings.

1. **Cost.** Preassign independent errors to sites. In groups with every latent value ≤ θ/2, cost is dominated by a walk adding +1 only for errors above θ/2, run until first negative score. The up probability is eventually ≤ 1/10. Independent such hitting times have uniformly exponential tails (survival to j requires at least j/2 up steps), and means ≤ 5/4 by optional stopping. Their sum exceeds m/4 with probability exp(−Ω(m)). The expected total size of other groups is at most h D² Ψ(θ/2). Markov makes truncation less likely than any inverse power of b.
2. **Retention.** Let w = b_N − A log b/b_N, with A > 8p. Conditional on any group member exceeding w, every other latent value has conditional mean at least w ρ(2r) ≫ θ given the exceeding value, and variance ≤ 1. Except with superpolynomially small probability, every such group has all latent values above 2θ. Union bound costs at most J D Ψ(w), polynomial in b. For each group define a selector by survival through its length of the noise-only walk adding +1 for an error ≥ −θ and −1 otherwise. The up probability is eventually ≥ 9/10, hence survival probability ≥ 8/9 by the biased random walk ruin formula. The selectors are independent across groups and independent of X. On the good event every selected group with a member above w is exhausted. Reserved sites always count.
3. **Thinning.** For u between b_J/2 and b_J, count selected members above u. The mean is ≥ (8/9) J Ψ(u). The variance is at most the original exceedance variance plus J D Ψ(u)², by conditioning on selectors and using nonnegative Gaussian indicator covariances. This is O(J Ψ(u)). Thus the separated-site deficit bound persists down to w, and the chance of no selected exceedance at w is O(b^(−A/2)). On failure use the deterministic reserved site and Hölder as in FEEDBACK.md. This proves (5).

**Two batches under a one-sided moment.** If E[(ε₊)^δ] < ∞ for some known δ > 0, use h = ⌊m/(4t)⌋ groups and probe the first t members of each in parallel, or the entire group if smaller. Finish a group only if all t readings exceed θ. For groups with all latent values ≤ θ/2 the acceptance probability is O(b^(−δt/3)). Choose a fixed t with D b^(−δt/3) = O(b^(−4p−2)). Markov controls overflow, and the same thinning argument uses the selector that all t errors are ≥ −θ, of probability tending to one. This gives the same two-batch conclusion without any assumption on the negative tail. The next section shows why the positive-tail restriction cannot simply be dropped.

## A sharp two-batch obstruction for unrestricted noise

Write W_p = W_p(m) for the best regret with two batches and at most m first-batch observations. Additional feedback is ignored. For each fixed iid additive error law on the real line, uniformly over all finite catalogs in the stated Matérn model, all n ≥ k and 0 ≤ m ≤ k,
\[
 0\le W_p-V_p(m)\le (\log\log b+O(1))/b .
\]
The leading coefficient 1 is necessary along a sequence, even for m=k, under a single fixed law. This statement is asymptotic for each law, with no uniform onset across error laws.

**Universal upper bound.** In the two-batch variant above take t = ⌈C log b⌉, test a majority of the t readings against θ and retain groups passing the test. Small groups are exhausted. The two error tails beyond ±θ/2 are eventually below 1/16, so each wrong majority under the high or low latent conditions above has probability ≤ 2^(−t). Choose C so this beats D b^(4p+2) and the polynomial union bound J D Ψ(w), now taking w = b_J − A log b/b_J. The same overflow and deficit bounds follow. Greedy coverage now gives J ≥ cN/t. The reserve guarantees either J = L or b_J ≥ b − O(1/b), so b_N − b_J ≤ (log t + O(1))/b by the normal hazard. Cases m < √k or L < √k use the original baselines.

**One fixed law.** For integers j ≥ 3 let k_j = ⌈1/Ψ(exp j)⌉ and β_j = b_{k_j} ∼ exp j. Use independent copies of
\[
 \epsilon = U + \sum_{i\ge3} \beta_i G_i,\quad
 U\sim\mathrm{Laplace}(0,1),\quad
 \Pr(G_i\ge h)=(i+1)^{-2h},\ h=0,1,\ldots
\]
with all terms independent and G_i nonnegative integers. The sum is finite almost surely by summability, and no positive moment exists. Its density f satisfies
\[
 f(y-v)\le e^{|v|} f(y),\qquad f(y)\ge(j+1)^{-2} f(y-\beta_j).
\]
The first follows from Laplace convolution and the second by retaining terms with G_j ≥ 1 and using memorylessness.

**Cloud.** Put k = k_j, b = β_j, s = ⌊b^(1/4)⌋, n = ks. Use k clusters, each s collinear sites spaced 2q, placed very far apart. Every site is in the net, and the diameter 2sq is o(1). Thus N_k = n and the sequential distinct-site argument above gives V_p(k) = O(1/b). For two batches with m = k,
\[
 b W_p(k) = \log j-\log\log j + O(1).
\]

**Lower bound for two batches.** First use independent copies of the true within-cluster Gaussian vector. Condition on the seed to fix the first-batch design, allowing repeated observations. Set T = ⌊j/(40 log j)⌋ and u = b_n − log(T)/b. We have u = b + O(log b/b), n Ψ(u) = O(T) by the hazard bound and E[(X_x−u)₊] = O(T/(bn)). The total expected excess at all first-batch sites and all sites in clusters with more than T first readings is at most
\[
 (k+n/T)O(T/(bn))=O(1/b).
\]

For a site x in a remaining cluster, let S_x mean that the second list includes that **specific site**. Then ∑ Pr(S_x) ≤ k. Except for negligible total expected excess, whenever X_x > u all latent values in its cluster lie within 1 of b. Indeed n E[(X_x−u)₊ 1{X_x>b+1/2}] ≤ n φ(b+1/2) = o(1/b). For u < X_x ≤ b+1/2 the variogram 1−ρ at every in-cluster distance is O(s²/b²) by the L² triangle inequality along q-steps. Conditional means differ from X_x by O(s²/b) and variances are O(s²/b²). The conditional bad probability is at most 2s exp(−c b²/s²), negligible even after multiplying by the summed expected excess O(T/b).

Given a good cluster vector, its t ≤ T first readings have joint density at y bounded by
\[
 [e(j+1)^2]^t \prod_i f(y_i).
\]
The unconditional density is ≥ exp(−t) ∏ f(y_i) by the first density inequality and Jensen applied to exp(−∑ |X_i|). Other clusters' readings are independent, so conditional on this vector
\[
 \Pr(S_x\mid X_{\rm cluster})\le B\Pr(S_x),\quad B=[e^2(j+1)^2]^T.
\]
The remaining expected excess is therefore ≤ k B O(T/(bn)) + o(1/b) = O(1/b), since BT/s → 0. The visited maximum has E[(H−u)₊] = O(1/b) uniformly over policies.

For each j, increasing inter-cluster separation makes the actual finite Gaussian vector converge in total variation to this independent block law. Its limiting covariance is positive definite by the strictly positive Matérn spectrum, so this follows directly from convergence of Gaussian densities. Choose separation giving TV ≤ k^(−4). Coupling the fields and using identical noises and seed transfers the excess estimate uniformly, since both maxima in absolute value are bounded by max_x |X_x| with L² norm O(√log n). The actual cloud has E M ≥ b_n−O(1/b) by separation, hence b W_p ≥ log T−O(1).

**Matching upper bound on this sequence.** Here Pr(ε > θ/2) = O(1/j). The chance of a nonzero summand with i ≥ j/4 is O(1/j), and the earlier summands have total expectation O(exp(j/4)), so Markov suffices. The negative tail is bounded by the Laplace tail. Thus the majority construction with t = ⌈C j/log j⌉ has error ≤ 2^t (C'/j)^(t/2), smaller than any required fixed power of 1/b by choosing C large enough. It loses at most (log t + O(1))/b. This proves the displayed equality, hence sharpness of the universal leading coefficient along the sequence. The construction makes no claim of a uniform lower bound at every horizon.
