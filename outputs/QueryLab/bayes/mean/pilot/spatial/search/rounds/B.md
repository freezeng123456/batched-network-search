# Three batches help for every fixed positive \(a\)

Write \(b=b_k\), \(u=b+z/b\), \(p=\overline\Phi(u)\), so \(kp\to e^{-z}\) for fixed \(z\) by Mills' ratio. Use the path on \(V=\{0,1,2,3,4\}\) with nearest-neighbor sets \(N(i)\).

## Limiting calculation

In an auxiliary block experiment let the noisy marks \(Y_i\) be independent \(N(0,2)\), and put
\[
 L_i=\exp(aY_i/2-a^2/4),\qquad
 W_i(S)=\prod_{h\in S\cap N(i)}L_h .
\]
Credit a visit to \(i\) with \(W_i(S)\) where \(S\) consists of earlier batches in this block. Each \(L_i\) has mean one. We justify these credits for extremes below.

Define \(g_d(t)=E[(L_1\cdots L_d-t)_+]\) for \(d=0,1,2\), using the empty product for zero. Let \(t>1\) solve
\[
 t-1=\max_{\emptyset\ne S\subseteq V}
 \frac1{|S|}\sum_{i\notin S}g_{|N(i)\cap S|}(t).
\]
The right side is continuous nonincreasing, positive at one and vanishing at infinity. Thus the root exists uniquely, with \(t-1\ge 2g_1(t)>0\) by starting at the center. At price \(t\) per visit, a maximizing \(S\) followed by all \(i\notin S\) with \(W_i(S)>t\) gives zero expected net credit. Write \(g_d=g_d(t)\).

Here is a three-batch block rule with strictly positive expected net credit.

* If \(t-1=2g_1\), start at 2. Visit 1 and 3 if \(L_2>t\). Then visit each endpoint whose adjacent site \(i\) was visited and has \(L_i>t\). The first two batches break even and the third adds \(2P(L_2>t)g_1>0\).
* Otherwise take any maximizing \(S\). Some \(j\notin S\) must have two neighbors in \(S\), since without one the sum is at most \(2|S|g_1\). Take the leftmost such \(j\), and put \(i=j-1,\ h=j+1\). Start with \(S\setminus\{i\}\). In batch two add \(i\) unless \(L_h<g_1/2\). Finally apply the threshold rule to sites outside the original \(S\), using only marks actually collected.

To check the second case, always adding \(i\) gives the old zero net expectation, as the credit for \(i\) has expectation one. Moreover \(i,h\) are distance two, so conditional on \(L_h\) that expected credit is still one. The extra conditional expected last-batch net credit from having \(i\)'s mark at \(j\) is at most \(E[L_h L_i\mid L_h]=L_h\). The possible other neighbor of \(i\) outside \(S\) has no other neighbor in \(S\) by leftmost choice, so it loses just \(g_1\) in conditional expectation on skipping \(i\). No other final decisions change. Thus skipping saves \(t-1\) in expected net cost while sacrificing at most \(3g_1/2\) in expected final gains on an event of positive probability.

Denote the resulting expected total credit and expected count by \(d,c\). We have \(d/c>t\) and \(c>1\). Use observed noisy values for the marks in these formulas. All constants can be determined by finite enumeration and Gaussian integration. To avoid testing exact equality, list the center rule and the second rule for every set with a doubly adjacent omitted site, taking the leftmost such site. Approximate each credit-to-count ratio and \(t\) with increasing accuracy until a strict margin over \(t\) is certified for one rule. This terminates by the proof above. For example one can fix \(a=1\), bracket the root by monotonicity, and integrate over expanding boxes with Gaussian exponential tail bounds, refining bounds at the finitely many threshold hyperplanes of Gaussian measure zero.

## Independent blocks with their actual internal covariance

First suppress cross-block correlations only. Within each block write \(Y_i=X_i+\xi_i\) for the noisy observations, with \(\xi_i\) independent standard normals independent of the field. For a fixed earlier subset \(S\), \(i\notin S\), the actual posterior tail satisfies
\[
 E\left|P(X_i>u\mid Y_S)/p-W_i(S)\right|\to0.
\]
Indeed the ratio is the density of \(Y_S\) conditional on \(X_i>u\) divided by its ordinary density. Given \(X_i=x\), the mean coordinates are \((a/b)^{|i-h|}x\), and the conditional covariance tends to \(2I\). Under the exceedance \(x/b\to1\) in probability, so the mixture densities converge pointwise by boundedness of Gaussian densities with these covariances, hence in \(L^1\) by normalization. The limit is the \(N(0,2I)\) density multiplied by \(W_i(S)\). Ordinary mark densities also converge to that centered density in \(L^1\), including after weighting by \(W_i(S)\), by uniform Gaussian exponential moments. This proves the claim and also yields convergence of expectations of all fixed threshold payoffs above. All subset choices are finite.

## A consequence for arbitrary batch counts

In fact the exact normalized optimum for any fixed \(R\ge1\) will be \(\gamma+\log t_r\), where \(\gamma\) is the mean of the law with CDF \(e^{-e^{-z}}\) and \(r=\min(R,5)\), with five batches even matching unrestricted sequential search to this order. Define \(t_r\) as the price making the best expected net credit for a single auxiliary block with compulsory nonempty first visit and at most \(r\) batches zero. This value function of price is continuous with downward slopes between \(-5\) and \(-1\) in the secant sense by the count bounds. It is finite by Gaussian exponential moments and nonnegative at price one. Thus the root exists uniquely. Direct optimization of the last batch gives \(t_2=t\), and the exhibited rule gives \(t_3\ge d/c\).

At price \(t_r\), let \(D_q(S,Y_S)\) be optimal remaining expected net credit allowing stopping with \(q\) local batches left. Set \(D_0=0\). For \(q>0\) maximize over stopping for zero and nonempty \(B\subseteq V\setminus S\) with payoff
\[
 \sum_{i\in B}(W_i(S)-t_r)+ E_0[D_{q-1}(S\cup B,Y_{S\cup B})\mid Y_S],
\]
where \(E_0\) uses independent auxiliary marks. This finite recursion attains the optimum with measurable tie breaking, also when stopping initially is forbidden. All potentials are bounded by finite sums of exponentials of linear functions by induction, and \(D_r(\emptyset)=0\).

## Uniform upper bound

Fix the policy randomness. Expose a batch one participating block at a time in index order, tracking a counter \(q\) initialized to \(r\) per block, decremented only on a nonempty local visit. Within the batch all actions are already fixed. Pad the at most \(k\) exposure steps with zero increments. At every history the block posteriors factor and use only local observations, since a chosen action is determined by the history. Five local batches always suffice to represent a sequential history since sites cannot repeat.

For block \(j\) let \(H_j(S)\) sum the posterior exceedance probabilities at sites of its current observed set \(S\). Uniformly for fixed subsets, \(E H_j(S)^2=o(1/k)\). Indeed a squared posterior tail in expectation is a joint exceedance of two conditionally independent replicas with unconditional Gaussian correlation equal to the variance of the posterior mean, tending to \(1/2\) by Gaussian regression. Bounding with the tail of their sum gives at most \(\exp(-u^2/(1+0.6))=o(1/k)\) eventually since \(b^2\sim 2\log k\).

Write \(H_j\) for final values. Then \(\sum_j H_j^2=o_P(1)\) by summing over all possible subsets of pre-generated marks. The conditional expected increment in \(H_j\) upon visiting \(B\) is the sum of pre-visit posterior tails for \(B\), by iterated expectation. The sum of centered increments has variance \(o(1)\) by martingale orthogonality, since each block passes through each subset at most once and squared changes are bounded by twice the sum of squared old and new values. By the density estimate, also summed over all possible subsets, we get
\[
 \sum_j H_j=p\sum_{\rm steps}\sum_{i\in B}W_i(S)+o_P(1).
\]

Likewise the sum of centered increments in the local potentials \(D_q\) is \(O_P(\sqrt k)\) by their uniformly bounded second moments for fixed subsets. Their true conditional expected increments differ from the auxiliary ones by a cumulative \(o_P(k)\). Indeed for each fixed \(S,B,q\) the expected absolute conditional expectation difference for the new potential tends to zero. Multiply by the true marginal density on \(S\) and integrate, bounding by the integral of the absolute difference between the true joint mark density and the true marginal times the independent auxiliary density on \(B\), weighted by the potential. Both densities converge to the same limit with uniform Gaussian tails. Summing these bounds over all possibilities covers adaptive selection. By the recursion the auxiliary expected change of potential in a step is bounded above by \(t_r |B|-\sum_{i\in B} W_i(S)\). Summing, with zero initial and nonnegative terminal potentials and exactly \(k\) visits, gives
\[
 \sum_{\rm steps}\sum_{i\in B} W_i(S)\le k t_r+o_P(k),\qquad
 \sum_j H_j\le t_r e^{-z}+o_P(1).
\]

Writing \(M\) for the score, the conditional probability of no exceedance is at least \(\prod_j(1-H_j)_+\) by the union bound within each block. The two estimates and expansion of the logarithm therefore give
\[
 \liminf P(b(M-b)\le z)\ge \exp(-t_r e^{-z})
\]
for every sequence of admissible policies, since all error bounds are uniform in the seed.

## Attainment

Conversely run either the exhibited rule or the optimal compulsory-start block rule (reusing \(c,d\) for its expected count and credit, so \(d/c=t_r\) in the latter case) independently in \(m=\lfloor(1-\epsilon)k/c\rfloor\) blocks for any small fixed \(\epsilon>0\). Synchronize the local batches across blocks. Truncate the current batch in fixed order if necessary to respect capacity and fill all spare slots from unvisited sites in the final batch. In case \(r=1\), preserve the prescribed visits before filling. The ideal untruncated count exceeds \(k\) with probability tending to zero by bounded independent counts with means converging to \(c\). For one ideal block, the probability of a visited exceedance is \(p(d+o(1))\). Indeed each decision to include a site at a given stage with a particular previous set is measurable in that set's marks. Sum the density estimate over these events. Double counting costs \(o(p)\) by the Gaussian sum bound since distinct correlations tend to zero. Independence gives the ideal maximum the limiting CDF \(\exp(-(1-\epsilon)(d/c)e^{-z})\) after normalization. On the event of no truncation every ideal visit is retained, so the same function bounds the limsup of the implemented CDF.

## Expectations and transfer

The positive normalized tail is bounded by \(5k\overline\Phi(b+z/b)\le5e^{-z}\) for \(z\ge0\). For \(r\ge2\) the implemented maximum dominates \(m\) independent true field values from first visits, one per block (the deterministic initial count fits since its per-block size is at most \(c\)). For \(r=1\) the same holds by priority of prescribed visits. For \(0\le z\le b^2\) its normalized lower tail is bounded by \(\exp(-(m/k)e^{z/2})\) using the Gaussian hazard at least the argument on the positive half-line. Beyond \(b^2\) the integrated bound is \(b\int_0^\infty\Phi(-x)^m dx=o(1)\) since \(\Phi(-x)\le1/2\). Thus integrating the CDF inequalities (Fatou on the unfavorable tail for the upper bound) gives, for the independent-block optima (using within \(1/k\) optimal policies in the upper bound),
\[
 \limsup b(U_2-b)\le \gamma+\log t,\qquad
 \liminf b(U_3-b)\ge \gamma+\log(d/c)
\]
on sending \(\epsilon\downarrow0\) for the exhibited construction, with the upper bound specialized to two batches. More generally the same integration with the optimal block rule and corresponding upper bound proves \(b(U_R-b)\to\gamma+\log t_r\), including the sequential optimum with \(r=5\). One may fix any \(\epsilon>0\) with \((1-\epsilon)d/c>t\) for a separating implementation.

Finally the block-diagonal covariance has smallest eigenvalue approaching one by row sums. The removed matrix has Frobenius norm \(O(k e^{-k^2+4\log(b/a)})\). Whitening by the block covariance and expanding the Gaussian log determinant gives relative entropy of order at most the squared norm, hence total variation of order at most that norm by Pinsker. Couple the fields maximally with identical noise and seeds. Each policy's scores agree on coupling success and their second moments are \(O(\log k)\) by the absolute catalog maximum union bound. Cauchy–Schwarz gives uniformly negligible scaled expectation error. The stated separation therefore holds on the line with limit \(\log(t_3/t_2)\ge\log(d/(ct))>0\) using the exhibited rule for \(d,c\).
