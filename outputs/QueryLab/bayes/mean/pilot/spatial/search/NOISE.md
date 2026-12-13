# Why the number of batches depends on the noise tail

Use the Gaussian Matérn field, distinct sites, k visits and \(L^p\) norm of the true best-visit gap in [the feedback theorem](FEEDBACK.md). Replace the observation errors by independent copies of any fixed real random variable \(\epsilon\), independent of the field and policy. No symmetry, centering or moment is required. Let \(V\) be the optimal fully sequential gap norm and \(V_R\) the optimum using at most R batches. A batch includes all visits chosen before the next observation. Write \(b=\Phi^{-1}(1-1/k)\), \(\ell_0(x)=x\), \(\ell_{r+1}(x)=\log\ell_r(x)\). Use only sufficiently large k for fixed R.

## Result

For every fixed \(R\ge2\), uniformly over all finite clouds and their sizes, for each fixed error law,
\[
 0\le b(V_R-V)\le
 \log\left(1+\frac{\ell_{R-1}(b)}{J_b}\right)+O(1), \qquad
 J_b=-\log\Pr(\epsilon>b^{1/3}/2). \tag{1}
\]
Take \(J_b=\infty\) for a zero tail. Thus a positive moment of the positive part gives two batches with error \(O(1/b)\). A finite positive moment of \(\log(1+\epsilon_+)\) gives three. More generally \(J_b\gtrsim \ell_{R-1}(b)\) suffices, including where an iterated logarithm of order \(R-2\) of a suitably shifted positive part has a positive moment. These are sufficient conditions. A single tail probability cannot characterize each law's distinguishability.

The unqualified leading bound \(\ell_R(b)+O(1)\) on \(b(V_R-V)\) needs coefficient one. There is a **single continuous noise density and a single sequence of line clouds** for which, simultaneously for every fixed \(R\ge2\) as the sequence index j tends to infinity,
\[
 J_{b_j}=j+O(1),\qquad b_j V=O(1),\qquad
 b_j V_R=\ell_R(b_j)-\log j+O_R(1). \tag{2}
\]
In particular each extra batch reduces the loss on those same instances by a leading amount \(\ell_R(b_j)/b_j\). These rates are for the norm, including the mean at \(p=1\) and root mean square at \(p=2\). This example has no finite positive moment of the positive tail. It need not resemble usual measurement error. The smaller strict separations under Gaussian noise have a [different proof](BLOCKS.md).

## Upper bound by repeated screening

Recall the net Z of size L, critical spacing q and radius \(r=(\log b)/4\) from the feedback theorem. Set \(N=\min(L,k+C_k)\) using its maximum coverage. That theorem's lower bound on V uses only exogenous noise. A [sequential walk](coverage_audit.md) attains it without a noise moment. The upper bound below only needs the lower bound on V. For \(L<\sqrt k\) use farthest-first. If \(L\le k\) and \(L\ge\sqrt k\), visit the whole net. Hence take \(L>k\). Each ball of radius r contains at most \(D=C b^{D_0}\) net points for some fixed \(D_0\).

Let \(\theta=b^{1/3}\) and fix a sufficiently large constant A depending only on the fixed parameters. Set
\[
 t_i=\max\left(1,\left\lceil A\,\ell_{R-i}(b)/J_b\right\rceil\right),\qquad 1\le i<R.
\]
The estimates below hold eventually because \(J_b\to\infty\). A known lower bound on \(J_b\) may replace it, including 1 for an unknown fixed law. Greedily choose \(h=\lfloor k/(C_R t_1)\rfloor\) centers as in the feedback theorem, with \(C_R\) a sufficiently large constant. Assign covered net sites to the first such center and remove a reserved set of \(\lfloor k/4\rfloor\) net sites from the groups. The centers themselves need not be visited. Groups are disjoint, have diameter at most \(2r\), and size at most D. Let B be the groups together with the reserved sites, and \(M_B=|B|\). Greedy coverage gives
\[
 c_R N/t_1\le M_B\le N,\qquad M_B\ge \lfloor k/4\rfloor .
\]
Use fixed within-group order. In each round \(i<R\) draw the next \(t_i\) distinct sites per surviving group, or finish it if fewer remain. Keep the group only when at least half the new readings exceed \(\theta\). In round R finish every surviving group. Always include reserved sites, truncate if needed and pad arbitrarily to exactly k. The first round fits. The following analysis is for the intended uncapped allocation before truncation.

* **Cost.** Groups with a latent value greater than \(\theta/2\) have expected total size at most \(hD^2\Psi(\theta/2)\), negligible compared to k times any inverse polynomial in b. For all other groups, acceptance in test i requires at least half of that stage's errors above \(\theta/2\), an event of probability at most \(2^{t_i}\exp(-t_i J_b/2)\le\exp(-t_i J_b/3)\). For each group bound the next stage's cost by \(t_{i+1}\) times this noise-only indicator, with \(t_R=D\), and use zero if the stage is never possible due to group size. The deterministic slots in the group order make this domination independent across groups. Taking \(A>6(D_0+2)\) gives \(t_{i+1}e^{-t_i J_b/3}=O(1)\) for every i, using \(\ell_{m-1}(b)=\exp(\ell_m(b))\). Thus the expected dominating cost including round one is at most \(h(t_1+C'_R)\). With \(C_R\) large it is below \(k/3\), and its variance is \(O_R(k\,\mathrm{poly}(b))\). Markov for exceptional groups and Chebyshev for the independent bounds make overflow probability smaller than every inverse power of b.
* **Finding high sites.** Mark each group when all its possible tests would pass using the criterion that at least half the corresponding errors exceed \(-\theta\). The probability of this mark tends uniformly to one, since \(\Pr(\epsilon\le-\theta)\to0\) and there are finitely many stages. Marks are independent across groups and independent of the Gaussian field. Reserved sites are always marked. Conditional on a member with value above \(w=b_{M_B}-A_1\log b/b_{M_B}\), every other member's latent conditional mean is at least \(w\rho(2r)\gg\theta\), variance at most one. A union bound on a high member with any group value \(\le2\theta\) costs at most \(M_B D\Psi(w)e^{-c b^{2/3}}\), smaller than any inverse polynomial. Except on this event and overflow, every marked group with a peak above w is fully visited.
* **Deficit.** For \(u\in[b_{M_B}/2,b_{M_B}]\) the count of marked net sites in B above u has mean at least \(M_B\Psi(u)/2\) and variance \(O(M_B\Psi(u))\). Indeed, conditioning on marks leaves nonnegative pair covariances, whose sum is bounded by the separated net estimate. The variance of the conditional mean is at most \(M_B D\Psi(u)^2\). This proves the same integrated lower-tail bound at scale \(1/b\) as for the unthinned count. Taking \(A_1>8p\), failure to see a marked peak above w has probability \(O(b^{-A_1/2})\). A deterministic reserved visit and Hölder handle failure. Thus the achieved maximum falls short of \(b_{M_B}\) by at most \(O(1/b)\) in positive-part norm.

The global maximum estimate from the feedback theorem now gives \(V_R-V\le b_N-b_{M_B}+O(1/b)\). Since \(b_{M_B}\ge b-O(1/b)\), the normal hazard gives (1). This procedure uses estimates of the noise tail only for the sharper form, and the weaker universal bound with \(J_b\) replaced by 1 uses none.

## One noise law witnessing the hierarchy

It suffices to take the exponential covariance on the line. Choose integers \(k_j\) growing so rapidly that \(b_j=\Phi^{-1}(1-1/k_j)\) satisfies \(\ell_j(b_j)\ge j^2\) and \(b_j^{1/3}\ge e^{j^2}(1+b_{j-1})\). Such integers exist by divergence of the quantile. In this section b denotes \(b_j\) and k denotes \(k_j\). Use the fixed error law
\[
 \epsilon=E+\sum_{i\ge1} b_i G_i,\qquad
 E\text{ standard Laplace},\quad
 \Pr(G_i\ge m)=e^{-im}\quad(m=0,1,2,\ldots),
\]
with all variables independent, \(G_i\) nonnegative integer. The sum has only finitely many nonzero terms almost surely by summability. Its continuous positive density f satisfies
\[
 |\log f(x)-\log f(y)|\le|x-y|,\qquad
 f(y)\ge e^{-j} f(y-b).
\]
The first property holds under convolution with Laplace, the second by conditioning on \(G_j\ge1\). At \(\theta/2=b^{1/3}/2\), the upper-tail probability is comparable to \(e^{-j}\). For a lower bound use \(G_j\ge1,\ E\ge0\). For an upper bound the probability of any nonzero \(G_i,\ i\ge j\) is \(O(e^{-j})\), and Markov bounds the earlier shifts by \(O(b_{j-1}/b^{1/3})\) since \(\sum E G_i<\infty\). The Laplace tail is negligible.

Place k groups with \(B=\lfloor b^{1/4}\rfloor\) sites each at spacing \(q=-\log(1-b^{-2})\), and separate the groups by at least \(k^2\). All \(n=kB\) sites are critical net sites, and one radius-r ball covers each group, so \(N=n\). Hence \(bV=O(1)\) by the [sequential analysis](coverage_audit.md). For the converse use independent groups at first. This costs negligible total variation uniformly over decision rules. The within-group correlation matrix is the autoregressive matrix with parameter \(1-b^{-2}\). Its inverse has norm \(O(b^2)\) by the innovation representation, bounding the precision quadratic form by \(C b^2\) times the squared vector norm. Whiten and apply the Gaussian entropy bound as in [the block proof](BLOCKS.md) to the cross-group perturbation of Frobenius norm at most \(kB e^{-k^2}\). Adding the iid noises and seed preserves this estimate. The union tail of the latent field transfers the required moments. All group size and round-count calculations below retain the exact dependence inside each group.

### A bound for any adaptive allocation

Let \(N_{g,i}\) be the cumulative count of visited sites in group g through round i, \(N_{g,0}=0\). We may complete empty rounds after stopping. Fix \(R\ge2\). Define integer thresholds
\[
 u_0=0,\qquad
 u_i=\left\lfloor c\,\ell_{R-i}(B)/(j+3)\right\rfloor
 \quad(1\le i<R),\qquad u_R=B,
\]
with \(0<c<1/3\). For all sufficiently large j these diverge and strictly increase from \(u_1\) onward. Put \(s=u_1\). Then
\[
 \sum_{i=1}^R e^{(j+3)u_{i-1}}/u_i=O_R(1/s). \tag{3}
\]
Indeed for \(i\ge2\) the numerator is at most \(\ell_{R-i}(B)^c\). The first term is \(1/s\), and the rest are smaller since \(\ell_{R-1}(B)\le\log(\ell_{R-i}(B))\). We have \(\log s=\ell_R(b)-\log j+O_R(1)\).

For an individual site x of group g let \(A_{x,i}\) be the event of its selection in round i while \(N_{g,h}<u_h\) for all \(h<i\). Let \(B_{g,i}\) be the event of a first threshold crossing in round i. Both events are decided before receiving round i's observations. For any path to that decision using at most \(u_{i-1}\) previous group readings, compare two possible latent group vectors. If all coordinates of the first are within 2 of b, and all coordinates of the second within 1 of zero, the likelihood ratio for those readings is at most \(\exp((j+3)u_{i-1})\). This follows pointwise by both density inequalities. Values, errors and policy randomness outside g may be held fixed, since they are independent of g. Even under adaptive entry, for identical observed histories the chosen indices coincide and the product of densities is over the same indices. The count bound is required only on the event being compared. The unconditioned group lies within 1 of zero with probability bounded below by an absolute constant, by considering its first site within \(1/2\) and bounding all increments by the Gaussian tail. Thus the probability of either event under any such high vector is at most a fixed constant times the displayed multiplier times its ordinary probability.

For exact inclusion of x, use thresholds in rounds \(i<R\) and charge a final selection directly in round R. If x is visited, then a group threshold was crossed in a previous round, or x itself was visited without a previous crossing. For any i,
\[
 \sum_g \Pr(B_{g,i})\le k/u_i,\qquad
 \sum_x\Pr(A_{x,i})\le k .
\]
Uniformly for \(w\in[b,b+1]\), condition on \(X(x)\in[w,b+1]\). Every other latent group coordinate is within 2 of b except with probability at most \(C B\exp(-c' b^2/B)\), since the maximum conditional mean shift from \(X(x)\) is \(O(B/b)\) and the conditional variance is \(O(B/b^2)\). Union over x and pay \(n\Psi(b+1)\) for the upper cutoff. Summing the likelihood comparisons therefore yields
\[
 \Pr(H_\pi>w)\le C_R \Psi(w)\sum_{i=1}^R e^{(j+3)u_{i-1}}\{Bk/u_i+k\}
       +n\Psi(b+1)+O(B^2 e^{-c'b^2/B})
 \le C'_R (kB/s)\Psi(w)+o(b^{-A})
\]
for every fixed A. This uses (3) and \(u_i\le B\). Charging all B sites to an unqualified final visit would lose this bound.

Take \(v=b_{kB/s}\), using the quantile definition for a real subscript. We have \(b\le v\le b+1\) eventually and \(b_{kB}-v=(\log s+o(1))/b\). Integrate the last bound from v to \(b+1\), using the Gaussian hazard, then the all-sites union bound farther up. This gives \(E H_\pi\le v+O(1/b)\). The separated maximum satisfies \(E M=b_{kB}+O(1/b)\). Finally \(\|M-H_\pi\|_p\ge E M-E H_\pi\) for \(p\ge1\). This proves the lower bound in (2), and (1) supplies the matching upper bound.

The repeated logarithms here describe a sequence of mathematical counterexamples. Quantiles based on a tower grow far outside computationally testable ranges. No claim about typical observation errors or practical batch counts follows from this construction.
