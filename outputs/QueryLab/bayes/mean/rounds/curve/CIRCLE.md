# Log-free best visits in one dimension

Take a unit circle, full Gaussian covariance \((I+\Delta)^{-\nu-1/2}\), \(2<\nu<3\), \(R\) batches with independent unit Gaussian errors and T visits. Scores count the true best value visited. Set \(m=R-1,\ b=\nu-1,\ \alpha=\nu-2\), and
\[
 a_0=0,\qquad \beta_j=\min(1/(2\nu),(1+a_{j-1})/(2\nu+1)),\qquad a_j=b\beta_j .
\]
The optimal expected gap D from the continuous maximum has order
\[
 T^{-2-2a_m}.
\]
One rule attains this order in every \(L^p,\ 1\le p<2/(1+2a_m)\). Constants for the mean can be uniform in R by truncating at the first capped exponent. For one batch take a regular grid, which works in all finite moments. The [lower proof](../compact_lower.md) works in dimension one without changes. Its gradient small ball is now an interval and its quadratic event uses just one cosine.

The difficulty is that a final spacing chosen using a fixed resource cap, as in [higher dimensions](../UPPER.md), can spend too much on broad regions of small gradient. Its failure probability has exponent below two, while the desired loss exponent exceeds two. Instead, count *intervals* and spend the placement budget separately from the fitting budget.

## Construction

Suppose \(m\ge1\). Reserve a fixed fraction of T for a regular grid, guaranteeing \(D\le C T^{-2}\|f''\|_\infty\). In parallel run copies \(W=2^i,\ k=1+i,\ i\ge0\) with
\[
 A=k^2,\qquad n=\lfloor c T/(W k^6)\rfloor,\qquad K=\lfloor c T/k^8\rfloor .
\]
Use copies with n above a fixed minimum. For large T every such K is comparable to \(cT/k^8\). Small T are absorbed in constants.

* As in [the fitting construction](../UPPER.md), take nested dyadic cells \(s_j\asymp n^{-\beta_j}\), \(1\le j\le m\). Quadratic interpolation uses three fixed distinct relative positions per cell, each with \(\lceil s_j^{-2\nu}\rceil\) readings. Fit all first cells. For each subsequent fitting stage test child centers with the parent derivative predictor, threshold \(\tau_j=C A\max\{s_j,s_{j-1}^b\}\), cap \(\lceil W\tau_j/s_j\rceil\). Abandon on overflow. The cost per fitting stage is at most \(C' W A n\).
* At the last fitted scale \(s=s_m\), each fitted cell J gives a single closed interval
\[
 I_J=\{x\in J:|u_J(x)|\le C A s^b\}
\]
where \(u_J\) is the fitted affine derivative. Discard empty intervals. Abandon if there are more than \(B k^5\) nonempty intervals, for a large fixed B. In batch R place K evenly spaced visits per interval, using the midpoints of K equal parts. Repetitions are allowed for zero length.

The final cost per copy is at most \(B cT/k^3\). The total fitting cost is bounded by \(C' m cT\sum_k k^{-4}\). Choose c small enough. No extra feedback is needed.

## Success and loss

Preassign the Gaussian observations even for unvisited fits. In every deterministic fitting cell
\[
 \|u_J(x)-f'(x)\|_2\lesssim s^b,\qquad
 \|v_J-f''(x)\|_2\lesssim s^\alpha,\qquad v_J=u'_J.
\]
These follow by the Taylor remainder and stable interpolation, with error magnification \(s^{-1}\) and \(s^{-2}\). The [small-gradient count and ancestry proof](../UPPER.md), sections 1 and 3, is dimension independent. It gives probability \(O_q(W^{-q})\) of any fitting overflow, \(1<q<2\). For the ancestry test use the Gaussian supremum tail of \(\|f''\|_\infty\), and the conditional prediction tails in that proof with A in place of \(W^\epsilon\). This costs at most \(C A e^{-c'A^2}\). At the placement stage the [interval count](curve_count.md) has \(L^l\) norm at most \(C A l^3\) for all \(l\ge1\). Taking \(l=4k\) with B large enough gives ratio at most \(1/2\) between this norm and the cap. The overflow probability is at most \(2^{-4k}\).

Let X maximize f. With an additional failure probability at most \(C A e^{-c'A^2}\), its cell at scale s satisfies
\[
 \sup_J|u_J-f'|\le C A s^b,\qquad \sup_J|v_J-f''|\le C A s^\alpha.
 \tag{1}
\]
Indeed, on the Hessian supremum event the cell center z satisfies \(|f'(z)|\lesssim A s\). Condition on that scalar at a deterministic center. Regression bounds the conditional means of the two errors at z by their respective rms bounds times \(O(A s)\). The conditioned Hessian increments from z have the analogous mean bound \(C A s |x-z|^\alpha\) and their centered process has increment standard deviation at most \(C|x-y|^\alpha\). On a length s interval a dyadic grid at level h has \(O(2^h)\) links of length \(s2^{-h}\). Thresholds \(C A s^\alpha 2^{-\alpha h/2}\) give a summable tail \(C e^{-c'A^2}\) over all links. Integrating the resulting derivative bound gives (1). The probability of the center condition is at most \(C A s\), summing to \(O(A)\) over all cells. Increase fixed thresholds in the rule to cover these bounds. This reasoning does not condition the field on winning or retention.

Now X is in its interval. With \(L=|f''(X)|,\ v=A s^\alpha\), the interval length is at most \(C sv/(|v_J|+v)\), combining its cell length with the affine slope bound. The Hessian in the interval is at most \(C(|v_J|+v)\), also bounding L. Taylor's formula at X gives
\[
 D\le C \frac{A^2 s^{2b}}{K^2 L}.
 \tag{2}
\]
Moreover \(E L^{-z}<\infty\) for \(0<z<2\). Critical zeros are simple almost surely by bounded marginal density and continuity of \(f''\) (a zero with vanishing slope would force a mesh derivative within \(o(h)\) of zero on mesh h). For truncated inverse powers, count zeros by integrating against an approximate delta of \(f'\) with weight \(|f''|\), using the local change of variables, Fatou and Gaussian conditioning. The bound is a constant times the integral of \(|w|^{1-z}\) against a Gaussian density, finite by the nonsingular jet. Increase the truncation to infinity.

Use the first successful W for analysis, denoted \(W_*\), or the next dyadic value if all fail. Then \(P(W_*>W)\le C_qW^{-q}\) on the dyadic grid. Writing \(k_*=1+\log_2 W_*\), (2) and the reserved grid on total failure give
\[
 T^{2+2a_m}D \le C k_*^{20+12a_m} W_*^{2a_m} (L^{-1}+\|f''\|_\infty).
\]
On total failure \(T\lesssim W_* k_*^6\). Hölder requires \(p(1/2+2a_m/2)<1\), allowing slack for the logarithms and exponents just below two in both factors. This proves the assertion without any independence between copies or between curvature and failure.

## Two useful versions

**Shared first grid for two batches.** A prescribed regular first grid leaving a fixed positive fraction of T for placement, with \(n_1\asymp T\) can serve as the whole fitting design and the fallback grid. Use just \(s\asymp T^{-1/(2\nu+1)}\), fit by least squares on all grid points in each cell. In normalized coordinates the averaged Gram matrices converge uniformly to a fixed positive definite polynomial moment matrix. The Taylor and noise bounds hold since the cell contains \(\asymp T s\asymp s^{-2\nu}\) sites. Use those same fits for every k with the placement rule above, replacing c by an arbitrarily small fixed constant. There are no fitting overflows. The total placement cost fits in any fixed positive fraction of T. The argument gives bounded \(L^p\) normalized loss for every \(p<2\), sufficient for the truncation and insurance step of [the two-batch formula](../twobatch_constant.md).

**Independent catalog.** With N uniform sites and repeats the order against the continuous maximum becomes \(T^{-2-2a_m}+N^{-2}\). As in [section 5](../UPPER.md), replace T by \(\min(T,\lfloor N^{1/(1+a_m)}\rfloor)\) and snap all interpolation nodes to the training half with stable interpolation at their actual coordinates, except on a superpolynomially rare coverage failure. The fitted estimates remain jointly Gaussian conditional on the catalog used for training. Choose the witness from (2) or the reserved grid independently of the snapping half. The extra loss costs \(O(\|f''\|_\infty)\) times the squared displacement, by Taylor on the cell with the true local Hessian bound and then the global bound on the extra segment (equivalently use the gradient at the witness and Young's inequality). This has \(L^p\) cost \(O(N^{-2})\). The continuous converse and quadratic event give the separate lower bounds.

