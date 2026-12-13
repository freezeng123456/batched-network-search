# How much does feedback buy on a Matérn cloud?

## Model and result

Consider a finite set D of \(n\ge k\) distinct points in \(\mathbb R^d\). The field X is a centered, unit variance stationary Gaussian process with Matérn correlation \(\rho(h)\) proportional to \(h^\nu K_\nu(h)\) in range units, with fixed \(d\ge1,\nu>0\). Each visit can give \(X(x)+\epsilon\) with independent \(N(0,\sigma^2)\) noise independent of the field. Fixed \(\sigma\ge0\) is allowed. Independent randomization is free. There is no external information about this draw. Locations are known. The objective uses the true field even though the observations can be noisy, as in [Kim, Sanz-Alonso and Yang, (2.3)](https://arxiv.org/pdf/2210.10962#page=4).

A policy can make m fully sequential visits and then choose all remaining \(k-m\) sites jointly. It may ignore any feedback. Thus \(m=0\) gives one batch and \(m=k\) permits full sequential search. Let \(H_\pi\) be the best true visited value, \(M=\max_D X\), and
\[
 V_p(m)=\inf_\pi \|M-H_\pi\|_{L^p},\qquad 1\le p<\infty .
\]
The norm integrates over field, noise and policy randomization. For \(p=2\) it is root mean squared regret. The result concerns a marginal prior on the cloud, with no claim about a learned graph approximation to this prior.

Let \(\Psi\) denote the standard normal upper tail, \(b_j=\Psi^{-1}(1/j)\) for large j and \(b=b_k\). Assume k sufficiently large throughout. Define
\[
 b^2(1-\rho(q))=1,\quad r=\tfrac14\log b.
\]
Take any maximal q-separated subset Z of D, of size L. For m balls of radius r, with centers from D, let \(C_m\) be the largest number of points of Z covered by their union, \(C_0=0\). Define
\[
 N_m=\min\{L,\ k+C_m\}.
\]

**Candidate theorem.** Uniformly over n, layouts and \(0\le m\le k\), for fixed \(d,\nu,p,\sigma\),
\[
 \boxed{\displaystyle V_p(m)= b_L-b_{N_m}+O(1/b) \quad (L\ge\sqrt k).}
\]
For \(L<\sqrt k\), \(V_p(m)=o(1/b)\) uniformly. A polynomial-time two-batch policy attains the upper bound on every layout. It only needs a constant-factor approximation for maximum coverage. Counting the union matters. Many feasible visits in a very small region may contribute only one point of Z.

**Policy.** If \(L<\sqrt k\), use ordinary farthest-first spatial traversal. Otherwise take \(h=\min(m,\lfloor k/4\rfloor)\). Greedily select h centers of balls of radius r, each maximizing newly covered members of Z. Assign each covered member to the first such center. Observe the h centers. Reserve visits to any \(\lfloor k/4\rfloor\) members of Z, or all if fewer. For every reading exceeding \(b^{1/3}\), visit all points assigned to that center. Remove duplicates and already visited sites. On overflow truncate the assigned visits in any fixed order, preserving the reserved ones. Pad to k arbitrarily. All visits following the first h are determined at once. If the protocol requires receiving m readings before the last batch, ignore the extra readings. For \(h=0\) simply use up to k members of Z, with arbitrary padding.

Numbers of distance comparisons and set operations are polynomial, for example \(O(kn^2)\) by direct scans. The cost model here gives the length scale and kernel parameters, and permits arithmetic and evaluation of the scalar functions defining q and the thresholds. Constant-factor spatial and asymptotically comparable threshold approximations, with a sufficiently small coefficient for r, give the same orders. Asymptotic thresholds can be impractically large.

## 1. Two geometric probability estimates

Write \(f=1-\rho\), \(a=\min(\nu,1)\). The Matérn integral
\[
 \rho(h)=\Gamma(\nu)^{-1}\int_0^\infty s^{\nu-1}e^{-s-h^2/(4s)}\,ds
\]
shows that near zero \(f(h)\asymp h^{2a}(1+|\log h|)^{\mathbf1_{\nu=1}}\) by splitting at \(h^2,1\). In particular \(f(s)/f(t)\le C(s/t)^a\) for \(0<s\le t\) sufficiently small. Thus \(q^{-1}\) is polynomially bounded in b. At infinity \(\rho(h)\asymp h^{\nu-1/2} e^{-h}\). Constants below can depend on the fixed parameters.

Here are the precise extreme-value estimates used below. See also the [independent packing proof](packing_skeptic.md) for details of the estimates at comparable scales.

1. **A small ball.** If \(b_j^2 f(s)\le C\), the maximum U over any finite subset of a ball of radius s satisfies
   \[
   \Pr(U>b_j+z/b_j)\le C'\Psi(b_j)e^{-z},\qquad z\ge0 .
   \]
   Regress each value on the standard normal center value W, using coefficient \(\rho(h)\in[0,1]\). Then \(U\le W_++D\) where D is the supremum of absolute residuals and independent of W. For any projected increments anchored at the center, the canonical metric is bounded by that of X. Nets at radii \(2^{-i}s\) with at most \(C2^{id}\) points and links to the preceding scale have link deviations bounded in standard deviation by \(C\sqrt{f(s)}2^{-ia/2}\). A Gaussian union bound with standardized thresholds \(A(\sqrt{i+1}+u)\), summed over i, bounds the probability of exceeding \(C\sqrt{f(s)}(1+u)\) anywhere by \(C e^{-c u^2}\). Thus \(E\exp(2 b_jD)\) is bounded. For every y, \(\Pr(W_+>y)\le2\Psi(y)\). The tangent inequality for the log-concave normal tail gives \(\Psi(b_j+v/b_j)\le\Psi(b_j)\exp(-\lambda_j v)\) for every real v with \(1\le\lambda_j=\phi(b_j)/(b_j\Psi(b_j))\le2\). Condition on D and integrate.

2. **Separated sites.** For j points at distances at least s with \(b_j^2 f(s)\ge c>0\), their maximum U satisfies \(\|(b_j-U)_+\|_p\le C_p/b_j\). In the range \(b_j/2\le u\le b_j\), the exceedance count Y has variance at most \(Cj\Psi(u)\). Indeed a pair at distance t has joint exceedance at most \(\Psi(u)\exp[-u^2 f(t)/4]\) by bounding its average. For \(s\le t\le t_0\) small this is bounded by \(\Psi(u)\exp[-c'(t/s)^a]\). Sum in shells of width s using Euclidean packing. For \(t>t_0\), integrating the bivariate normal density at \((u,u)\) from correlation zero to \(\rho(t)\) bounds indicator covariance by \(C\rho(t)e^{-u^2/(1+\rho(t_0))}\). This identity follows by differentiating the normal density in the correlation and integrating its mixed spatial derivative. The row sum of the \(\rho(t)\)'s there is \(O(1+s^{-d})\), polynomial in \(b_j\). The exponential beats this polynomial relative to \(\Psi(u)\). Chebyshev gives \(\Pr(Y=0)\le C/(j\Psi(u))\). At \(u=b_j-z/b_j\ge b_j/2\) this is at most \(C e^{-z/2}\) by the normal hazard bound. Below \(b_j/2\) use the probability at this endpoint with Cauchy–Schwarz and the negative tail of one site. Integrating proves the assertion.

In particular if \(L\ge\sqrt k\), \(b_L\gtrsim b\), and the separated net gives \(\|(b_L-M)_+\|_p=O(1/b)\). For the other direction, cover D by its L balls of radius q. If \(b_L>b\), subdivide each into balls of radius \(q'=c q(b/b_L)^{2/a}\), so \(b_L^2 f(q')\) is bounded. This costs \(O((b_L/b)^{2d/a})\) balls per original ball. Otherwise use the original cover. The small-ball bound and a union bound yield
\[
 \|(M-b_L)_+\|_p
 \le C_p \frac{1+\log_+(b_L/b)}{b_L}=O(1/b).
\]
This step permits n to grow arbitrarily quickly.

If \(L<\sqrt k\), the k farthest-first sites have minimum separation \(\delta\) at least their final covering radius. Packing them in L balls gives \(\delta\le C q (L/k)^{1/d}\le C q k^{-1/(2d)}\). The increment bound above, used on k balls of radius \(\delta\), gives \(\|M-H\|_p\le C_p b\sqrt{f(\delta)}=o(1/b)\).

## 2. Why distant observations cannot predict a large local peak

Partition D deterministically by nearest point of Z, breaking ties by a fixed rule. For \(z\in Z\), write \(A_z\) for its cell within distance q. Let \(P_{z,R}\) be orthogonal projection in the Gaussian linear space onto the span of \(\{X(y): y\in D,\ |y-z|>R\}\). The projection is defined with the complete exterior, irrespective of what a policy sees. For \(x\in A_z,\ R\ge4\),
\[
 \|P_{z,R} X(x)\|_2\le C (1+R)^A e^{-R}.
 \tag{1}
\]
This bound is uniform even for nearly coincident exterior sites.

Here is a direct spectral proof. Fourier transforming the integral above gives the positive density \(w(\xi)=c(1+|\xi|^2)^{-(\nu+d/2)}\) up to convention. Multiply \(y\mapsto\rho(|y-x|)\) by a smooth radial cutoff about z, zero for radii below \(R-1\) and one above R. Call the result g. All derivatives of g through any fixed integer \(s\ge\nu+d/2\) have \(L^2\) norms at most \(C_s(1+R)^{A_s} e^{-R}\). Indeed \(|x-z|\le q<1\) and the derivatives of the tail obey polynomial times exponential bounds. These follow by differentiating \(h^\nu\int_0^\infty e^{-h\cosh t}\cosh(\nu t)\,dt\) for \(h\ge1\). Derivatives of the cutoff are uniformly bounded. Hence by Plancherel the same bound applies to \((\int|\widehat g|^2/w)^{1/2}\). For every exterior combination \(Y=\sum a_i X(y_i)\), the covariance with \(X(x)\) equals \(\sum a_i g(y_i)\). Fourier inversion and Cauchy–Schwarz bound this by \(C(\int|\widehat g|^2/w)^{1/2}\|Y\|_2\). Taking the supremum over unit Y proves (1). Applying the same proof to a derivative in x of the cutoff kernel, which is smooth on the support even for rough fields, gives
\[
 \|P_{z,R}(X(x)-X(x'))\|_2\le C(1+R)^A e^{-R}|x-x'|,\quad x,x'\in A_z.
 \tag{2}
\]

## 3. Inventory of visited cells under feedback

Write \(F_z(R)\) for the event that either one of the first m visits is within R of z, or the final list visits \(A_z\). This event is measurable with respect to all exterior values beyond R, independent noises and the random seed. Indeed simulate the policy until the first proposed approach, at which point the event is already true. If none occurs the entire final list is determined from exterior observations. Hence every Gaussian innovation independent of the complete exterior is independent of \(F_z(R)\). The actual visit to the cell may depend on that innovation. We use the larger event only.

For every realization the number of these events is bounded by
\[
 \sum_{z\in Z}\mathbf 1_{F_z(R)}
 \le \min\{L,\ k + C_m(R)\}, \tag{3}
\]
where \(C_m(R)\) uses radius R. For \(R\ge r\), cover each R-ball by \(O((1+R/r)^d)\) subsets of diameter at most r. Replace each nonempty piece by an r-ball centered at a member of Z within it. Group those balls into lists of size m. Thus \(C_m(R)\le C_d(1+R/r)^d C_m\), also true for \(m=0\). Equation (3) is correspondingly bounded by \(C_d(1+R/r)^d N_m\). It is also bounded by \(k[1+C_d(1+R/q)^d]\) by packing.

Take \(R_0=6\log b,\ R_i=2^iR_0\), with k large. Within cell z split each value into
\[
 X(x)=(I-P_{z,R_0})X(x)
   +\sum_{i\ge0}(P_{z,R_i}-P_{z,R_{i+1}})X(x).
\]
The sum terminates for every finite cloud. The first process is independent of the exterior beyond \(R_0\), and band i is independent of the exterior beyond \(R_{i+1}\) by nesting and Gaussianity. Independence between cells is unnecessary.

Let \(N=N_m\). In the case \(L\ge\sqrt k\), \(\sqrt k\le N\le k[1+C(1+r/q)^d]\), so \(b_N\asymp b\). The maximum of the first process in a cell has upper tail bounded by twice that of the unprojected maximum. Conditional on the entire first process, the independent projection at a maximizing index is nonnegative with probability at least one half. Apply the small-ball estimate at \(b_N\), multiply by \(\Pr(F_z(R_0))\), and sum over z. Equation (3) gives an upper tail at \(b_N+u/b_N\) bounded by \(C e^{-u}\), \(u\ge0\), for the first process over all visited cells.

For band i, (1)–(2), contraction onto a nested difference and the same net argument give a per-cell absolute supremum tail at \(C(1+R_i)^A e^{-R_i}(1+u)\) bounded by \(C e^{-c u^2}\). Union bound with \(F_z(R_{i+1})\) and (3) gives \(L^p\) norm over visited cells bounded by
\[
 C_p(1+R_i)^A e^{-R_i}
 \left[1+\sqrt{\log(k[1+C(1+R_{i+1}/q)^d])}\right].
\]
Summing costs \(o(1/b)\). Consequently for every permitted policy, including noiseless sequential observation,
\[
 \|(H_\pi-b_N)_+\|_p\le C_p/b . \tag{4}
\]
We never conditioned a cell's peak on the policy choosing its maximizing site.

## 4. A matching two-batch lower bound on visited values

The greedy h-center cover contains at least \(c C_m\) points when \(m\ge1\). Indeed, if t chosen balls cover v, at least one ball of an optimal m-cover contributes at least \((C_m-v)/m\) new points. Iterating and using \(h\ge c' m\) gives the assertion. Together with the reserved sites this gives a deterministic subset B of Z of size \(J\) between \(cN\) and N. All members of B are q-separated and \(b_J\asymp b,\ b_N-b_J=O(1/b)\). The separated-site estimate yields \(\|(b_N-\max_B X)_+\|_p=O(1/b)\).

The maximum over B is essentially attainable despite the budget. Each center covers at most \(C(1+r/q)^d\) sites, polynomial in b. The expected number of assigned visits requested is at most
\[
 k C(1+r/q)^d \Pr\{N(0,1+\sigma^2)>b^{1/3}\}.
\]
Markov bounds overflow probability by \(O(b^{-A})\) for every fixed A. For any assigned site x with value at least \(w=b_N-A_0\log b/b_N\), its center's noisy reading conditional on \(X(x)\) has variance at most \(1+\sigma^2\) and mean at least
\[
 w\,\rho(r)\ \gtrsim\ b^{3/4}(\log b)^{\nu-1/2}.
\]
The probability of failing to screen it in is thus smaller than every inverse polynomial in b. Sum this bound times \(\Psi(w)\) over assigned sites. The factor \(N\Psi(w)\le b^{2A_0}\) is only polynomial. Finally \(\Pr(\max_B X<w)\le C b^{-A_0/2}\) by the separated count estimate, with any sufficiently large fixed \(A_0\). Thus except on an event of probability \(O(b^{-A_0/2})\), the achieved maximum is at least \(\max_B X\). On the exception \((b_N-H)_+\) is bounded by \(b_N+|X(x_0)|\) for one deterministic visited site. Choose \(A_0>8p\) and use Hölder. This gives
\[
 \|(b_N-H)_+\|_p\le C_p/b . \tag{5}
\]

Combining the global estimate with (4) for the lower bound and (5) for the upper bound proves the theorem. In particular, neither a comparison of conditional means alone nor concentration of an arbitrary adaptive maximum around its own expectation is needed.

## 5. A sharp price for delaying observations

Set \(D_b=(\log b/q)^d\). Uniformly in \(n\ge k,\ 0\le m\le k\),
\[
 \boxed{\displaystyle
 \sup_{|D|=n}\{V_p(0)-V_p(m)\} =
 \frac1b \log\min\{n/k,\ 1+(m/k)D_b\}+O(1/b).}
 \tag{6}
\]
Indeed \(C_m\le C m D_b\) by packing. If \(L\le k\) there is no leading advantage. Otherwise \(N_0=k,\ k\le N_m\le k(1+C D_b)\). Integrating the normal hazard, between t and \(t+1/t\) at argument \(t>0\), gives \(b_{N_m}-b=\log(N_m/k)/b+o(1/b)\) uniformly since \(\log(1+C D_b)=O(\log b)\). This proves the upper bound. For the reverse, take k mutually distant centers. Around each of the first m place up to \(c D_b\) further points q-separated from each other and their center within radius r. Use as many as n permits, filling additional slots arbitrarily close to a center. The displayed separated points are a maximal net with \(L\ge c'\min(n,k+m D_b)\) and \(N_m=L\). Apply the theorem twice. This argument needs no artificial independence across balls.

For full feedback with sufficiently many sites, (6) becomes
\[
 \frac d b\left[\frac{\log b}{\min(\nu,1)}+
 (1+\tfrac12\mathbf1_{\nu=1})\log\log b\right]+O(1/b).
\]
The \(\log\log b\) contribution partly reflects the distance over which a large latent value still affects a noisy observation. The logarithmic correction for \(\nu=1\) separately comes from the local correlation. The absolute gap goes to zero. It can nevertheless exceed the \(1/b\) scale by a diverging factor. For m of order \(k/D_b\) or smaller the leading logarithm in (6) is bounded, so the result there is an upper bound of order \(1/b\), without a matching positive constant. Small n has its own cap and \(n=k\) gives zero exactly.

The [independent argument](adaptive_skeptic.md) derives the full-feedback worst-case expression also against farthest-first and extends the worst-cloud construction to heavy-tailed independent additive noise. That extension uses designed probe locations, and does not establish the general per-cloud formula for such noise. The [literature check](adaptive_prior_papers.md) distinguishes extreme-value asymptotics on deterministic boxes from the cost of adaptive access. Neither (6) nor the per-cloud result removes the \(O(1/b)\) error.
