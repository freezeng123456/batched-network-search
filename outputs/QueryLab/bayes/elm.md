Write \(X=\arg\max f,\ H=D^2f,\ \beta=\nu-2\), and set
\[
 h=T^{-1/(2\nu)},\qquad d=h^{\nu-1},\qquad s=dT^{-1/m}.
\]
The continuum quantile is \(\asymp s^2=T^{-(\nu-1)/\nu-2/m}\). The cloud threshold is \(N_*=s^{-m}=T^{1+m(\nu-1)/(2\nu)}\), with the same quantile order as the continuum above the threshold in the stated ratio sense. Call the regimes \(N/N_*\to0\) and \(N/N_*\to\infty\) sparse and dense respectively. The probability of visiting a maximizing cloud site tends to one for the construction below in the sparse regime and to zero uniformly over learners in the dense regime. Distances use the flat metric and local computations use periodic lifts. The proof locates the maximum to scale \(d\) in the continuum, then uses a linear number of visits to gain the extra factor \(T^{-1/m}\) in distance.

### Converse

Condition on the design cloud if applicable, all independent learner randomness and the noisy history before a query. For a realized history the posterior is exactly Gaussian regression at the realized past locations \(x_i\). Indeed the sequential likelihood for that history given the function is the product of the normal noise densities with these locations fixed, as each choice is determined by earlier data and the conditioned variables. Thus the new query \(x\) is fixed under this conditioning. For every unit \(u\), the conditional variance of \(\partial_u f(x)\) is
\[
 \inf_a\left\{\sum_j\lambda_j
 \left|\partial_u e_j(x)-\sum_i a_i e_j(x_i)\right|^2+\sum_i a_i^2\right\},
 \qquad e_j(z)=e^{2\pi i j\cdot z},
\]
by the Gaussian linear prediction formula with real coefficients. Mean-square derivatives exist by spectral summability and agree with path derivatives by convergence of difference quotients. Cauchy–Schwarz bounds this from below for any nonzero real trigonometric polynomial \(g\) by
\[
 \frac{|\partial_u g(x)|^2}{\sum_j|\widehat g_j|^2/\lambda_j+\sum_i g(x_i)^2},
\]
by pairing the residual with the Fourier coefficients and adding back the predicted component.

Average \(\sin(2\pi j\cdot(z-x))\) over integer \(j\) in the ball of radius \(1/(2h)\) around \(2u/h\) to form \(g(z)\). Uniformly there are \(\asymp h^{-m}\) such indices by unit cube comparison, no opposite pairs, and \(j\cdot u\gtrsim h^{-1}\). Hence \(|g|\le1\), its displayed spectral cost is \(O(h^{-2\nu})\), and the derivative is \(\gtrsim h^{-1}\). Since \(T=h^{-2\nu}\), the gradient covariance dominates \(cd^2 I\). The conditional density of the gradient is thus at most \(Cd^{-m}\) by the determinant formula, uniformly in the query and history.

Let \(L_f=\sup\|H\|\) in operator norm. On \(L_f\le L\) with \(L>0\), any site with gap at most \(a\) from \(f(X)\) has gradient norm at most \(\sqrt{2La}\), by taking a step of gradient divided by \(L\). The conditional probability that the gradient at the next query falls in this ball is at most \(C(2La)^{m/2}d^{-m}\), conditioning only on the pre-query information above. Taking expectations and summing over queries, with \(V\) the best visited value, gives
\[
 \Pr(f(X)-V\le a)\le\Pr(L_f>L)+C(2La)^{m/2}s^{-m}.
\]
For cloud maximum \(M\), \(f(X)-M=O_p(N^{-2/m})\) by Taylor and the nearest cloud distance to \(X\), which is \(O_p(N^{-1/m})\) by independence and the empty-ball probability. Thus in the dense regime \(f(X)-M=o_p(s^2)\). For fixed \(\epsilon>0\) in this regime,
\[
 \Pr(M=V)\le\Pr(M-V\le\epsilon s^2/2)
 \le\Pr(f(X)-V\le\epsilon s^2)+o(1).
\]
The last bound has limsup at most \(\Pr(L_f>L)+C(2L\epsilon)^{m/2}\), arbitrarily small by choosing \(L\) large then \(\epsilon\) small. This proves the dense visitation converse. For either quantile lower bound choose these constants once so that the limsup is below \(0.9\).

### Local regularity

For any deterministic \(b\to0^+\) and fixed \(A\),
\[
 \sup_{\operatorname{dist}(z,X)\le Ab}\|H(z)-H(X)\|=O_p(b^\beta).
\]
Indeed at deterministic \(y\) each Hessian entry has increment variance over distance \(r\le1\) bounded by
\(C\sum_{j\ne0}|j|^4\lambda_j\min(1,r^2|j|^2)\lesssim r^{2\beta}\)
since the sum over \(k\le |j|<k+1\) is bounded by \(Ck^{-1-2\beta}\min(1,r^2k^2)\) for \(k\ge1\). Split at \(k=1/r\) and use \(0<\beta<1\). Conditional on \(\nabla f(y)=v,\ |v|\le1\), centered increment variances only decrease, while mean increments are \(O(r^\beta)\) by Gaussian regression and Cauchy–Schwarz (gradient covariance is fixed positive definite from the coordinate frequencies). Consequently the conditional expected supremum of \(\|H(z)-H(y)\|\) within \((A+1)b\) is \(O_A(b^\beta)\). To see this, chain dyadic grids on a containing cube to \(y\), with \(O(2^{km})\) parent edges at level \(k\ge0\) of length \(O_A(b2^{-k})\). Gaussian tails and a union bound give expected largest absolute increment \(O_A((b2^{-k})^\beta\sqrt{k+1})\) per entry. Sum over levels and use continuity. Indeed the conditional process can be realized by subtracting the linear regression on \(\nabla f(y)\) and adding back its value at \(v\). The regression coefficients are continuous by the increment bound and the residual process is independent of the gradient by joint Gaussianity.

If the asserted supremum exceeds \(D b^\beta\) and \(L_f\le L\), every \(y\) within \(b\) of \(X\) has gradient norm at most \(Lb\) and the deterministic-center supremum above exceeds \(Db^\beta/2\). Here both \(X\) and the witnessing \(z\) lie in the enlarged ball around \(y\), so the latter implication follows by the triangle inequality. The expected volume of points satisfying these two conditions on the gradient and Hessian increments is \(O_{A,L}(b^m/D)\) by bounded gradient density and conditional Markov for \(Lb\le1\). Divide by the ball volume and then let \(L,D\) be sufficiently large. This proves the claim.

### Locating the maximum

Take \(b=h\) in the continuum and
\(b=\max(h,(C_0\log T/N)^{1/m})\) on the cloud. For any fixed sufficiently small \(\eta>0\), with probability tending to one every target has an allowed site within \(\eta b\). Indeed cover by \(O_\eta(b^{-m})\) balls of radius \(\eta b/2\) and bound the probability any is empty by \(O_\eta(b^{-m})\exp(-c_\eta Nb^m)\), choosing \(C_0\) large.

At any center \(y\), fit a quadratic by interpolation at allowed sites nearest to the targets \(y+bw\) with
\[
 w\in\{0\}\cup\{\pm e_i:1\le i\le m\}\cup\{e_i+e_j:1\le i<j\le m\},
\]
now using coordinate vectors. Express the polynomial in the actual scaled displacements from \(y\), each within \(\eta\) of its target vector. Centers may be off-cloud. Only the nearby allowed sites are queried for these fits. The scaled interpolation inverse is uniformly bounded by continuity for small \(\eta\), since the unperturbed values determine constant, linear, diagonal and mixed coefficients successively. Use sample averages at sites. For a uniform error \(E\) in these values relative to the quadratic Taylor polynomial, the gradient and Hessian estimation errors are \(O(E/b)\) and \(O(E/b^2)\). On any failed geometry check one may fall back to arbitrary visits.

Initialize at the best estimated site of a periodic grid with \(\lceil\log T\rceil\) divisions per coordinate mapped to nearest allowed sites, using \(\lceil\log^3 T\rceil\) repeats each. Uniform noise tends to zero by Gaussian tails, so the initializer converges in probability to \(X\) by continuity, compactness and uniqueness. Perform \(\lceil\log^3 T\rceil\) ascent steps of estimated gradient divided by \(\log T\), with fresh \(\lceil b^{-4}\log^2 T\rceil\) repeats per interpolation site per step. Pilot cost is \(O(\log^{m+3} T+T^{2/\nu}\log^5 T)=o(T)\) since \(b\ge h\) and \(2/\nu<1\). Uniformly over steps the averaging errors are at most \(b^2\) with probability tending to one by conditional Gaussian tails. Taylor remainders are \(O(L_f b^2)\), giving gradient errors \(O((1+L_f)b)\).

For arbitrarily high probability choose fixed positive radius and constants \(\mu,L\) so that \(L_f\le L\) and \(H\preceq-\mu I\) in that small ball about \(X\), by the assumed path properties. Starting within half the radius, distances obey
\[
 r_{k+1}\le(1-\mu/\log T)r_k+C_L b/\log T
\]
by averaging the Hessian along the segment for \(\log T>L\). This keeps the iterates inside since the equilibrium upper bound \(C_Lb/\mu\) tends to zero. The transient is then \(O(\exp(-\mu\log^2 T))=o(b)\), giving final center \(Y\) within \(O_p(b)\).

Use \(\lfloor T/(4p)\rfloor\) fresh repeats per site at \(Y\), with \(p\) the stencil size. The local regularity result, applied on arbitrarily large fixed multiples of \(b\), gives Taylor remainders \(O_p(b^{2+\beta})\) and averaging errors are \(O_p(T^{-1/2})=O_p(b^\nu)\). Thus the estimated Hessian \(B\) has error \(O_p(b^\beta)\) and inverse \(O_p(1)\) by nondegeneracy at \(X\) (fallback if singular). The estimated gradient \(G\) has error \(O_p(b^{1+\beta})\). Since \(\nabla f(X)=0\), the same local bound gives \(G=B(Y-X)+O_p(b^{1+\beta})\). Hence \(Z=Y-B^{-1}G\) satisfies
\[
 \operatorname{dist}(Z,X)=O_p(b^{\nu-1}).
\]

### Spending the remaining visits

Use \(\lfloor T/4\rfloor\) independent targets \(Z+dW\) modulo the torus with fresh standard Gaussian vectors \(W\), mapped to nearest sites for the cloud. In the continuum and dense regime \(b=h\) eventually, since on dense clouds \(Nh^m\gg\log T\) by \(N_*h^m=T h^{-m(\nu-2)}\). On \(\operatorname{dist}(Z,X)\le Ad\), conditioning on the function, cloud and past, each target has probability at least \(c_A(Rs/d)^m\) to lie within \(Rs\) of \(X\) for fixed \(R\) and large \(T\), by the Gaussian density. The conditional miss probability is therefore at most \(\exp(-c_A R^m/5)\) for large \(T\), as \(s^m/d^m=1/T\). Taking \(A\) then \(R\) large gives closest distance \(O_p(s)\). Mapping at most doubles this distance plus the cloud distance from \(X\), by triangle inequality. In the dense regime \(N^{-1/m}=o(s)\). Taylor thus gives an \(O_p(s^2)\) gap from \(f(X)\) in both cases, which implies the required quantile upper bounds since the cloud gap is even smaller or equal.

On the cloud also visit the \(\lfloor T/4\rfloor\) nearest sites to \(Z\). In the sparse regime, writing \(q=(T/N)^{1/m}\), we have \(d=o(q)\) and
\[
 (\log T/N)^{(\nu-1)/m}/q
 =[(\log T)^{\nu-1}/(TN^{\nu-2})]^{1/m}=o(1).
\]
Every cloud maximizer lies within \(O_p(N^{-1/m})=o_p(q)\) of \(X\) by the cloud gap bound and the positive pathwise lower bound on \((f(X)-f(x))/\operatorname{dist}(X,x)^2\) away from \(X\), extending uniformly to its punctured neighborhood by negative definiteness. Thus all sites as close to \(Z\) as a cloud maximizer lie within \(o_p(q)\) of \(X\). For fixed sufficiently small \(c>0\), the count within \(cq\) of \(X\) is binomial with mean below \(T/8\) by independence of the cloud and \(X\), and variance at most its mean. By Chebyshev it is below \(\lfloor T/4\rfloor\) with probability tending to one. This proves exact visitation with probability tending to one. Total cost is at most \(3T/4+o(T)\). Fill unused rounds arbitrarily and use any design for bounded horizons where allocations do not fit.
