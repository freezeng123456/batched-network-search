# Independent audit of the critical cloud window

I found no counterexample to (1) or (7) in the supplied argument. The order of limits matters throughout. First take the horizon to infinity at fixed cloud ratio \(c>0\), then vary \(c\). The two-sided polynomial bounds in (7) alone do not identify the small-\(c\) exponent.

I obtain a further comparison. Write \(F_D(u)=\Pr(\det[-D^2f(X)]\le u)\). For the specified spectrum and \(2<\nu<3\), the argument below yields
\[
 F_D(2u)\le C F_D(u),\qquad
 k F_D(c)\le \liminf_T (1-p_T)\le \limsup_T(1-p_T)\le C'F_D(c)
 \tag{A}
\]
for sufficiently small positive \(u,c\). This removes the exponential smoothing from (1). It leaves open the actual exponent, existence of a limit of the optimal probabilities, and leading constants. The new comparison uses the unconditioned Fourier estimates of (8) and supplies an independent proof of the polynomial lower bound of (7).

## Checks of the existing argument

* **Posterior and missed sites.** The selected bump index depends only on the independent residual, so the hidden vector is standard Gaussian after revealing the other coefficients. With the cloud and coins included, the adaptive likelihood is a product at the realized queries. The eigenvalue bounds in (2) hold on every transcript. In particular the lower density estimate holds simultaneously on the entire transcript-dependent union of parameter images when the posterior mean is bounded. The events controlling \(F\), its Hessian and the isolated-site count can be tested before this transcript. Conditioning the Gaussian law on the actual maximum would invalidate that shortcut. No such step is needed.
* **Truncations and geometry.** For fixed truncations and fixed \(c\), all the small neighborhoods lie in an \(O(b)\) ball with deterministic implicit constant. The random Hessian modulus there is \(o_p(1)\), by the original path and the perturbation bound. After requiring the gradient remainder to be at most \(b\), the image radius bound \(C R\) is independent of the truncations. The isolated count has mean comparable to \(cTR^m/D_F\) and relative variance \(O((N|E|)^{-1}+N^{-1})\). The image volume per site includes \(D_F/(Nb^m)\), cancelling the curvature denominator. This is why the lower bound on misses persists as the truncations are removed.
* **Attainability.** At the pilot scale \(h/\log T\), the cost bound grows by only a polylogarithmic factor against the strict saving \(T^{2/\nu}=o(T)\). Interpolating the exact Taylor quadratic introduces no displacement error. For the residual, the \(O_p(b)\) gradient bound times the \(o_p(h)\) displacement is \(o_p(h^\nu)\). An independent average at each stencil site has variance asymptotic to \(4p/T\), giving variance \(2p\) per scaled central difference. The conditional Fourier limit transfers through (4) by approximation of integrable path weights, including the determinant and global maximum indicator. The ellipsoid used to bound the number ranked ahead is centered at the actual \(X\) with the actual Hessian, which permits the path-conditional binomial calculation. The ranking itself may depend on the cloud.
* **Polynomial tails.** In (8), regression subtracts \(O(r^\gamma R^\gamma)\) from the cross-scale covariance, bounded in magnitude by \(C(r/R)^\gamma\). A row sum chosen sufficiently small makes the stated normal-density comparison strictly contractive, even for a large fixed standardized threshold. For the lower bound the independent objects are the Fourier bands before regression. The simultaneous event in (9) follows from the bandwise events without assigning independence to the nested balls or the regressed bands. The shift has zero gradient and Hessian at zero. Its squared norm is \(O(J+1)\) since the two different Sobolev orders give geometric decay across scales. Translation of the unconditional process then gives the stated lower bound for the residual event, which is independent of the jet.
* **Large \(c\).** The isolated-site argument can preassign independent standardized batch noises to every attempted pilot average, with fresh independent fit noises. Its good event is uniform over clouds meeting the covering requirement. At fixed \(c\), the void probability and second moment estimates can therefore be used despite the cloud-dependent location estimate. No uniform claim for a diagonal sequence \(c_T\) follows.

A small improvement in (7) is immediate. Take any exponent \(\eta>0\) produced by the separated scales, reducing it if necessary so that \(\eta<1/2\). In the last-row decomposition of the positive matrix, let \(d\) be the leading principal determinant and \(s\) the Schur complement. The vector with last entry one and first block chosen to minimize the quadratic form shows that the least eigenvalue is at most \(s\). The determinant weight, Jacobian and extra factor \(s^\eta\) then integrate to at most
\[
 d^{3/2}\int_0^{u/d}s^{1+\eta}\,ds
 =\frac{u^{2+\eta}}{2+\eta}\,d^{-1/2-\eta}.
\]
The remaining determinant power is integrable against the Gaussian bound. Indeed the same decomposition sends a power \(-a\), \(a<1\), to \(1/2-a\) on the next leading block, with a finite integral in the new Schur complement. A second step leaves a nonnegative power if needed. In dimension one the claim follows directly. Hence the gain in this bound can be \(\eta\) in place of \(\eta/m\).

## A doubling bound for the determinant

Use \(\beta=\nu-2\) and the \(\gamma\) of (8), so \(0<\gamma<\beta\). Work at deterministic zero and condition on \(U=(\nabla f(0),-D^2f(0))=(0,B)\), with \(B\succ0\). Let \(m_B\) denote the regression mean, \(R\) the centered regression residual, and
\[
 S(x)=R(x)-R(0),\qquad b_B(x)=m_B(0)-m_B(x),\qquad
 p(B)=\Pr\{S(x)\le b_B(x)\text{ for all }x\}.
\]
All norms of points are distances from zero, using shortest lifts.

The weak inequalities here agree almost surely with uniqueness for each fixed \(B\). On any nonempty closed region \(\{|x|\ge 1/n\}\), choose a smooth function equal to one there and vanishing near zero. Its finite Sobolev norm of order \(m/2+\nu\) gives a real Gaussian Fourier functional with this covariance function against \(f\), independent of \(U\) since its first two derivatives vanish at zero. Regressing \(R\) on that functional adds a nondegenerate independent Gaussian constant to the supremum of the increments on the region. The supremum thus has no atom at zero. Take the countable union over \(n\). By (4),
\[
 F_D(u)=p_{\nabla f(0)}(0)\int_{B\succ0,\ \det B\le u}
       \det B\,g(B)\,p(B)\,dB,
 \tag{B}
\]
where \(g\) is the nonsingular Gaussian Hessian density under gradient conditioning.

### Finite constraints and Gaussian concentration

Take any finite set \(H=\{x_i\}\) of distinct nonzero torus points closed under reflection. Write \(S_i=S(x_i)\), \(b_i=b_B(x_i)\), \(E=\{S_i\le b_i\ \forall i\}\), and
\[
 P_H(b)=\Pr(E),\qquad \alpha_i=\partial_{b_i}\log P_H(b)\ge0 .
\]
The Gaussian covariance on this grid is nonsingular. Smooth bumps separating the points and vanishing near zero supply independent directions in the sense that any nontrivial linear combination of the \(S_i\) has nonzero covariance with one such Fourier functional. Thus the distribution function is positive and smooth. Reflection preserves the residual law and \(b_B\), so reflected indices have equal \(\alpha_i\).

The function \(P_H\) is log-concave by the finite-dimensional Prékopa theorem applied to the Gaussian density times the indicator of the convex set \(s_i\le b_i\) in \((s,b)\). One can first restrict \(b\) to any bounded box to have joint integrability. For any centered jointly Gaussian linear functional \(L\) and \(v_i=\operatorname{Cov}(S_i,L)\), exponential tilting gives
\[
 \mathbb E[e^{tL}\mid E]=e^{t^2\operatorname{Var}(L)/2}
                         P_H(b-tv)/P_H(b).
\]
Differentiating at zero and then applying the log-concave tangent bound gives
\[
 \mathbb E[L\mid E]=-\sum_i\alpha_i v_i,\qquad
 \mathbb E[e^{t(L-\mathbb E[L\mid E])}\mid E]\le e^{t^2\operatorname{Var}(L)/2}.
 \tag{C}
\]

One useful consequence is
\[
 \sum_i\alpha_i |x_i|^{\nu+\gamma}\le C\sqrt{\log(1/P_H)}.
 \tag{D}
\]
Indeed use a fixed nonnegative function \(\phi(x)\ge k|x|^{\nu+\gamma}\) with value, gradient and Hessian zero at zero and finite Sobolev norm of order \(m/2+\nu\). Sum the nonnegative smooth annular cutoffs from the proof of (7) at dyadic scales \(r\), with amplitude \(r^{\nu+\gamma}\), and add the smooth outer cutoff. The norms are \(O(r^\gamma)\), summable, and the series converges in \(C^2\). Its Fourier functional \(L_\phi\) is independent of \(U\) and satisfies \(v_i=\phi(x_i)\). Jensen's inequality applied to the unconditional Gaussian exponential gives \(-\mathbb E[L_\phi\mid E]\le\sqrt{2\operatorname{Var}(L_\phi)\log(1/P_H)}\). Now use (C).

For small \(r\) there is also a bound independent of the grid,
\[
 \Pr\left(\sup_{|x|\le r}|S(x)-\mathbb E[S(x)\mid E]|>t r^\nu
             \,\middle|\, E\right)\le C e^{-k t^2},\qquad t\ge1 .
 \tag{E}
\]
The residual gradient and Hessian vanish at zero. The unconditional standard deviations of its Hessian entries at \(x\) are at most \(C|x|^\beta\) since regression contracts the original increments. Integrate twice to bound the standard deviation of \(S(x)-S(y)\) by \(Cr^{\nu-1}|x-y|\) within the ball. Use (C) on dyadic nets with \(O(2^{jm})\) edges at level \(j\) of length \(O(r2^{-j})\), starting at zero. Assign thresholds proportional to \(tr^\nu 2^{-j/2}\) summing to \(tr^\nu\). The sum of the edge tail bounds is at most \(\sum_{j\ge0}C2^{jm}e^{-k t^2 2^j}\le C'e^{-k't^2}\). Continuity gives (E).

### The even covariance controls the active constraints

For shortest lifts define
\[
 Q(x)=\tfrac12(f(x)+f(-x))-f(0)+\tfrac12x^\top A_0x,\qquad A_0=-D^2 f(0).
\]
Its Fourier multiplier \(\cos t-1+t^2/2\), \(t=2\pi j\cdot x\), is nonnegative for every frequency and strictly positive for \(t\ne0\). Hence \(\operatorname{Cov}(Q(x),Q(y))\ge0\) everywhere. For any two points in \(A_r=\{r/2<|x|\le r\}\) it is at least \(k r^{2\nu}\) for all sufficiently small \(r\). To see this, take a unit vector \(v\) bisecting the directions of \(x\) and one of \(y,-y\) making a nonobtuse angle. The absolute projections of both unit directions on \(v\) are at least \(1/\sqrt2\). Integer frequencies within \(1/(4r)\) of \(v/r\) have both multipliers bounded below by a fixed positive constant. There are at least \(k r^{-m}\) of them, each with spectral weight at least \(k r^{m+2\nu}\).

The even part of \(S\) is \(Q-\mathbb E[Q\mid U]\). By (8), \(\|\operatorname{Cov}(Q(x),U)\|\le C |x|^{\nu+\gamma}\), increasing \(C\) for points away from zero. Thus its covariance satisfies
\[
 K_{\rm even}(x,y)\ge
 k r^{2\nu}\mathbf 1_{\{x,y\in A_r\}}
       -C |x|^{\nu+\gamma}|y|^{\nu+\gamma}
 \tag{F}
\]
for every sufficiently small \(r\). The same regression shows
\(b_B(x)\ge \frac12 x^\top Bx-C\|B\|_F |x|^{\nu+\gamma}\).
In (C) for \(L=S(x)\), reflection symmetry of the multipliers \(\alpha_i\) and of the law lets us replace the covariance by \(K_{\rm even}(x,x_i)\). Indeed averaging over the reflected second argument also removes the odd part of the first.

Let \(\ell=\lambda_{\min}(B)\), \(L_*=1+\|B\|_F+\sqrt{\log(1/P_H)}\), and \(M_r=r^\nu\sum_{x_i\in A_r}\alpha_i\). For \(x\in A_r\), (C), (D) and (F) give
\[
 b_B(x)-\mathbb E[S(x)\mid E]\ge
 r^\nu\big(k\ell r^{-\beta}+ k M_r-C L_*r^\gamma\big).
 \tag{G}
\]
If we tighten all the inequalities in \(A_r\) by \(r^\nu\), the probability divided by \(P_H\) is at most \(e^{-M_r}\) by the log-concave tangent inequality. By (E) and (G), the same ratio is at least \(1-C e^{-kt^2}\) whenever
\(t=k\ell r^{-\beta}+k M_r-C L_*r^\gamma-1\ge1\),
with the constants from (G) inside \(t\). Taking a fixed sufficiently large threshold for \(t\) forces \(M_r\le\log 2\) above that threshold. Below it (G)'s expression for \(t\) directly bounds \(M_r\). Consequently
\[
 M_r\le C(1+L_*r^\gamma).
 \tag{H}
\]
Put \(a=\gamma/\beta\in(0,1)\), \(W=L_*\ell^a\), \(q=\ell r^{-\beta}\). Then \(L_*r^\gamma=W q^{-a}\). For \(q>Q_*=C_0(1+W)^{1/(1+a)}\) with \(C_0\) large enough, the expression for \(t\) is at least \(k' q\) even after dropping the nonnegative \(M_r\) term. Taking negative logarithms of the ratio bound yields
\[
 M_r\le C e^{-k' q^2}.
 \tag{I}
\]

### A derivative bound and an independent polynomial lower bound

For each fixed \(M<\infty\) and \(0<\ell\le M\),
\[
 \ell\sum_i\alpha_i |x_i|^2\le C_M(1+W^{2/(1+a)}).
 \tag{J}
\]
Outside a fixed small ball use (D), at cost \(C\ell L_*\le C_M W\). Inside, use dyadic annuli. Each contributes at most \(q M_r\). On scales \(q\le Q_*\), (H) gives at most \(C(q+W q^{1-a})\), summable geometrically up to \(C(Q_*+W Q_*^{1-a})\) because \(a<1\). This has the bound in (J), and all larger \(q\) use (I).

Fix the eigenvectors and other eigenvalues and vary the least eigenvalue \(\ell\) downwards. The mean is linear in \(B\), and its derivative in this direction has vanishing gradient at zero and uniformly bounded Hessian by regression on the fixed jet. Thus \(|\partial_\ell b_B(x_i)|\le C|x_i|^2\). By (J),
\[
 \left|\partial_{\log\ell}\log P_H(b_B)\right|\le C_M(1+W^{2/(1+a)})
 \tag{K}
\]
whenever the conditions of (J) hold.

By (B) at \(u=\infty\), some bounded set of positive definite matrices of simple spectrum with \(\|B\|_F\le M\) and \(p(B)\ge p_0>0\) has positive measure under the integral in (B). For any such matrix let \(B_t\) replace only its least eigenvalue by \(e^{-t}\ell\), \(t\ge0\). On every finite grid \(y(t)=-\log P_H(b_{B_t})\) satisfies
\[
 y(0)\le\log(1/p_0),\qquad
 y'(t)\le C_M+C_M e^{-2at/(1+a)} y(t).
\]
Indeed \(W\le C_M e^{-at}(1+\sqrt{y(t)})\), and \(1/(1+a)<1\). The integrating factor stays bounded away from zero because the exponential coefficient is integrable. Therefore \(y(t)\le C_{M,p_0}(1+t)\). Pass to nested finite symmetric grids with dense union by continuity to conclude \(p(B_t)\ge e^{-C(1+t)}\).

Off the repeated-eigenvalue null set the transformation \(B\mapsto B_t\) is injective, with Jacobian
\[
 e^{-t}\prod_{j=2}^m\frac{\ell_j-e^{-t}\ell}{\ell_j-\ell}\ge e^{-t},
\]
where \(\ell_j\) are the other ordered eigenvalues. In eigenbasis coordinates an infinitesimal rotation contributes an off-diagonal entry equal to its angle times the corresponding eigenvalue difference, yielding these factors. The diagonal change contributes \(e^{-t}\). The determinant is multiplied by \(e^{-t}\) and the Gaussian density ratio stays bounded below on the bounded set. Integrate over its image in (B) with \(e^{-t}=u/M^m\) to obtain \(F_D(u)\ge k u^P\) for some finite \(P\) and all sufficiently small \(u\).

### Comparison when halving the least eigenvalue

Take \(u\) sufficiently small. With \(P\) from the lower bound in (7), restrict (B) for \(F_D(2u)\) to matrices satisfying
\[
 \|B\|_F\le K\sqrt{\log(1/u)},\qquad p(B)\ge u^{P+1}.
\]
The omitted integral is \(O(u^{P+2})\) for large fixed \(K\), using \(\det B\le2u\) and the Gaussian tail. Throughout the halving of the least eigenvalue, \(\ell\le(2u)^{1/m}\). As long as \(P_H(b_B)\ge u^{P+2}\) along this path, \(W=o(1)\) uniformly. The initial probability is at least \(u^{P+1}\). It cannot reach \(u^{P+2}\) because integrating (K) with \(M=1\) up to any first crossing would give a log drop at most \(C\log 2\). Here \(M\) bounds only the least eigenvalue in (K). Thus for the resulting matrix \(B'\) with least eigenvalue halved,
\[
 P_H(b_{B'})\ge 2^{-C} P_H(b_B).
\]
Take nested finite symmetric grids with dense union. Continuity and the no-tie argument give \(p(B')\ge 2^{-C}p(B)\).

Finally the same Jacobian formula at \(t=\log2\) gives a lower bound \(1/2\). Also \(g(B')/g(B)\ge k\) because the quadratic log-density changes by at most \(C\ell(\|B\|_F+\ell)=o(1)\). The determinant is halved. Integrating over this image in (B) proves \(F_D(u)\ge k F_D(2u)-O(u^{P+2})\). Absorb the error using the polynomial lower bound.

The doubling inequality extends to all positive \(u\) by monotonicity and positivity at one fixed small threshold. In the upper bound of (1), the contribution of \(2^j c<D\le 2^{j+1}c\) is at most a fixed constant times \(e^{-k2^{2j/m}} C^{j+1} F_D(c)\). This is summable uniformly in \(c\). The lower bound of (1) on \(D\le c\) gives the reverse comparison in (A).
