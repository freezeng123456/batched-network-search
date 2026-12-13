# Independent check of the boundary argument's local inputs

I checked [local energy](local_energy.md), [tiling](tile_check.md) and their use in [the boundary argument](BOUNDARY.md), §§3–5. Both local results survive for the stated scales. I found one rounding caveat in the application and a few implicit details worth making explicit. The posterior location approximation, quantization and backup moment estimates are inputs to this check.

## What to clarify in the application

* Use the centered Gaussian prior of the rounds README. The covariance specification alone in §1 would not imply either the Gaussian update or Haar location independent of curvature. Under the centered stationary Gaussian prior, joint translation invariance of the unique maximizer and its curvature gives this independence.
* In §4 use a first guard grid of \(q^d\) sites, \(q=\lfloor(\varepsilon T)^{1/d}\rfloor\). This uses at most the allowance. Its scaled mesh is \(1/(q h_1)\to0\) and its normalized density is \(q^d h_1^{2\nu+d}=q^d/T\to\varepsilon\), giving the claimed uniform convergence. If exact spending is desired, repeat the first sites in lexicographic order once each. This uses a bounded number of grid layers. The remainder's compact-window contribution is then \(O(h_1^{2\nu}(q h_1)^{d-1})=o(1)\) uniformly. Arbitrary rounding by stacking the remainder at one point can break **uniform** convergence. At \(d=4,m=2,\nu=1+\sqrt3\) the boundary condition holds and a remainder of order \(T^{3/4}\) occurs on subsequences. Its scaled mass there is of order \(T^{3/4-2\nu/(2\nu+4)}\to\infty\). Even a stack would be harmless at a Haar target in probability. This distinction does not change the coefficient.
* In §3 use the asymptotic closure of the feasible encodings. A finite-horizon encoding conditional on its reference coordinate need not be stationary. The limiting realization argument below gives the required almost sure constraint.

## Local precision and distant observations

On the volume-one torus the prior precision multiplier is \((1+4\pi^2|k|^2)^s\). For a deterministic RKHS test \(G(y)=f(x_h+hy)\) its gradient acquires a factor \(h\), and the squared prior plus observation norm is multiplied by \(h^{2\nu}\). This gives the stated covariance factor \(h^{2-2\nu}\) and energy \(h^{-d}\sum (h^2+|2\pi hk|^2)^s|c_k|^2\). Compact tests have \(c_k=h^d\widehat g(2\pi hk)\). A frequency cell has mass \(h^d\) under \(d\xi/(2\pi)^d\). As a separate check, for \(c>0\), Fourier duality and compact smooth density in \(H^s\) give
\[
 U(c\,du)_{11}=\int\frac{\xi_1^2}{|\xi|^{2s}+c}\frac{d\xi}{(2\pi)^d}
 =c^{-2(\nu-1)/(2\nu+d)} U(du)_{11},
\]
in agreement with the constant in MULTISTAGE.

The remainder kernel and its derivatives through order two have squared radial envelopes \(r^{5-2\nu}\) at zero and \(r^{3-2\nu}\) at infinity. Both are integrable at their respective ends for \(2<\nu<3\). Outside the central frequency box the center norm and frequency norm are comparable, including boxes adjacent to zero. The central remainder vanishes. Therefore weak \(L^2\) convergence gives local \(C^2\) convergence of remainders by compactness of the family of limiting kernels. A compactly weighted positive definite monomial Gram matrix controls the jets, including the constant mode which has small prior energy. Vague convergence preserves this bound eventually. The same Gram criterion makes the set of determining measures open.

The potentially delicate issue is density of compact tests in the limiting energy with arbitrary data measure. The cutoff bound scales correctly since \(Jb(Ry)=R^\nu Jb_R(y)\) and \(\|\chi_R Jb\|_{\dot H^s}=R^{-\nu}\|\chi Jb(R\,\cdot)\|_{\dot H^s}\). At unit scale the low part is smooth on the cutoff support after Taylor subtraction and the high part is \(H^s\) minus a quadratic. The resulting uniform bound reduces strong homogeneous convergence to smooth spectra away from zero. For those spectra the Schwartz term converges and each cutoff monomial has norm \(O(R^{|\alpha|-\nu})\to0\). For the data norm one cuts off the **whole** function \(q+Jb\) before mollifying. Its square is integrable by the lower energy bound on compact windows, even if neither summand is individually integrable. Mollification at fixed radius uses only local finiteness. No decay or uniform integrability of escaping observations is needed. The centered-lift convention is essential.

For adaptive data the Gaussian product likelihood gives the fixed-design covariance function at each deterministic argument, given the realized transcript. Evaluating that function at the true maximizer uses no Gaussian conditioning on that maximizer. At fixed \(h\) the scaled covariance is Borel in the centered multiset. One may take the variational supremum over a countable dense set of periodic trigonometric tests in the RKHS, using the centered fundamental cube for any periodized measure. Apply the sequential convergence criterion on an almost sure representation **jointly** with the state, action and full local measure, or use the extended continuous mapping theorem. The guard component makes the limiting Gram matrix nonsingular. This yields the joint transition as claimed.

## Tiling, arbitrary intensities and selectors

The exact unweighted integral of a compact test \(f\) of the local mass is \((n/T)\int f\) for \(n\) sites at \(T\kappa\delta^d=1\). The reference density may be removed by \(L^1(p\,dy)\) approximation of \(q/p\). The stationarity identity survives by translation continuity of \(q\) in \(L^1\). Truncating the mass and exhausting the macro space gives the integrated intensity bound. Translation invariance of the mean with finite compact mass yields intensity times Lebesgue measure for almost every macro coordinate. This only forces a first moment integrated against volume.

In the recovery construction the number of sites can have infinite second moment. The interior Laplace test is bounded even then. Its variance is at most \(h^d\|q\|_2^2\), where \(h\) here denotes the tiling mesh. Conditional sampling contributes integrated error at most
\[
 \kappa\|f\|_\infty\|q\|_1+
 \sqrt{\kappa}\|f\|_2\sum_C \sqrt{\bar\lambda_C}\int_C|q|
 \le \kappa\|f\|_\infty\|q\|_1+\sqrt\kappa\|f\|_2\|q\|_2 .
\]
This includes rounding to zero and uses only \(\sum_C |C|\bar\lambda_C\le1\). For a finite test list the failure probability \(O(h^{3d/4})\) is smaller than the budget-success probability lower bound \(h^{d/2}\). The intersection argument needs no independence between these events. The test-strip losses vanish and stacking unused sites affects at most \(O(\delta^d)\) macro volume per fixed test. Tightness follows by compact mass bounds after truncating the density. Laplace tests plus approximation of \(p g\) in \(L^1(dy)\) suffice to identify all joint subsequential limits, including when the target kernels vary. The simultaneous uniformity over compact \(L^1\) families follows by finite nets.

For the random fraction in §5 an explicit Borel implementation is available. For every integer pair \(T,1\le n\le T\), use weights \(1/(n\delta_j^d)\). Fix the largest \(k\le T\) for which the uniform finite-test estimates guarantee errors \(<1/(2k)\) on the first \(k\) tests, allowing a default if none works. Along each sequence \(n=\lfloor\tau T\rfloor\) with fixed \(\tau>0\), \(n\delta_j^d\to\infty\) and this \(k\to\infty\). Repeated integer values of \(n\) cause no ambiguity. For encoded action \(J(dy,dm)=\varphi(y)dy\,Q_y(dm)\) use the target integrals
\[
 \int \frac{q(y)}{\varphi(y)}\,\exp[-m(f)/\tau]\,dJ(y,m).
\]
These are Borel for \(\tau>0\) and require no jointly measurable choice of conditional versions. The torus analogue integrates \(q\) under Haar and the Laplace factor under the stationary marginal. Select the first rational tuple passing the looser \(1/k\) test bound. Continuity of the tuple tests gives existence. Multiplying the resulting measures by \(n/T\to\tau\) returns the correct weights. Use the empty list when \(n=0\). A limiting zero budget forces zero intensity and the zero measure almost everywhere. At the final measurement choose growing boxes inside the expanding fundamental cube with \(o(T)\) partition cells of vanishing mesh, and send surplus atoms to a diverging point still inside the cube. This keeps every rounding choice Borel.

## Random actions and observations from previous stages

Let \(F_T\) be the deterministic feasible encoded pairs of fraction and reference law. For any weak subsequential limit of random pairs, the closed sets \(\overline{\bigcup_{T\ge N}F_T}\) have limiting probability one for each \(N\). Every point of their intersection is a limit of deterministic feasible pairs at increasing horizons, hence has the required budget and stationarity. This is stronger than an average budget constraint. Reweighting by \(\phi_V/\varphi\) is continuous on this fixed-marginal space for \(V\) converging inside the positive definite cone. Use compact macro cutoffs and bound the omitted part by Gaussian tails. A uniform bound on the density ratio on all space is unnecessary. The proxy coupling preserves the target action law exactly, so bounded metric recovery error vanishes by dominated convergence even for actions with arbitrarily small positive fractions. Closeness to the observed state in probability suffices. The separate state-dependent lemma also works for varying state laws under the stated \(L^1\) continuity, since its density-removal error is a bounded continuous function of the state.

For \(y\) in a fixed window \(K\), \(\operatorname{supp} f\subset B_R\), \(\delta_j\le1\), and bounded predictive density \(p\), the older sites satisfy
\[
 \int_K p(y)\,\kappa \sum_{\rm old}|f((v_i-y)/\delta_j)|\,dy
 \le \|p\|_\infty\|f\|_1 N_{\rm old}(K+B_R)/T .
\]
The count on the right is \(o_P(T)\) by conditioning before the preceding batch's readings, using \(b_{j-1}/b_{j-2}\to0\), then transferring from the true location to the fitted center. Truncate local mass at one **before** total variation replacement and exhaust compact spectral and target windows. This also covers \(\delta_m=1\). On bounded windows Gaussian guard sampling has expected test value
\[
 (\lfloor\varepsilon T\rfloor/T)\int f(w)
 \sum_{\ell\in\mathbb Z^d}\varphi(y+\delta_j w+\ell/b_{j-1})\,dw .
\]
Nonzero lifts vanish uniformly there for \(j\ge2\), and the variance is \(O(\kappa)\) by the same identity with \(f^2\). Thus the stated guard limits hold for the shrinking and fixed relative windows. All of these steps give weak or in-probability conclusions. They do not supply the independent tail estimate needed to remove clipping on the upper bound.
