# Realizing a stationary local design

## Statement

Let \(E=\mathbb R^d\) or the unit flat torus, with Lebesgue measure \(dy\). Put \(\mathcal M=\mathcal M_+(\mathbb R^d)\), the space of locally finite nonnegative Radon measures (zero included), with vague topology. Suppose
\[
 \delta=\delta_T\to0,\qquad \kappa=\kappa_T\to0,\qquad T\kappa\delta^d=1.
\]
For a tuple \(X=(x_1,\ldots,x_T)\in E^T\), let
\[
 M_X(y)=\kappa\sum_i\delta_{(x_i-y)/\delta}.
\]
On the torus sum over all integer lifts of every site, using any lift of \(y\). A shortest-displacement convention gives the same limit on every fixed compact window.

If \(Y\) has density \(p>0\) a.e. and is independent of \(X\), the possible weak limits of \((Y,M_X(Y))\) are exactly
\[
 J_{p,Q}(dy,dm)=p(y)\,dy\,Q_y(dm),\qquad
 Q_y\text{ stationary for a.e. }y,\qquad
 \int_E \lambda(y)\,dy\le1,\qquad
 \lambda(y)=\int m([0,1)^d)\,Q_y(dm).                         \tag{1}
\]
Here stationarity means invariance under all real translations of the **local** coordinates. Kernels are Borel up to choice of version. The budget is unweighted by \(p\). Recovery uses deterministic tuples with repeats, chosen without knowing \(p\). For any compact family \(\mathcal P\) of densities in \(L^1\) the selectors below satisfy
\[
 \sup_{Q\text{ satisfying (1)},\ p\in\mathcal P}
 d_{\rm BL}\big(\mathcal L_p(Y,M_{X_T(Q)}(Y)),J_{p,Q}\big)\longrightarrow0.       \tag{2}
\]
Use bounded compatible product metrics. This covers compact parameter sets of nonsingular Gaussian densities and their periodizations. A state-dependent formulation is given below.

## Necessity

For \(f\in C_c^+(\mathbb R^d)\) and \((\theta_a m)(B)=m(B+a)\), every tuple satisfies
\[
 \int_E M_X(y)(f)\,dy=\int f,\qquad M_X(y+\delta a)=\theta_a M_X(y).           \tag{3}
\]
The first identity uses all lifts on the torus. The laws are tight. Indeed truncate the density at height \(B\) with arbitrarily small lost mass, then (3) bounds the expectation of each \(m(f_j)\) under the truncated law by \(B\int f_j\), where \(f_j\ge1\) on the radius-\(j\) ball. Markov bounds with summable errors give simultaneous compact mass bounds, hence vague tightness. This is uniform on compact \(L^1\) families by finite nets, as is tightness of the first marginal.

Disintegrate a limit over its fixed first marginal. For \(q\in C_c(E)\) and bounded continuous \(F\) on \(\mathcal M\), we can pass to the limit in the unweighted integral \(\int q(y)\mathbb E F(M_X(y))\,dy\). Indeed approximate \(q/p\) by bounded continuous functions in \(L^1(p\,dy)\), with error uniform in \(T\). Using (3), replacing \(F\) by \(F\circ\theta_a\) changes that integral by at most
\[
 \|F\|_\infty\,\|q(\cdot-\delta a)-q\|_1\to0.
\]
Take countable determining tests and rational shifts, then use continuity of translations to get stationarity simultaneously for all shifts a.e.

Use \(F(m)=m(f)\wedge N\) and \(0\le q\le1\) in the same limit, then exhaust \(E\) and let \(N\uparrow\infty\). This gives \(\int_E\mathbb E_{Q_y}m(f)\,dy\le\int f\). Taking a countable exhaustion first gives local finiteness of the mean measure a.e. By uniqueness of translation-invariant locally finite measures up to scale, the mean is \(\lambda(y)\,du\) in local coordinates \(u\). Normalizing \(\int f=1\) proves (1). Equality need not hold. A stack of all sites at one point gives zero local measure in the limit.

## Recovery

Test unweighted integrals with \(q(y)F_f(m)\), where \(q\in C_c(E)\) and \(F_f(m)=e^{-m(f)}\) for nonnegative compactly supported continuous \(f\). Fix a countable determining family, taking countable dense classes on compact exhaustions and including nonnegative rational sums in the family of \(f\)'s. Laplace transforms determine the joint laws of the integrals against finitely many such functions, which determine the law on \(\mathcal M\).

Partition into half-open cubes \(C=c+[0,h)^d\) with \(h=1/\lceil\delta^{-1/2}\rceil\), and put \(L=h/\delta\), \(A=[0,L)^d\). On Euclidean space use only the finitely many cubes meeting \([-1/h,1/h]^d\). Every fixed test eventually has its macro support covered. Independently in each cube use this experiment.

1. With probability \(\alpha=h^{d/2}\) leave the cube empty. Otherwise draw \(Z\) uniformly in \(C\) and then \(m\sim Q_Z\).
2. Take \(n=\lfloor m(A)/\kappa\rfloor\) sites \(c+\delta V_i\) with the \(V_i\) conditionally iid from \(m|_A/m(A)\). Take none if \(n=0\).

The resulting random count \(N\) obeys
\[
 \mathbb E(N/T)\le (1-\alpha)\sum_C \delta^d L^d
       \frac{1}{|C|}\int_C \lambda(z)\,dz\le 1-\alpha.
\]
Consequently \(\Pr(N\le T)\ge\alpha\). No second moment of the count is needed.

Fix a test, with \(\operatorname{supp} f\subset[-R,R]^d\). In each cube integrate only on its interior at distance greater than \(R\delta\) from the faces. Let \(H\) be the sum of these integrals of \(q F_f\) using the sites drawn above. Only sites of the same cube contribute there. The omitted integral is bounded in absolute value by
\[
 D_T=\int_{\text{omitted}}|q(y)|\,dy=o(1),
\]
since \(\delta/h\to0\) and \(q\) is compactly supported. Independence and \(0\le F_f\le1\) give
\[
 \operatorname{Var}(H)\le\sum_C\left(\int_C |q|\right)^2\le h^d\|q\|_2^2.      \tag{4}
\]

To bound bias conditional on keeping the cube (including the case of zero sites), set \(u=(y-c)/\delta\), \(f_u(v)=f(v-u)\), and \(S=\kappa\sum_i f_u(V_i)\). On the interior, conditional on \(m\),
\[
 |\mathbb E S-m(f_u)|\le\kappa\|f\|_\infty,\qquad
 \operatorname{Var} S\le\kappa m(f_u^2).
\]
Both inequalities include the rounding-to-zero case. Since \(e^{-s}\) is 1-Lipschitz for \(s\ge0\), stationarity and Cauchy–Schwarz bound the integrated sampling error by
\[
 \kappa\|f\|_\infty\|q\|_1+\sqrt\kappa\,\|f\|_2\|q\|_2.
\]
Indeed \(\mathbb E m(f_u^2)=\|f\|_2^2\bar\lambda_C\) with \(\bar\lambda_C=|C|^{-1}\int_C\lambda\), and \(\sum_C|C|\bar\lambda_C\le1\). Before sampling, the expected Laplace test is the cell average of \(z\mapsto\mathbb E_{Q_z}F_f\), by stationarity. Averaging the continuous factor \(q\) instead costs at most \(\|q-\bar q_h\|_1=o(1)\), where \(\bar q_h\) denotes cell averages. Thus
\[
 \left|\mathbb E H-\int q(y)\mathbb E_{Q_y}F_f\,dy\right|
 \le D_T+\alpha\|q\|_1+\|q-\bar q_h\|_1+
 \kappa\|f\|_\infty\|q\|_1+\sqrt\kappa\|f\|_2\|q\|_2.          \tag{5}
\]
These errors do not depend on the kernel.

For a fixed finite set of tests, (4) and Chebyshev bound the probability of any deviation exceeding \(h^{d/8}\) by \(h^{3d/4}\sum_j\|q_j\|_2^2=o(\alpha)\). Hence a realization exists with all deviations small **and** \(N\le T\). Restore the omitted strips at cost \(D_T\) per test and put all unused sites at a fixed point. This last step changes each full integral by at most \(\|q\|_\infty(2R\delta)^d\) for large \(T\), regardless of multiplicity. The finite-test errors vanish uniformly in \(Q\).

## Borel choice and uniformity

By the uniform bounds choose deterministic integers \(k_T\uparrow\infty\) slowly enough that the first \(k_T\) integrals can all be matched to within \(1/(2k_T)\). For a Borel kernel \((s,y)\mapsto Q_{s,y}\) the target integrals are Borel in \(s\). The integrals realized by a fixed-length tuple are continuous functions of its sites, by dominated convergence (periodization is locally a finite sum). Enumerate rational tuples and choose the first matching every one of these tests to within \(1/k_T\). This is a deterministic Borel function of \(s\). Use a fixed tuple for the finitely many early horizons or on the Borel event that no index works. No simulation oracle or new randomness is needed by the resulting policy. The selection proves existence, without a computational efficiency claim. If the target kernel itself is the input, the required data are just its countable sequence of target integrals, with their product Borel structure.

For each fixed density \(p\), the realized and prescribed laws are uniformly tight by (3) and (1). If their bounded-Lipschitz distance did not tend uniformly to zero, take a violating sequence of kernels and a joint subsequence of weak limits of the two laws. Their integrals against \(g(y)F_f(m)\) coincide for bounded continuous \(g\), by approximating \(pg\) in \(L^1(dy)\) with countable macro tests. Hence the limits agree, a contradiction. Changing \(p\) on either side costs at most \(\|p-p'\|_1\) in bounded-Lipschitz distance, so finite nets prove (2). Gaussian densities depend continuously in \(L^1\) on mean and positive definite covariance, by pointwise convergence and equality of integrals. Periodization contracts \(L^1\) distance.

## Previous random state

Let \(S_T\) be a Polish-valued observed state with law \(\nu_T\Rightarrow\nu\), in a common space. Assume
\[
 \mathcal L(Y_T\mid S_T,X_T)=p_{S_T}(y)dy,
 \qquad s\mapsto p_s\text{ continuous in }L^1,\qquad p_s>0\text{ a.e. for }\nu\text{-a.e. }s.       \tag{6}
\]
One can include the predictive density itself as a state coordinate if its joint convergence is known. For a fixed state law \(\nu_T=\nu\), Borel dependence of \(p_s\) suffices. The possible joint limits are
\[
 \nu(ds)p_s(y)dy\,Q_{s,y}(dm),\qquad
 Q_{s,\cdot}\text{ satisfying (1) for }\nu\text{-a.e. }s.                       \tag{7}
\]
In particular the budget holds **conditionally**, even when the design is randomized given the previous state. The state cannot include information about the target that would invalidate (6).

For necessity, (6) gives convergence of the state-target marginal to \(\nu(ds)p_s(y)dy\). To remove the density, approximate \(a(s)q(y)/p_s(y)\) in \(L^1(\nu(ds)p_s(y)dy)\) by bounded continuous \(b(s,y)\), where \(a\in C_b\), \(q\in C_c\). The integrated approximation error before taking limits is bounded, for tests of size one, by
\[
 \int\nu_T(ds)\int |a(s)q(y)-p_s(y)b(s,y)|\,dy.
\]
The inner integral is bounded and continuous in \(s\) under (6), by \(L^1\) continuity and dominated convergence, so this error has the desired small limit. This also handles prelimit densities with zeros. Apply (3) as before with state multipliers \(a\). Countably many determining product tests give stationarity a.e. For nonnegative \(a\) the budget bound becomes \(\int a(s)\int\lambda_s(y)dy\,\nu(ds)\le\int a\,d\nu\), which yields the pointwise claim.

For recovery with fixed state law, apply the Borel selector and integrate its conditional errors by dominated convergence. For varying state laws, simply substituting \(S_T\) into a discontinuous target kernel need not work. Couple \(s_T\sim\nu_T\) and \(s\sim\nu\) with distance tending to zero in probability, using weak convergence on a Polish space. Disintegrate the coupling \(\pi_T\) and use the averaged kernel
\[
 \widetilde Q^T_{s_T,y}=\int Q_{s,y}\,\pi_T(ds\mid s_T).
\]
It satisfies (1) for \(\nu_T\)-almost every state by Fubini and convexity. The Borel selector for this kernel matches its target joint law up to \(o(1)\) in bounded-Lipschitz distance. Indeed the state laws are uniformly tight, the density image of each compact set is compact in \(L^1\), and sections of a joint bounded-Lipschitz test have the same bounds. The averaged target law differs from (7) by at most
\[
 \mathbb E_{\pi_T}\big[(d(s_T,s)\wedge2)+\|p_{s_T}-p_s\|_1\big]\to0
\]
in that distance. The selector uses only the observed state and the prechosen kernels, with no access to the coupled limiting state or to \(Y_T\).

## Scope

Independence in (6) matters. On the unit torus take a uniform target and put \(\lfloor 1/\kappa\rfloor\) sites exactly at the observed target, with the remainder stacked at the origin. Then the local law converges to the deterministic unit atom at zero, which is not stationary. Likewise, even for deterministic sites the family \(p_T=N(0,\delta_T^2 I)\) on Euclidean space gives an atom at a standard Gaussian displacement in the limit if \(\lfloor 1/\kappa\rfloor\) sites are placed at zero and the rest at a fixed nonzero point. This family escapes compact subsets of \(L^1\).

Weak recovery controls bounded continuous local objectives. It gives no automatic convergence for unbounded losses, moments of local mass, or utilities depending on windows growing with \(T\). The stack example shows exactly why a separate tail or uniform-integrability argument would be needed. Compactness of a family of nonsingular Gaussians excludes collapse of the predictive distribution on the scale \(\delta_T\).
