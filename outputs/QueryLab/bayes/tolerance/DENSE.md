# Sharp success probability for a small true-value gap in a dense cloud

Use the model, information available to the learner, and analytic estimates of [LIMIT](../LIMIT.md). In particular the sites are iid uniform and independent of the Matérn path on a fixed smooth closed volume-one manifold, \(m\ge2,\ 2<\nu<3\). The visits have independent standard normal noise, repeats count, and at most \(L\le T\le N\) distinct visited sites can be reported. Put
\[
 a=(\nu-1)/(2\nu),\quad b=T^{-a},\quad h=T^{-1/(2\nu)},\quad
 e=L^{-1/m},\qquad L\to\infty,\quad L/T\to\lambda,\quad Nb^m/L\to\infty .
\]
There is no upper restriction on the growth of \(N\). Let \(X\) maximize the path, \(A=-\nabla^2 f(X)\) in an orthonormal frame, and \(C=c_{m,\nu}\) be the per-coordinate gradient constant of LIMIT. Let \(D_\pi\) be the best true value in the cloud minus the best true value among the reports. An empty list fails.

For each fixed \(t>0\) the sharp limit is
\[
 \boxed{\displaystyle
 \lim_{T\to\infty}\sup_\pi\Pr\{D_\pi\le t b^2 e^2\}
 =
 \mathbb E G_m\!\left[
 (2t)^{m/2}\,\frac{\sqrt{\det A}}{C^{m/2}}\,
 q_*(1-\lambda q_*)^{am}\right],\qquad
 q_*=\min\{1,[\lambda(1+am)]^{-1}\}.}                     \tag{1}
\]
Take \(q_*=1\) at \(\lambda=0\). The same limit holds with \(f(X)\) as benchmark. The expectation uses the original distribution of the Hessian. For a design reserving \(qL\) final visits with \(1-\lambda q>0\), the constructive bound below gives the expression with \(q\) replacing \(q_*\). The profile \(G_m\) is strictly increasing. The visit split therefore agrees with LIMIT despite the change of law and the square root on the Hessian determinant.

## 1. The Euclidean coverage profile

Write \(\kappa_m\) for unit ball volume. Let \(F_m(d)\) be the supremum of the volume fraction covered by closed unit balls in periodic configurations with at most \(d\) centers per unit volume. Allow an arbitrary cubical period of side \(P>0\) and any finite motif of at most \(dP^m\) centers. Write \(F=F_m\). Define
\[
 G_m(x)=\sup_{u\ge0,\ \int_{\mathbb R^m}u\le x}
             \int_{\mathbb R^m}\phi_m(z)F(u(z))\,dz                       \tag{2}
\]
over measurable functions, with \(\phi_m\) the standard normal density.

Here are elementary facts establishing that (2) is a well-defined, usable law. The volume bound gives \(F(d)\le\min(1,\kappa_m d)\). A cubic lattice gives equality to \(\kappa_m d\) for \(d\le 2^{-m}\) and equality to one for \(d\ge d_c=(\sqrt m/2)^m\). The function is nondecreasing and concave. Indeed, split a large cube of side \(R\) into two slabs of prescribed volume fractions and place in each slab the restriction of a fixed competing periodic pattern. The counts and covered volumes differ from the period averages times slab volumes by at most \(O(R^{m-1})\), from incomplete periods and a strip of width one. Remove any excess centers above the prescribed mixture budget rounded down. At most \(O(R^{m-1})\) removals are needed, each costing at most \(\kappa_m\) volume. Periodize the big cube, send \(R\) to infinity, then let both patterns approach their suprema. Concavity and the volume bound give Lipschitz constant \(\kappa_m\).

The function \(G_m\) is nondecreasing, concave by mixing feasible fields, and Lipschitz with constant \(\kappa_m\phi_m(0)\) by its bound at zero. It tends to one by filling expanding cubes at \(d_c\). At finite \(x\) choose a ball of volume greater than \(\kappa_m x\), on which \(\phi_m\) is bounded below. Its uncovered volume is bounded away from zero. Thus \(G_m(x)<1\), and concavity gives strict increase. In particular the limiting law is continuous in \(t>0\). For a check at small budgets, \(G_m(x)/x\to\kappa_m\phi_m(0)\) as \(x\downarrow0\), by using density \(2^{-m}\) in a ball shrinking to the origin.

A scalar threshold suffices to solve (2) given \(F\). Put \(D(s)=F'_+(s)\) for \(0<s<d_c\), a nonincreasing function with integral one. Then
\[
 G_m(x)=\inf_{\tau\ge0}\left\{\tau x+
 \int_{\mathbb R^m}\int_0^{d_c}(\phi_m(z)D(s)-\tau)_+\,ds\,dz\right\}.       \tag{3}
\]
In fact \(F(d)=\int_0^{d\wedge d_c}D(s)\,ds\). For \(x>0\) use \(u_\tau(z)=|\{s:\phi_m(z)D(s)>\tau\}|\). Its integral is
\[
 \kappa_m\int_0^{d_c}
       [2\log(\phi_m(0)D(s)/\tau)]_+^{m/2}\,ds,
\]
with zero integrand when \(D(s)=0\). This is continuous and strictly decreasing from infinity to zero on \(0<\tau<\kappa_m\phi_m(0)\), using the interval where \(D=\kappa_m\). Choose it to equal \(x\). The threshold sets in \(s\) are initial intervals, giving equality in the positive-part upper bound. This formula leaves a geometric optimization in dimension \(m\) and makes no assumption about the optimal type of packing or covering.

**Finite approximation with an error bound.** For any \(P>2\) put \(n_P=\lceil P\sqrt m/2\rceil^m\). On the flat cubic torus of side \(P\) compute the maximum covered fraction \(a_k\) for \(k=0,\ldots,n_P\) centers. The last fraction is one by a grid. Let \(U_P\) be the least concave nondecreasing majorant of the points \((k/P^m,a_k)\), extended constantly after the last point. Then
\[
 0\le F(d)-U_P(d)\le 1-(1-2/P)^m\le 2m/P\qquad(d\ge0).
\]
The first inequality follows from concavity and periodization. For the other, translate a cube of side \(P\) uniformly over a period of any competing pattern for \(F(d)\). Its expected covered fraction equals the global fraction and its expected count is at most \(dP^m\). With \(k\) centers inside, its coverage is bounded by \(U_P(k/P^m)\) plus the relative volume of the width-one boundary strip, by repeating just the inside centers. Jensen gives the claim. Replacing \(F\) by \(U_P\) in (2) loses at most \(2m/P\), uniformly in \(x\). Even restricting the torus centers to a finite grid of mesh radius \(\xi<1\) costs at most \(n_P\kappa_m[1-(1-\xi)^m]/P^m\) extra by shrinking each ball before snapping. One may include the full-cover grid in this finite grid. These bounds need no convergence theorem about optimal spatial patterns.

## 2. A Gaussian with many small balls

Let \(g_\Gamma\) be the density of \(N(0,\Gamma)\). For radius \(r\downarrow0\) and \(K\) a nonnegative integer, the largest Gaussian probability of a union of at most \(K\) radius-\(r\) balls is
\[
 G_m(Kr^m/\sqrt{\det\Gamma})+o(1).                                      \tag{4}
\]
The error is uniform for \(Kr^m\) bounded and \(\Gamma\) ranging over a compact subset of the positive definite cone. In the lower bound all centers may be restricted to a fixed large ball at a cost going to zero as that ball grows.

First replace the discrete objective by the continuum supremum
\[
 \sup_{\int u\le Kr^m}\int g_\Gamma(y) F(u(y))\,dy,\quad u\ge0 .
\]
Changing variables \(y=\Gamma^{1/2}z\) gives the right side of (4) without the error. For an upper bound, partition space by half-open cubes of side \(\ell\). In a cube with \(k\) assigned centers the coverage from within is at most the fraction \(F(kr^m/\ell^m)\) by repeating the cube and rescaling. Outside centers affect only a strip of relative volume at most \(2mr/\ell\) for \(2r<\ell\). Replacing \(g_\Gamma\) by its cube averages costs \(O(\ell)\) in \(L^1\), uniformly, since the supremum of its gradient on every cube of side at most one has a common integrable Gaussian-tail envelope. The field taking value \(kr^m/\ell^m\) in each cube has total mass at most \(Kr^m\). Taking \(\ell=\sqrt r\) gives the upper bound.

For the lower bound pass to a subsequence with \(Kr^m\to v,\ \Gamma\to\Gamma_0\). If \(v=0\) the claim follows from the upper bound. Otherwise choose a nearly optimal field for \((v,\Gamma_0)\) of mass strictly less than \(v\) by continuity in budget. Truncate to a large cube and replace it by averages on a finite grid of subcubes. Jensen's inequality for \(F\) and the same Gaussian approximation lose arbitrarily little for a fine grid. For each constant density \(d\) use a fixed periodic configuration approximating \(F(d)\). In each subcube scaled up by \(1/r\) retain complete periods only. Counts are bounded by \(d\) times scaled volume, and the lost fraction tends to zero from incomplete periods and the width-one boundary. The resulting total count is at most \(K\) eventually. Gaussian densities converge in \(L^1\), so this proves (4) and uniformity by subsequences. Restricting centers to a ball of radius \(R\) can also cost at most the Gaussian tail outside radius \(R-r\) by deleting other centers. Rational centers approximate any finite union in Gaussian measure by continuity.

## 3. What is needed from the posterior analysis

The preliminary and stencil arguments of LIMIT §§1–4 apply with the full cloud or with a fixed independent half of it. For \(J=N\) or \(J=\lfloor N/2\rfloor\) the pilot uses \(o(T)\) readings, \(J^{-1/m}=o(b)\), and
\[
 (\log J/J)^{1/m}/h=O\big((b/h)\log(1/b)^{1/m}\big)=o(1).
\]
Here \(J\ge b^{-m}\) eventually and \(\log x/x\) decreases at large \(x\). This replaces the finite-\(c\) mesh calculation. Only the pilot and the repeated finite stencil need sites at this stage. The argument for the selection bias uses a net of size \(O(d^{-m})\) for \(b\ll d\ll h\), independent of the upper size of the cloud. The microscopic mesh \(be\) is never required to hold uniformly.

Use the orthonormal projection coordinates of LIMIT, denoted \(x(\cdot)\), centered at the pilot net point \(u\) in a chart of fixed inner margin. Let \(w\) maximize the posterior mean \(\bar f\), let \(B=-\nabla^2\bar f(w)\) in these coordinates, and let \(S\) be the posterior coordinate gradient covariance there. After a fixed positive fraction of stencil readings, even with the extra data allowed in the converse, LIMIT gives
\[
 |X-w|=O_p(b),\quad \|f-\bar f\|_{C^2}=o_p(1),\quad
 \det B-\det A=o_p(1).
\]
Both \(B\) and \(S/b^2\) are positive definite with eigenvalues and inverse eigenvalues tight, working on events of probability tending to one. All comparisons can first truncate to fixed spectral bounds, letting them exhaust the probability at the end.

We need the law of the continuous location, since there can be very many small target sets. Conditional on the transcript including the sites, in total variation in probability,
\[
 Y=B^{1/2}(x(X)-x(w))/b
       \ \sim\ N(0,\Gamma),\qquad
 \Gamma=B^{-1/2}(S/b^2) B^{-1/2},                                      \tag{5}
\]
where the relation means an error \(o_p(1)\). Define coordinates arbitrarily on chart failure. Here is a direct justification from the quoted consistency. Translate coordinates to \(w=0\). Given the transcript write
\[
 f=\bar f+R+k^\top Z,\qquad
 Z=S^{-1/2}\nabla f(0)\sim N(0,I_m),\quad
 k(x)=\operatorname{Cov}(Z,f(x)\mid\text{data}).
\]
Gaussian regression makes \(R\) independent of \(Z\) conditionally, with \(\nabla R(0)=0\). Let \(J(x)\) have columns \(\nabla k_j(x)\), so \(J(0)=S^{1/2}\). The \(C^2\) norm of \(k\) tends to zero in probability on the chart. Indeed conditional \(C^2\) deviations of \(f-\bar f\) vanish in probability by the tower property. Every pointwise derivative is conditionally centered Gaussian, so its conditional standard deviation vanishes uniformly over chart points and derivatives of order at most two, by bounding its tail by the conditional norm tail. Cauchy–Schwarz gives the assertion for \(k\), and then \(R=o_p(1)\) in \(C^2\).

On a fixed ball in \(y=x/b\), the equation for a critical point is
\[
 Z=\Psi_R(y)=-[J(by)/b]^{-1}\,\nabla(\bar f+R)(by)/b.
\]
Uniformly there, \(J(by)/b=S^{1/2}/b+o_p(1)\) in \(C^1\). The other factor is \(-By+o_p(1)\) in \(C^1\), by Hessian consistency, tight continuity moduli, and the zero gradients at zero. Thus \(\Psi_R\) is \(C^1\)-close to the linear map \((S/b^2)^{-1/2}B y\). With the spectral truncation it is injective by the derivative bound on the convex ball. Conditional on \(R\) and the data, on this good event the subprobability density for a critical point there is \(\phi_m(\Psi_R(y))|\det D\Psi_R(y)|\), converging in \(L^1\) on the ball to the corresponding linear density. A maximizer inside the ball agrees with that point. The integrated error from the maximizer lying outside is bounded by its tail from \(|X-w|=O_p(b)\), which can be made arbitrarily small by enlarging the ball. The Gaussian tail obeys the same bound under truncation. Averaging over \(R\), then exhausting the ball and spectral truncations, proves (5) by boundedness and Markov's inequality. This argument works for transcript-dependent unions with no rate restriction on their number.

For sites near \(X\), Taylor expansion at the true maximizer, continuity of the Hessian, and the same truncation give uniformly
\[
 f(X)-f(z)=(1+o_p(1))\,\tfrac12
       \|B^{1/2}(x(z)-x(X))\|^2.                                     \tag{6}
\]
It suffices to restrict to any shrinking neighborhood in this chart. The comparison holds also with a consistent positive definite estimate of \(B\). Crucially there is no additive error on scale \(b^2\) in (6). The cloud benchmark satisfies
\[
 0\le f(X)-\max_{\rm cloud} f=O_p(N^{-2/m})=o_p(b^2 e^2)               \tag{7}
\]
by conditional nearest-neighbor distance given the path and local quadratic expansion. Uniqueness of \(X\) on a compact space and local strict concavity imply all sites achieving the specified gap are within \(O_p(be)\) of \(X\), uniformly over policies.

## 4. Converse

Freeze an arbitrary policy's list and augment its transcript by at most \(\varepsilon T\) visits using the pilot and stable stencil of LIMIT §5 at fixed \(\varepsilon>0\). Let \(K\) be the number of distinct reports within \(\sqrt{bh}\) of this posterior maximizer \(w\). Other reports cannot succeed except with probability \(o(1)\), by (7) and the location bound. For fixed \(s>t\), (6)–(7) imply success requires, up to probability \(o(1)\), that \(Y\) in (5) lie in the union of \(K\) balls with centers \(B^{1/2}(x(z)-x(w))/b\) and radius \(\sqrt{2s}\,e\). This implication holds unconditionally before applying the tower property. Equations (4)–(5) bound success by
\[
 \mathbb E G_m\!\left((2s)^{m/2}\frac K L
          \frac{\sqrt{\det B}}{\sqrt{\det(S/b^2)}}\right)+o(1).
\]
Every counted report used an inner visit at distance \(o(h)\). LIMIT (2) thus gives
\[
 \sqrt{\det(S/b^2)}\ \ge\
 C^{m/2}(1+\varepsilon-K/T)^{-am}-o_p(1).
\]
For \(q=K/L\in[0,1]\) maximize \(q(1+\varepsilon-(L/T)q)^{am}\) pointwise. Taking the horizon limit and then \(\varepsilon\downarrow0,\ s\downarrow t\) gives (1) as an upper bound by continuity and boundedness. The same argument applies along sequences approaching the finite-horizon suprema. The unique maximizing fraction in the limit follows by differentiation, including the endpoint at \(\lambda=0\).

## 5. Attainment without a logarithmic density condition

Reserve \(K=\lfloor q_* L\rfloor\) visits, using the current ratio \(L/T\) if needed. Split the iid sites by index before learning, or use a random permutation if only a set is supplied. With the first half alone run the deterministic preliminary budgets and the high-accuracy stencil of LIMIT, taking \(n=T-K-o(T)\) stencil visits, \(n/T\to p=1-\lambda q_*>0\). Ignore the second half until the target centers have been chosen. The pre-placement posterior does not change on revealing that half. Use the successive limits of LIMIT §4, writing \(o_*(1)\) for a discrepancy vanishing in probability as \(T\to\infty\) followed by stencil error tending to zero. In the pilot chart \(x(u)=0\) the computed displacement \(\widehat\Delta\) and Hessian \(\widehat B\) satisfy
\[
 \widehat\Delta-x(w)=o_*(b),\qquad \widehat B-B=o_*(1),\qquad
 S/b_n^2=C I_m+o_*(1),\qquad b_n=n^{-a}.
\]
Hence in the feasible coordinates
\[
 \widehat y(z)=\widehat B^{1/2}(x(z)-\widehat\Delta)/b,\qquad
 \widehat\Gamma=C(b_n/b)^2\widehat B^{-1}
\]
the conditional law of \(\widehat y(X)\) is within \(o_*(1)\) in total variation of \(N(0,\widehat\Gamma)\). This follows from (5) by affine transformation and continuity of full-rank Gaussian laws. Only \(o_*(b)\) center precision is needed. Use arbitrary legal fallbacks on failed positivity or design checks.

Fix \(0<s<t\), and choose \(\delta>0\) with \(\sqrt{2s}+\delta<\sqrt{2t}\). Choose at most \(K\) ideal centers in a ball of large fixed radius \(R\) to cover nearly maximal Gaussian mass under \(N(0,\widehat\Gamma)\) with radius \(\sqrt{2s}\,e\). One measurable choice takes the first rational tuple within \(1/T\) of the supremum over such tuples. The tail cost tends to zero as \(R\to\infty\) by (4) and tightness. For each center \(y_j\), seek a second-half site within ambient distance \(h\) of \(u\) with \(\|\widehat y(z)-y_j\|\le\delta e\). Use the closest such site, omitting targets without one. Visit and report the distinct chosen sites. One site may serve many targets.

Conditional on the training data the target in projected coordinates is
\(\widehat\Delta+b\widehat B^{-1/2}y_j\), of norm \(o_p(h)\) uniformly since \(d=o(h)\) and \(R\) is fixed. On the good geometry and spectral events each acceptable set contains the inverse image of a projected ball of radius \(c_0\delta be\), entirely within the ambient restriction, with volume at least \(c_1(\delta be)^m\) by uniform chart bounds. Thus the conditional miss probability of each target is at most
\[
 \exp(-c_2\delta^m Nb^m/L)=o(1).
\]
The expected number missed divided by \(L\) vanishes on these events. Independence between target misses is unnecessary. Each omitted ideal ball has Gaussian mass at most a fixed multiple of \(e^m=1/L\) on the spectral truncation. The total lost mass is therefore \(o(1)\) in expectation after exhaustion of the truncations. This is the only microscopic availability requirement. Requiring every target to be matched would give an unnecessary logarithm.

If \(\widehat y(X)\) is in a retained ideal ball then the selected report lies at transformed distance at most \((\sqrt{2s}+\delta)e\). Equation (6) with \(\widehat B\) shows that this achieves the gap even against \(f(X)\), except with probability vanishing in the successive limits. Applying (4) to the ideal union, the resulting profile argument tends to
\[
 (2s)^{m/2}q_*\,\frac{\sqrt{\det A}}{C^{m/2}}p^{am}.
\]
Let the radius cutoff grow and \(s\uparrow t\) after the accuracy limits. This proves attainment as a limit of optimal values. Extra early visits in a full-list evaluation can only help.

The result concerns fixed positive \(t\) and success probability. It gives neither a sharp expected-gap constant nor an efficient algorithm for computing the optimal geometric profile. It uses the gradient and localization estimates of LIMIT and does not require its Poisson cell law.
