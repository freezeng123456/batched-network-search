# Gaussian cell ranking on an unknown embedded manifold

## Result and information required by the rule

Let \(\mathcal M\subset\mathbb R^D\) be a **fixed** smooth compact embedded manifold without boundary, with induced volume one and known dimension \(m\ge2\). Let \(U_1,\ldots,U_N\) be iid uniform in this volume and independent of an anchor \(X\in\mathcal M\). Assume
\[
 b\downarrow0,\qquad n=Nb^m\longrightarrow\infty,\qquad r=N^{-1/m}.
\]
Take \(a=a_N\downarrow0\) with \(b/a\to0\), for example \(a=\sqrt b\). All centers, tangent estimates, matrices and list sizes below may use the same cloud and further data. The ambient center \(v\) satisfies \(|v-X|=O_P(b)\). Let \(V\) have orthonormal columns estimating the tangent space in the sense
\[
 \|VV^\top-P_{T_X\mathcal M}\|=o_P(1).
\]
The symmetric metric \(M\) and normalized covariance \(\Sigma\) are positive definite in these coordinates. Their norms and inverse norms are tight. The Gaussian covariance is \(b^2\Sigma\).

**Rule.** Retain sites with \(|U_i-v|\le a\). Project each retained site to \(V^\top(U_i-v)\), and give it the probability \(q_i\) of winning the nearest-site comparison in metric \(M\) for a draw from \(N(0,b^2\Sigma)\). Give excluded sites mass zero. Rank all indices by decreasing mass. Resolve ties by index throughout and use index one as the sole winner if the retained set is empty. The ambient cutoff prevents distant sheets of the manifold from competing after projection.

For any probability vector \(p\), write \(P_K(p)\) for its largest \(K\) entries summed, and \(G_p(t)=n^{-1}\sum_i(np_i-t)_+\). With \(F_m,H_m\) from [the flat torus law](POISSON.md), we have
\[
 E\left[\sup_{t\ge0}|G_q(t)-F_m(t\sqrt{\det\Sigma})|
  +\max_{0\le K\le N}\left|P_K(q)-H_m\!\left(\frac K{n\sqrt{\det\Sigma}}\right)\right|\right]\to0. \tag{1}
\]
The conclusion holds with the supremum over all choices **inside** the expectation for fixed bounds on \(|v-X|/b\), matrix norms and inverse norms and any deterministic vanishing bound on the tangent error. It holds uniformly in the fixed location of the independent anchor, without taking a supremum over anchor locations after seeing the cloud.

There is also a stronger comparison with the actual Gaussian masses in a true chart. Let \(w\in\mathcal M\) satisfy \(|w-X|=O_P(b)\). For analysis, align an orthonormal frame \(E_w\) at \(w\) to \(V\) by taking the isometric polar factor of \(P_{T_w\mathcal M}V\), so \(\|E_w-V\|=o_P(1)\). Let \(p_i\) be the masses for sites within ambient distance \(a\) of \(w\) in normal coordinates \(E_w^\top\log_w U_i\), with Gaussian \(N(0,b^2\Sigma_0)\) and metric \(M_0\) in this frame. The same result holds in any uniformly smooth chart centered at \(w\) with this orthonormal differential. If
\[
 |V^\top(v-w)|=o_P(b),\qquad
 \|M-M_0\|+\|\Sigma-\Sigma_0\|=o_P(1),                              \tag{2}
\]
then
\[
 E\sum_i |q_i-p_i|\to0.                                               \tag{3}
\]
Thus a common center works, as does a fitted projected center at accuracy \(o_P(b)\). No coordinate, center or tangent estimate has to be accurate to \(o_P(r)\). Equation (1) alone needs no comparison center. Equations (2)–(3) concern the **same site indices**, a stronger requirement than convergence of the ranked sums.

## Reduction to a fixed flat reference

Condition on \(X\) alone. Choose a measurable orthonormal frame \(E_X\) at \(X\). There are uniformly smooth volume coordinates \(Y_X(y)\) on a fixed small cube \(Q\) centered at zero in the principal unit cube with
\[
 Y_X(0)=X,\quad DY_X(0)=E_X,\quad d\operatorname{vol}(Y_X(y))=dy .
\]
Indeed write the manifold locally as \(X+E_Xu+g_X(u)\) with \(g_X\) normal to the tangent at \(X\), \(g_X(0)=Dg_X(0)=0\). Its volume density \(J_X(u)=\sqrt{\det(I+Dg_X(u)^\top Dg_X(u))}\) equals one at zero. Keep the first \(m-1\) coordinates and replace the last by \(\int_0^{u_m}J_X(u_1,\ldots,u_{m-1},s)\,ds\). This change has Jacobian \(J_X\) and derivative identity at zero. The inverse followed by the graph gives \(Y_X\). The inverse function theorem in finitely many enlarged patches and compactness give common radii, derivative bounds, local bi-Lipschitz bounds and an ambient neighborhood of \(X\) inside the patch. Frames may be chosen patchwise. Shrink \(Q\) if needed.

For \(U_i\in Y_X(Q)\) put \(y_i=Y_X^{-1}(U_i)\). Otherwise draw an auxiliary independent uniform \(y_i\) on \(\mathbb T^m\setminus Q\). These \(y_i\) are exactly iid uniform on the torus conditional on \(X\). The auxiliary variables are used only in the proof. This avoids an approximation to the joint law of many local sites.

Consider maps \(C(y)\in\mathbb R^m\) from these volume coordinates into comparison coordinates. Both examples are of this type,
\[
 C_v(y)=V^\top(Y_X(y)-v),\qquad C_w(y)=E_w^\top\log_w Y_X(y).
\]
In a general version, allow any set of retained nuclei containing all \(|y_i|\le c_1a\) and contained in \(|y_i|\le c_2a\) for fixed \(0<c_1<c_2\), all in \(Q\). Both ambient cutoffs satisfy this for large \(N\) on bounded center events. For a \(C^1\) map on the convex ball of radius \(c_2a\), assume
\[
 C(y)=c+Ly+e(y),\quad |c|\le B b,\quad
 \|L\|+\|L^{-1}\|\le B,\qquad e(0)=0,\quad \sup\|De\|\le\eta_N\to0.  \tag{4}
\]
Take \(L=DC(0)\) in our examples. Uniform smoothness gives \(\eta_N=O(a)\), and the singular values of \(L\) tend uniformly to one under the stated bounds. The normal charts have these uniform estimates by smoothness near the compact diagonal.

Let \(p(C,\Sigma,M)\) be the resulting Gaussian masses and define the pulled-back parameters
\[
 h=-L^{-1}c/b,\qquad S=L^{-1}\Sigma L^{-\top},\qquad D_0=L^\top M L .
\]
Use \(p^*(h,S,D_0)\) for the flat periodic cell masses at anchor zero on the coupled torus, with center \(bh\), covariance \(b^2 S\), metric \(D_0\). We prove
\[
 E^*\sup\|p(C,\Sigma,M)-p^*(h,S,D_0)\|_1\to0.                       \tag{5}
\]
The supremum allows all maps and retained sets above with fixed bounds and all \(\Sigma,M\) with eigenvalues in a fixed positive compact interval. Outer expectation permits arbitrary families of maps. The bounds below are measurable and simultaneous.

## Changing Gaussian coordinates before comparing winners

Write \(Y\sim N(bh,b^2 S)\) in the reference space, before wrapping. For fixed \(A\), restrict to \(|Y|\le Ab\), eventually inside the ball in (4). The omitted probability is uniformly at most \(\tau(A)\to0\). On that ball \(C\) is injective by the lower singular value of \(L\) and the Lipschitz bound on \(e\). In scaled coordinates \(z=y/b\),
\[
 C(bz)/b=c/b+Lz+e(bz)/b,\quad
 |e(bz)|/b\le A\eta_N,\quad \|DC(bz)-L\|\le\eta_N.
\]
If \(\phi_\Sigma\) is the centered normal density with covariance \(\Sigma\), the density of \(Y/b\) is \(\phi_\Sigma(c/b+Lz)|\det L|\). It differs on \(|z|\le A\) by at most \(C_A\eta_N\) from \(\phi_\Sigma(C(bz)/b)|\det DC(bz)|\). By change of variables the image under \(C\) of the restricted reference Gaussian and the desired full Gaussian share mass at least \(1-\tau(A)-C'_A\eta_N\). It remains to compare winners at **paired points** \(y,C(y)\) with nuclei \(y_i,C(y_i)\). Translating only the nuclei could move the winner by many mesh widths.

Fix \(R\ge1\). At \(|y|\le Ab\) with a reference point within \(Rr\), this point is retained for large \(N\), since \(r/b\to0\) and \(b/a\to0\). Uniform bi-Lipschitz and eigenvalue bounds put both winners within \(\rho=C_0Rr\) of \(y\) in reference coordinates, with \(C_0\) fixed. All such points are retained, the periodic lifts are the local ones, and auxiliary sites cannot win. If there is no such nearby point, charge the Gaussian density envelope
\[
 E_b(y)=C b^{-m}\exp[-c'(|y|/b-B')_+^2]
\]
on the principal cube. This dominates every reference density before wrapping. By the iid void probability the expected integral charged is at most \(C e^{-c'R^m}\), since \(\int E_b\) is uniformly bounded.

Suppose \(u,v'\) are distinct winners at \(y,C(y)\), respectively, in reference coordinates. Put \(s=(u+v')/2\), \(d=v'-u\). The two comparisons have opposite weak signs,
\[
 (y-s)^\top D_0d,\qquad
 \left(C(y)-\tfrac12(C(u)+C(v'))\right)^\top M(C(v')-C(u)).
\]
Their difference in absolute value is at most \(C\eta_N\rho |d|\). Indeed the first factor of the second comparison differs from \(L(y-s)\) by at most \(\eta_N\rho\), and the last factor differs from \(Ld\) by at most \(\eta_N|d|\). This last factor is crucial for nearly coincident nuclei. Since \(|D_0d|\ge c'|d|\), the possible switching points form a subset of a slab through \(s\) of half-width \(C\eta_N\rho\), intersected with \(B(u,\rho)\). Its volume is at most \(C\eta_N\rho^m\).

For each choice of parameters bound the integral over the slab **before** taking the supremum. For every choice the total charge for these switches is bounded by
\[
 C\eta_N\rho^m\sum_{i\ne j} E_b^*(y_i)
       \mathbf 1\{|y_i-y_j|_{\mathbb T}\le2\rho\},\qquad
 E_b^*(u)=\sup_{|y-u|_{\mathbb T}\le\rho}E_b(y).
\]
The integral of \(E_b^*\) is bounded uniformly once \(\rho/b\le1\), by enlarging \(B'\) by one and using torus distance to zero. Independence bounds the expectation by \(C\eta_N N^2\rho^{2m}\le C'\eta_N R^{2m}\). No random orientation of the slab enters this bound. The vector \(\ell^1\) distance is at most twice the lost common mass plus twice the switching probability. First let \(N\to\infty\) for fixed \(A,R\), then increase \(A,R\). This proves (5), with no relation required between \(\eta_N\) and \(r/b\).

## Uniform law and agreement of the two rankings

The flat result [including its metric stability estimate](POISSON.md) applies to the reference parameters in compact sets. Both \(G_p(t)\) and \(P_K(p)\) are 1-Lipschitz in \(p\) under \(\ell^1\), simultaneously for all \(t,K\). Consequently (5) gives the same uniform law as (1) for a general chart satisfying (4), with
\[
 \sqrt{\det S}=\frac{\sqrt{\det\Sigma}}{|\det L|}
\]
in place of \(\sqrt{\det\Sigma}\). For the two orthonormal chart constructions, \(|\det L|=1+o(1)\) on the specified sets. This substitution is uniform over all thresholds and list sizes, since \(F_m,H_m\) are continuous with finite limits at zero and infinity. Equivalently, the exact identity \(P_K(p)=\inf_{t\ge0}\{G_p(t)+(K/n)t\}\) suffices after the threshold law. Truncation gives the tight-parameter version.

For (3), at \(y_w=Y_X^{-1}(w)=O_P(b)\), the derivatives of \(C_v,C_w\) differ by \((V-E_w)^\top DY_X(y_w)=o_P(1)\). Their values there differ by \(V^\top(w-v)=o_P(b)\). Uniform second derivative bounds imply \(L_v-L_w=o_P(1)\) and \(c_v-c_w=o_P(b)\) at zero. Thus (2) gives \(o_P(1)\) discrepancies in all three pulled-back parameters. The Gaussian density bound and metric stability in the flat proof imply \(o_{L^1}(1)\) distance of the two reference vectors. Applying (5) twice proves (3). The argument is uniform with fixed compact bounds and deterministic vanishing tolerances in (2). Boundedness by two handles exceptional events.

For any size \(K\), the loss in \(p\)-mass from ranking by \(q\) is at most \(\|p-q\|_1\), by applying the total variation bound to an optimal set and the selected set. This controls ties and arbitrary data-dependent \(K\). It does not imply equality of the ordered lists. In fact merely giving both centers \(O_P(b)\) accuracy about \(X\) cannot imply (3). For example, take \(w=X\), \(V=E_X\), \(v=X+bE_Xe_1\) with both normalized covariances and metrics identity. By (5) this compares reference Gaussians with means zero and \(b e_1\). The mass of indices with positive first reference coordinate tends to \(1/2\) versus \(\Phi(1)\). For a Gaussian point in a fixed scaled ball the nearest-site error divided by \(b\) vanishes by the same void bound, and the separating hyperplane has zero Gaussian mass.

## Feasibility from cloud coordinates

A tangent estimate can be made from the very sites used for ranking. Among retained \(m\)-tuples maximize the least singular value of the \(D\times m\) matrix with columns \(U_{i_j}-v\). Use an orthonormal basis of its column span for \(V\), resolving ties deterministically and falling back to a fixed frame in case of rank failure.

To verify this uniformly on \(|v-X|\le Bb\), fix small \(\epsilon>0\). Conditional on \(X\), each coordinate ball of radius \(\epsilon a\) about \((a/3)e_j\) in the volume chart contains a site except with probability at most \(e^{-cNa^m}\). These sites are retained simultaneously for all such centers, for large \(N\). Their matrix equals \((a/3)E_X\) up to operator error \(O_m(\epsilon a+a^2+Bb)\), so the selected least singular value is at least \(c'a\) with probability tending to one. Every retained column has normal part \(O(a^2+Bb)\) at \(X\), by the graph expansion. Expressing unit vectors of the selected span in its column basis gives tangent projector error \(O(a+Bb/a)\). The same proof permits a patch and tangent selected around a coarser pilot \(v_0\) with \(|v_0-X|=o_P(a)\), replacing \(Bb\) by \(|v_0-X|\) in these bounds. In that case projected sites may be centered by subtracting a fitted coordinate \(d\) from \(V^\top(U_i-v_0)\). The needed conditions are \(V^\top(X-v_0)-d=O_P(b)\) for (1) and \(V^\top(w-v_0)-d=o_P(b)\) for (3). These are exactly (4) and the value comparison at \(y_w\). A preliminary point on the manifold at the fitted coordinate is unnecessary.

The rule uses only ambient coordinates, \(m,b\), a center or projected displacement, and fitted covariance and metric in the chosen frame. Consistency of those statistical inputs is a separate requirement. If exact Gaussian integration over the polyhedral cells is inconvenient, estimate their probabilities using \(J\) independent simulated Gaussian draws. With \(d_N\) retained sites, the conditional expected \(\ell^1\) error is at most \(\sqrt{d_N/J}\) by multinomial variances and Cauchy–Schwarz. Taking \(J\ge\max(1,d_N)\lceil\log(2+N)\rceil\) suffices for all list sizes simultaneously. In fact any deterministic \(J/n\to\infty\) suffices. On compact parameter bounds consider the proof-only subset \(B_A=\{i:|U_i-X|\le C(A+1)b\}\). Its expected size is \(O_A(n)\). If there is one site within \(b\) of \(X\), every simulated point of norm at most \(Ab\) has its winner in \(B_A\) by the bi-Lipschitz bounds, increasing \(C\) according to the compact bounds. This uses the value of the comparison map at zero, so it also works with the coarser pilot. The probability of no such site is at most \(e^{-cn}\). The expected estimation error on \(B_A\) is bounded by \(\sqrt{E|B_A|/J}\) by conditioning on the cloud, anchor and fit before independent simulation. Outside \(B_A\) it is at most twice the expected omitted mass, controlled by the Gaussian tail beyond \(Ab\), the void probability and the probability of bad parameter bounds. Take the limits in that order and exhaust the compact bounds.

These calculations require no function readings. There is no runtime bound here. In a visited-list experiment one must still budget for visiting the selected indices.

## When these masses approximate the posterior of the winning index

For clarity, suppose \(f\) has a fixed law on \(C^2(\mathcal M)\), independent of the cloud, with almost surely unique maximum \(X\) and negative definite Hessian there. Let \(\mathcal D\) include the cloud and all conditioned data, with conditional Gaussian residual \(R=f-\mu\), \(\mu=E(f\mid\mathcal D)\), and \(\|R\|_{C^2}=o_P(1)\) in a fixed finite atlas. These assumptions apply to a Gaussian prior and adaptive readings with fresh independent Gaussian noise when contraction holds. The likelihood given cloud and coins uses the product of observation densities at the locations determined by the earlier readings. Conditioning only on a selected design would not justify this step.

Take \(w=\arg\max\mu\), \(M_0=-\nabla^2\mu(w)\), \(S_w=\operatorname{Cov}(\nabla R(w)\mid\mathcal D)\) in the orthonormal frame at \(w\). Suppose \(S_w/b^2\) and its inverse are tight, with positive definiteness except on events of vanishing probability. Use
\[
 b^2\Sigma_0=M_0^{-1}S_w M_0^{-1}.
\]
Use measurable conventions on exceptional fitted geometries. For \(I=\arg\max_i f(U_i)\), the oracle true-chart masses above satisfy
\[
 E\sum_i|\Pr(I=i\mid\mathcal D)-p_i|\to0.                          \tag{6}
\]
Here \(w\), the chart, and its gate are fixed given the data. A frame measurable in \(w\) alone suffices, since a common orthogonal change of all coordinates and matrices preserves the mass vector. For a projected implementation satisfying (2), (3) transfers (6) to \(q\). Both the optimal conditional success and the success of this ranking, if chosen using the data and independent simulation, are
\[
 H_m\!\left(\frac{K\det M_0}{N\sqrt{\det S_w}}\right)+o_{L^1}(1)
\]
uniformly in \(K\), with absolute error. For a simulated rule, condition also on its independent simulation coins.

Here are the local arguments for (6).

1. **Maximizer in the true chart.** The regression proof in [the flat posterior result](POSTERIOR_M.md) works in normal coordinates at the data-measurable \(w\). More explicitly, uniqueness, nondegeneracy and contraction give \(w\to X\) in probability, tight \(M_0,M_0^{-1}\) and convergence of the fitted Hessian to the true one in continuous local frames. Uniform \(C^2\) control in normal charts follows from smooth chart transitions on compact neighborhoods. With \(B=S_w^{1/2}\), regress on \(Z=B^{-1}\nabla R(w)\), writing \(R=H+\sum_j g_j Z_j\), where \(g_j=E[RZ_j\mid\mathcal D]\). Conditional on the data, \(Z\) is standard Gaussian independent of \(H\), \(\nabla H(w)=0\), and \(Q(w)=[\nabla g_j(w)]_j=B\). Vanishing conditional tails of \(\|R\|_{C^2}\) in probability force all pointwise conditional standard deviations through order two to vanish uniformly by Gaussianity. Cauchy–Schwarz then gives \(\max_j\|g_j\|_{C^2}+\|H\|_{C^2}=o_P(1)\).

   For \(|z|\le L_*\) fixed, \(\mu+H+\sum_j g_jz_j\) is uniformly \(C^2\)-close to \(f\). With probability tending to one its maximizer has coordinates \(y(z)\) in a common strictly concave ball at \(w\), with \(y(0)=0\). This follows by bounding the true path's curvature below near its maximum and using its positive gap outside that neighborhood, first on events of arbitrarily high probability. Strong concavity gives \(\sup_z|y(z)|=O_P(b)\), whence \(|w-X|=O_P(b)\) by taking \(z=Z\) and controlling its tail. Implicit differentiation gives \(Dy(z)=A_z^{-1}Q(y(z))\) where \(A_z\) is the negative coordinate Hessian at the maximum. Uniformly on this ball, \(A_z-M_0=o_P(1)\) by continuity of the fixed path Hessian and smooth transitions, while \(Q(y(z))-B=o_P(b)\) by the small second derivatives of the regression functions. Thus \(U(z)=B^{-1}M_0y(z)\) has \(U(0)=0\), \(DU=I+o_P(1)\) uniformly. On the event of unique nondegenerate maxima in the chart, \(y(0)=0\) and derivative error below \(1/2\), which can be defined using only \((\mathcal D,H)\), integration on segments gives injectivity. Conditional change of variables gives common mass at least
   \[
   \int_{|z|<L_*}\min\{\phi_m(z),\phi_m(U(z))|\det DU(z)|\}\,dz
       =\Pr(|Z|<L_*)+o_P(1).
   \]
   Map both measures by \(M_0^{-1}B\), mix over \(H\), then let \(L_*\to\infty\). The conditional law of the coordinates of \(X\), with arbitrary fallback off the chart, is within \(o_{L^1}(1)\) total variation of \(N(0,b^2\Sigma_0)\).

2. **Actual site winner.** Condition only on \(f\) for the order statistics. In the volume chart at \(X\) let \(A=-\nabla^2(f\circ Y_X)(0)\succ0\). For sufficiently small \(t\), the per-site probability of \(|A^{1/2}y_i|\le t\) in this chart is exactly \(\kappa_m t^m/\sqrt{\det A}\). The two smallest such distances \(D_1,D_2\) are \(O_P(r)\), and for fixed \(0<u<1\), \(\Pr(D_1/D_2\ge u\mid f)\to1-u^m\) by conditioning on \(D_2\). Taylor expansion makes the true doubled loss equal to \(y_i^\top Ay_i\) up to arbitrarily small relative error in a sufficiently small neighborhood. The fixed positive exterior loss gap excludes all other points with high probability.

   The gate at \(w\) contains the nearest two with probability tending to one. Uniformly over retained indices, the squared \(M_0\)-distance from \(C_w(0)\) to \(C_w(y_i)\) differs from \(y_i^\top Ay_i\) by \(o_P(1)|y_i|^2\). Indeed \(L_w^\top M_0 L_w=A+o_P(1)\) by contraction, \(w\to X\), smooth coordinate transitions and stationarity at the limiting maximum. The remainder follows from (4) on the shrinking gate. Tightness of \(A^{-1}\) turns this into relative error. For any fixed \(0<\epsilon<1\), if both comparisons have relative error at most \(\epsilon\), the ratio \(D_1/D_2<\sqrt{(1-\epsilon)/(1+\epsilon)}\) forces the same winner. Integrate the conditional ratio bound over \(f\), use a union bound for the data-dependent errors and then let \(\epsilon\downarrow0\). The mismatch probability vanishes. This step uses no independence conditional on the fitted center.

3. Given \(\mathcal D\), the true-chart winner map is fixed. Applying it contracts the total variation in step 1. The expected conditional mismatch from step 2 is its unconditional probability. This proves (6).

The result is pointwise in the fixed embedding and law. It does not establish posterior contraction, the sharp covariance achievable with a query budget, or recovery of an unavailable oracle center from the cloud alone.
