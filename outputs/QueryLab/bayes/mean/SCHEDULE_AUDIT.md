# Independent check of the common manifold schedule

**Verdict.** I found no broken implication in [ATLAS_AUDIT §§2–6](ATLAS_AUDIT.md), conditional on the stated fixed-design information bounds, pilot and Gaussian quantization theorem. One sequence per design order \(p=1,2\) attains the **upper bound** [PLACEMENT (1)](PLACEMENT.md) pointwise for each fixed smooth closed volume-one embedding with the specified prior, fixed \(2<\nu<3\), \(m\ge2\), independent uniform sites, fresh unit Gaussian noise with repeats allowed, \(T^\zeta\le L\le T\le N\), \(L/T\to\lambda\), and \(Nb^m/L\to\infty\). The policy need not know \(\zeta\) or the embedding. Distinct objectives can choose different lists. Section 6's cross-moment claim survives, including bounded normalized RMS for the mean-targeted rule when \(m\ge3\). No converse or computational guarantee is needed for these implications.

The first unsupported extrapolations would be a common transition horizon over arbitrary embeddings, or merely \(L\to\infty\). Uniform chart radii are only pointwise in the embedding. For a slowly growing list, the backup slot count can vanish, the shortest principal side may have no subdivision, and a probability polynomial in \(L^{-1}\) need not beat powers of \(\log T\). At the mismatch endpoint \(s=p+m/2\) the necessary strict exponential slack is gone. These are limits on the stated method.

## Simultaneous estimates and conditioning

Use \(U=\log T\), \(H=h_n\asymp T^{-1/(2\nu)}\), and \(d=b^\beta\). The learner should search for stencil sites out to \(2(1+\max_i|t_i|)H\) as in [LIMIT §2](../LIMIT.md). A radius fixed at \(8H\) regardless of stencil support would be inadequate. The cap is on the **norm of the inverse** of a full-rank quadratic minor. Use the original group fractions rounded to counts, then correct weights at actual nodes. The net and all this design data are functions of the training tuple alone. The independent random ordering of the cloud must lose its original ranks and permutation.

Here \(d/H\asymp T^{-[(\nu-1)\beta-1]/(2\nu)}\), \(b_n/d\asymp T^{-a(1-\beta)}\), and the projected offset error is at most \(d/(UH)\). Recentring at the fitted maximum adds \(O_p(d/H)\). With dimensionless perturbation \(\epsilon\), the minor changes by \(O(U\epsilon)\), the quadratic defect by \(O(U^2\epsilon)\), and the correcting weights by \(O(U^3\epsilon)\). Each count is eventually at least \(n/(2U)\). The fixed powers of \(U\) are harmless for every fixed \(\nu,\beta\) in the stated open ranges. In particular \(T^\kappa H^{\nu-2}\) vanishes polynomially. One can pick the analysis exponent \(\kappa\) below all three positive bounds in GEOMETRY §4 and ATLAS_AUDIT §4.

The extension in [SELECTION_AUDIT, final section](../SELECTION_AUDIT.md) controls growing supports. In [HEAT (3)](../HEAT.md) the metric defect on radius \(O(UH)\) contributes \(O(\delta+UH)\). Scaled derivatives of positive order add \(O(H\sqrt t)\) up to \(t=H^{-2}\). Interpolating the Gaussian quadratic form keeps the polynomial factors in \((v-w)/\sqrt t\) bounded by Gaussian decay. At \(t\le1\) the residual pairing costs at most \(O((1+U)^2)\) times the bound through one derivative each. At larger times two quadratic cancellations cost \(O(U^8)\) times the mixed third derivatives. The integrated errors are bounded by fixed powers of \(U\) times \(\delta+\omega_\nu(H)\), including at \(\nu=5/2\). These vanish. The small corrected-site and rounding errors vanish by the low-frequency cubic cancellation and the high-frequency linear bound. The precision lower bound uses only fixed compact tests, so no diagonal rate for that step is required.

Given a good training tuple, use fresh noise arrays at every potential anchor. In the auxiliary experiment for \(z\) take its stencil regardless of the pilot. The full hypothetical transcript contains the pilot and \(n+o(T)\) readings, agrees with reality on selection of \(z\), and yields the ordinary Gaussian posterior by sequential likelihood. The posterior lower trace applies when conditioning the risk identity on the **observable** \(\widehat g_z\). Summing the resulting excess \(o(1)\) on \(|\widehat g_z|\le Bd\) over the net costs a bounded factor for each fixed \(B\). The complement can be exhausted since the maximum error over the net is \(O_p(b_n\sqrt{\log T})=o_p(d)\) and \(g_u=O_p(d)\). Together with the recentered deterministic kernel comparison, this preserves the qualitative conditional TV comparison of [DENSE §3](../tolerance/DENSE.md). The pre-reserve good event need not be observable. Drop its indicator before the clipped conditional upper bound.

## Marked gradient integral

At a fixed candidate let \(P_z\) be the normalized posterior covariance for just its stencil and \(V_z=\operatorname{Cov}(e_z)\) the normalized actual linear error covariance. Conditional on the training tuple,
\[
 P_z\preceq V_z,\qquad
 m^2\le\operatorname{tr}P_z\operatorname{tr}P_z^{-1},\qquad
 \operatorname{tr}P_z^{-1}\le m/C+o(1),\quad
 \operatorname{tr}V_z\le mC+o(1).
\]
Both matrices converge uniformly to \(CI\) by equality in the trace inequality and vanishing nonnegative trace difference. A trace upper bound by itself would lose a factor \(m\) in the exponent.

Choose \(c<c'<1/2\) and replace the good-event mark by a constant times \(\exp(c'|e_u|^2/C_T)\) using the deterministic Newton remainder. After summing over candidates keep only \(\|X-z\|\le6d\). In an enlarged fixed chart write \(G=\nabla F(v)\), \(B=D^2F(v)\). Pair the mark with
\[
 \mathbf 1_{\{\|x(v)-z\|<7d\}}K_\epsilon(G)|\det B|^{1-\tau}\,dv .
\]
For every path with nondegenerate X the local inverse of the gradient near X supplies the desired factor \(|\det B(X)|^{-\tau}\), comparable to \((\det A)^{-\tau}\). The mark does not move with \(v\). Positivity and Fatou give the needed upper bound from the marked integral. At fixed \(v,z\) and \(|G|\le1\), the Gaussian regression mean of \(e_z\) is bounded and its covariance is at most \(V_z\). For \(0\le\tau\le1\), Hölder with exponent just above one on the exponential suffices, including \(\tau=1\).

For \(1<\tau<2\), the prior component of \(e_z\) has uniformly bounded Cameron–Martin dual norm by \(V_z\). On each fixed smooth test its action is \(O(\operatorname{poly}(U)H^{3-\nu})\) by exact quadratic cancellation. Approximation by finite smooth nets of the compact set of first and second derivative representers gives vanishing cross-covariances with \((G,B)\) uniformly. Thus the conditional law of \(B\) given \((G,e_z)\) has covariance between fixed positive bounds. Its translated Gaussian density integrates \(|\det B|^{-(\tau-1)}\) uniformly in the translation. In each diagonal entry split the integral at unit distance from the unique affine root and factor out the complementary minor to the same power. Integrate the remaining entries of the row against Gaussian bounds and repeat. Exceptional zero complementary minors have Lebesgue measure zero. This leaves the exponential moment conditional only on \(G\), finite uniformly for \(c'<1/2\) because \(V_z/C_T\to I\). The bounded gradient density and chart volume give \(O(d^m)\) per anchor, canceling the net cardinality. This calculation never assigns a Gaussian law to a selected error.

## Anisotropic list and exceptional events

Rotate to principal axes and divide all lengths by \(a_\Gamma=(\det\widehat\Gamma)^{1/(2m)}\). The normalized law is \(DZ\) with \(\det D=1\), \(a_- = \min_i D_{ii}\gtrsim U^{-1/2}T^{-\kappa/2}\). The normalized additive tolerance \(O(U^p L^{-2p-2})\) is \(o(k^{-1-2p/m})\) for \(k\asymp L\). The proof grids have \(a_-(k/U)^{1/m}\to\infty\) and give normalized distortion \(O(k^{-2p/m})\), since the Gaussian tail beyond \(U\) absorbs polynomial axes and \(k\le T\).

The core rectangle has fixed positive mass, fixed volume, and normalized density bounded above. A constant fraction of its mass must therefore lie within \(R_0 k^{-1/m}\) of at least \(c k\) centers. Its enlargement by \((R_0+R_1)k^{-1/m}\) has bounded volume for any fixed radii since \(k^{-1/m}=o(a_-)\). Packing leaves a positive fraction with a neighbor at distance at most \(R_1 k^{-1/m}\). Averaging the cost over their disjoint Voronoi cells yields one deletion of cost \(O(k^{-1-2p/m})\).

Inserting \(y=Dz\) after deletion saves at least the gain before deletion, bounded below on a ball of radius \(\min(d_y/4,a_-)\) by a constant times
\(d_y^{2p}\min(d_y,a_-)^m e^{-(|z|+1)^2/2}\). The normalized Gaussian density on that ball has precisely the required lower bound, as \(\|D^{-1}\|=1/a_-\). If \(d_y\ge a_-\) and \(|z|\le\sqrt{\zeta\log T}/4\), the ratio to the deletion budget diverges with exponent at least
\((m+2p)(\zeta/m-\kappa/2)-\zeta/32-o(1)>0\).
Thus (B) follows, uniformly in the axes.

At order \(s\), the resulting exponential coefficient is \(s/(m+2p)\), strictly below \(1/2\) in the proposed range. The marked integral permits a larger coefficient and determinant power \(s/m<2\). This yields uniform integrability on the retained event. Its complement is polynomially small. The witness displacement divided by \(h_n\) is bounded by a constant times
\[
 T^{\kappa-(\nu-2)/(2\nu)-\zeta/m+\zeta/[32(m+2p)]+o(1)}=o(1).
\]
Only one pre-reserve witness needs snapping, and \(N^{-1/m}/r\to0\) suffices even arbitrarily slowly. For the backup take \(q>s\) close. In [PLACEMENT (12)](PLACEMENT.md) the \(j\)-th term to power \(q\) costs at most logarithms times
\(L^{-2q(1/j-1/m)}v_0^{-(q-jt)}\) with \(t\le q/j,\ t<2\). For \(s=2j,\ j<m\), the strict gain in \(L\) pays for moving \(q\) above \(s\). For \(j=m\), \(q/m<2\) suffices. The remaining cases are exactly the strict inequalities in (C). Hölder against a polynomially small probability beats the logarithms. This justifies the clipped main comparison and all claimed cross-moment upper bounds.

## A slightly larger sufficient cross-moment range

There is a strengthening of (C) at no policy cost. Keep \(1\le s<\min(2m,p+m/2)\) and require for \(1\le j<m\)
\[
 2s\zeta(1/j-1/m)>\frac{\nu-2}{2\nu}D_j(s),\qquad
 D_j(x)=\sum_{i=1}^j(x/j-i-1)_+ .
\]
Indeed the gradient integral at X, without the exponential mark and restricted to negative definite Hessians, bounds expectations of nonnegative continuous functions of the ordered curvature eigenvalues by integration against
\[
 C e^{-c\sum_i\lambda_i^2}\prod_i\lambda_i
   \prod_{i<l}(\lambda_l-\lambda_i)\,d\lambda,
 \qquad 0<\lambda_1<\cdots<\lambda_m .
\]
In a fixed chart with metric \(g(v)\), evaluate the test function on the eigenvalues of \(Q(v)=g(v)^{-1/2}(-D^2F(v))g(v)^{-1/2}\) wherever this matrix is positive definite. At X they agree with the eigenvalues of \(A\), since the gradient vanishes. The gradient Jacobian \(|\det D^2F(v)|=\det g(v)\det Q(v)\) gives the first product. Congruence has a uniformly bounded inverse Jacobian on these boxes, so the conditional Gaussian density bound for bounded gradients is still \(C e^{-c\|Q\|^2}\). The second product follows by writing \(Q=O\operatorname{diag}(\lambda)O^\top\). In the eigenframe the differential has diagonal entries \(d\lambda_i\) and off-diagonal entries \((\lambda_l-\lambda_i)(O^\top dO)_{il}\). Orthogonal frames have finite volume and repeated eigenvalues form a null set.

Bound each difference by \(\lambda_l\) and enlarge to the positive orthant. For \(0<v<1\),
\[
 E\prod_{i=1}^j(v+\lambda_i(A))^{-q/j}
 \le C_q\prod_{i=1}^j\int_0^\infty
     x^i(v+x)^{-q/j}e^{-cx^2}\,dx
 \le C'_q(1+|\log v|)^j v^{-D_j(q)} .
\]
Splitting at \(v\) and 1 gives the last inequality, including the logarithmic cases. Apply this to (12) with \(v=v_0\), then choose \(q>s\) by continuity and use the same exceptional-event estimate. Since \(D_j(s)\le(s-2j)_+\), this recovers (C). For example \(m=10,\nu=5/2,p=2,s=6,\zeta=1/25\) passes this test. The old \(j=2\) requirement was \(\zeta>1/24\), whereas the new binding \(j=1\) requirement is \(\zeta>1/27\). These are sufficient conditions only.
