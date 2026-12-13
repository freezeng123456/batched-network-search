# Independent leaf referee report

## Verdict

For each fixed finite positive-length Kirchhoff graph with at least one leaf and each fixed \(2<\nu<3\), I could not break either leaf proof. Here \(\alpha=\nu-2\), \(p=2\alpha\) and \(x\) is arclength along the incident edge from the leaf. The claims concern the full centered Gaussian law with covariance \((I+L)^{-\nu-1/2}\), \(L\) the **nonnegative** Kirchhoff Laplacian, and conditioning by Gaussian regression. The claimed bounds on \(w\) survive. The first-design conclusion uses the separate optimality theorem in DESIGN.md, which I did not re-referee.

In fact the lower power admits a strict improvement. Some \(0<\beta\le\gamma<\alpha\) give
\[
  c x^{\gamma-1}\le w(x)\le C x^{\beta-1}.
\]
A proof follows the checks. No claim of a sharp exponent, leading constant, or uniformity in \(\nu\) follows.

## Checks on leaf_weight.md and LEAF_DESIGN.md

1. **Kernel and Fourier cutoff.** In the Neumann series the coefficient discrepancy is \(O(n^{-3-p})\), hence still summable after two derivatives. The Gamma integral is absolutely interchangeable with the series since \(p>0\). Removing the pole leaves a smooth integrand near \((0,0)\), and extending the subtracted difference to infinity has smooth error since \(p<2\). The two independent uniform averages give exactly the stated \(L(s,t)\). On the graph take the even symbol \(m(k)=k^4(1+k^2)^{-\nu-1/2}\). For any \(j\), derivatives of order \(N>j-p\) of \(k^jm(k)\) are integrable, with no singularity at zero. Distributional integration by parts bounds \(\partial_t^j\widehat m(t)\) by \(C_{j,N}|t|^{-N}\) off zero, so the transform cut away from zero is Schwartz. The transform *at* zero need only be continuous because \(m\in L^1\). Pair the compactly supported near-time part against the bounded scalar wave matrix elements of two smooth data supported in the short edge segment. Even reflection at the leaf gives equality before signals can reach the opposite endpoint. This bypasses multiplication of an arbitrary distribution by a nonsmooth cutoff transform. The original multiplier gives a continuous kernel by absolute summation, and the frequency residual gives a smooth, even kernel by rapid decay, graph eigenvalue counting and the exact leaf cosines. Thus equality as tested kernels suffices pointwise, and averaging against both coordinates preserves evenness and smoothness of the residual. The final remainder including the interval coefficient discrepancy is only required to be even \(C^2\).

2. **Signs, axes and projection.** For \(0<s<t\), the \(j=1\) binomial coefficient in \(L\) is \(p/6\), and the \(j\ge2\) coefficients have the sign of \(1-p\), vanishing at \(p=1\). Each term in \(-L_{st}/(s t^{p-3})\) has the sign of its coefficient. When \(p>1\) its minimum occurs in the diagonal limit, equal to \(2^{p-1}(2-p)/(p+2)>0\). Rectangular integration extending to the axes is justified by first cutting off both axes at positive distances, then taking monotone limits of the nonnegative integrand and using continuity of \(L\). In particular \(G(s,t)\) is **strictly** increasing in either positive variable, and \(G(s,t)\le s^p/(p+1)\) for \(s\le t\), by monotonicity of \(L\). For the latter monotonicity, the derivative in \(u>0\) of the average of \(|u-tV|^p\) is \(((u+t)^p-|u-t|^p)/(2t)>0\). The diagonal derivative in either variable of \(L\) is positive by homogeneity.

   With the two signs inserted, the singular rectangle has positive measure and positive integrand except at zero-width limits. Its order is \(m^p d_s d_t\) for \(m=\min(m_s,m_t)\). For the lower bound, restrict both intervals to upper halves if \(M=\max(m_s,m_t)\le4m\), otherwise restrict the larger one to \([m,2m]\). For the upper bound use \(G(m,M)\) for two long intervals, and integrate over the other coordinate first when one interval is short, using \(L_s(u,0)\lesssim u^{p-1}\) on that short interval. For two short intervals the mixed derivative is bounded by \(C x^{p-2}\). The smooth error is \(O(m^2d_sd_t)\), since the larger \(d\) exceeds \(3/4\) in the separated case, and the smaller-coordinate first derivative vanishes on its axis. Projection subtracts a nonnegative term \(O(m^pM^pd_sd_t)\), since \(-\operatorname{sgn}(s-x)\operatorname{Cov}(D_s-D_x,D_x)\asymp m_s^p d_s\) by homogeneity and the positive diagonal derivative. The denominator \(\operatorname{Var}D_x\) stays bounded below by the quadratic leaf test in graph_jets.md. These error terms are absorbed by shrinking the initial segment. The formula at \(s=x\) is the continuous limit \(xPD'_x\).

3. **Local and far events.** The sign of \(Y\) imposes increase to \(x\) and decrease thereafter under the slope-conditioned law. For \(x\le y\le b_0\), integrating \(tPD_t\) gives the nonnegative cross covariance. For arbitrary distant \(y\), the unprojected cross term is \(O(|s^2-x^2|)\) since \(|\operatorname{sinc}a-\operatorname{sinc}b|\le C |a^2-b^2|\) and \(\sum k_j^4(1+k_j^2)^{-\nu-1/2}<\infty\). On the interval the first nonconstant mode makes the covariance of \(D_x\) with the value contrast uniformly positive away from zero as \(x\to0\), so the positive projection contribution dominates. On a graph the absolute cross bound after division by \(d_s\) is \(C_0m_s^p\). No sign is needed there.

   Fix \(b_0\), then the test \(\psi\), then \(K\), and only then \(b\). For \(s\le b\), \(a_s\asymp K m_s^p\). The far test gives \(cc^\top\preceq\operatorname{Cov}(V)/4\), while \(aa^\top\preceq K^2\operatorname{Var}(Y_b)\operatorname{Cov}(Y)\). Thus the independent residuals exist, and the comparison cross covariance \(-a_sc_y\) is below the true one throughout. For \(-1\le Z\le0\), the sufficient events are indeed \(U\le0\) and \(W\le-c\). The additional plateau test \(\varphi\) is valid once \(x<b/3\). It gives \(\operatorname{Cov}(W)\succeq (2\|\varphi\|_{\mathcal H}^2)^{-1}\mathbf1\mathbf1^\top\) on the far block. Regressing out that common direction gives continuous residuals of uniformly bounded expected absolute supremum, as their variance and increment metrics are dominated by those of the original field contrasts. A sufficiently negative independent scalar therefore works with probability bounded below uniformly in small \(x\). The interval two-mode template is also valid since \(-(1-\cos\pi t)^2\) has zero second derivative at zero.

   On \([0,Ax]\) the projected Hessian increment bound and dyadic Gaussian chaining give the required \(O_A(x^\alpha)\) bound for the expected absolute supremum of \(Y\). Near \(x\) integrate \(PD'_s=P(H_s-D_s)/s\) to remove the small divisor. Subtracting the scalar regression or using covariance domination preserves this estimate for \(U\). Its covariance with \(U_x\) is bounded below at scale \(x^p\) throughout this part, giving positive persistence by scalar regression. All block comparisons have the right direction by interpolation of Gaussian covariances for decreasing smoothed orthant factors. Shared endpoints and any singular covariance are harmless by finite-grid noise regularization and continuity.

4. **Time change and upper power.** For \(Ax\le s\le t\le b\), dividing the smooth, projection, and removed-product errors by \(s^p\) costs at most \(C(t^{2-p}+t^p)\). The singular rectangle replacement costs \(C(x/s)^p\). Normalization on both diagonals therefore gives (6) of leaf_weight.md. For \(d=\log(t/s)\) small, the stronger \(1-C_0d^2\) follows by the normalized \(L^2\) derivative estimate. Quadratic-form domination after the rank-one subtraction also suffices directly by bounding increments before normalization. For \(d\ge h>0\) the integrated error in the time change dominates each endpoint error up to constants and totals at most \(A^{-p}/p+b^\eta/\eta\) before the fixed multiplier. Since \(1-z\ge e^{-2z}\) for \(0\le z\le1/2\), the comparison direction is correct. Reflection after conditioning on \(B(1)\in[-2,-1]\) gives a lower probability of at least a fixed multiple of \(e^{-\tau(b)}\). The graph upper power independently follows from the geometric grid of graph_jets.md. Its \(N=O(\log(1/x))\) standardized rows have error \(O(N x^{\alpha/4})=o(1)\) and determinant comparison gives \(q^N\) with fixed \(q<1\). Multiplication by the slope density costs \(\asymp1/x\).

## Strict lower-power improvement by discrete Gaussian comparison

Keep the same near/far decomposition, writing \(T(u)\) for the standardized \(d_sU_s\) at \(s=Ax e^u\) on \(0\le u\le L_x=\log(b/(Ax))\). In the interval-only proof one may use \(PD_s\) directly. Write \(R_x(u,v)=E[T(u)T(v)]\), \(d=v-u\ge0\). The previous estimates actually show
\[
 R_x(u,v)\ge 1-C_0d^2,
 \qquad
 R_x(u,v)\ge e^{-\alpha d}
 \left(\frac{G(1,e^d)}{g}-C[A^{-p}+b^\eta]\right).
 \tag{A}
\]
Indeed the leading covariance is \(c s^p G(1,e^d)\) and both leading variances use the same \(g=G(1,1)\). The ratio is bounded above by \(1/((p+1)g)\), so normalization preserves the additive error inside the parentheses. The constants hold simultaneously for \(A\ge2\) and sufficiently small \(b\) after the graph comparison coefficient \(K\) has been fixed.

Choose \(d_0>0\) small enough that \(1-C_0d^2\ge e^{-\alpha d/2}\) for \(0\le d\le d_0\). By strict increase, \(G(1,e^{d_0})/g>1\). Increase \(A\) and decrease \(b\) once to get
\[
 R_x(u,v)\ge (1+\delta)e^{-\alpha d}\quad(d\ge d_0)
 \tag{B}
\]
for some fixed \(\delta>0\).

Let \(X_j\) be the stationary Gaussian AR(1) sequence with unit variances and correlations \(r^{|i-j|}\), \(r=e^{-\alpha h}\), where \(h>0\) is a small **fixed** mesh. Let \(Z(u)\) be the linear interpolation of \(X_j\) at sites \(jh\), divided pointwise by its standard deviation. I claim
\[
 E Z(u)Z(v)\le R_x(u,v)
 \tag{C}
\]
uniformly in \(x\) small. For \(d\ge6h\), any two contributing grid sites are separated by at least \(d-2h\), and each raw interpolant has variance at least \(r\). Consequently
\[
 E Z(u)Z(v)\le e^{-\alpha(d-3h)} .
\]
For \(6h\le d\le d_0\) this is bounded by \(e^{-\alpha d/2}\), and for \(d\ge d_0\) use (B) with \(e^{3\alpha h}\le1+\delta\).

For \(0\le d<6h\) write \(Z(u)=\sum_j a_j X_j\), \(Z(v)=\sum_j b_j X_j\). These nonnegative coefficient vectors have sums at least one, supports in a common set of at most nine consecutive sites, and barycenters \(u/h,v/h\). Thus
\[
 d/h\le \left|\sum_j (j-u/h)(b_j-a_j)\right|\le 24\|a-b\|_2 .
\]
For any finite coefficient vector \(z\), the AR covariance form dominates \((1-r)/(1+r)\|z\|_2^2\), by integrating its squared trigonometric polynomial against \((1-r^2)/|1-re^{i\theta}|^2\) with normalized angular measure. Hence
\[
 1-E Z(u)Z(v)
 \ge \frac{1-r}{2(1+r)}\frac{d^2}{24^2h^2}
 \ge c\alpha d^2/h .
\]
Shrinking \(h\) makes this at least \(C_0d^2\), proving (C) in all regimes.

Gaussian orthant comparison on a dense grid now bounds the middle-block probability below by
\[
 \Pr(X_0,\ldots,X_n\le0),\qquad n=\lceil L_x/h\rceil .
\]
The extra terminal grid point ensures the last partial interpolation interval has the desired sign. To bound this probability let \(P_r\) denote the OU transition \(z\mapsto rz+\sqrt{1-r^2}\,N\) on standard Gaussian \(L^2\), \(M\) multiplication by \(\mathbf1_{(-\infty,0]}\), and \(Q=MP_rM\). This operator preserves positivity and is self-adjoint and positive semidefinite by reversibility and \(P_r=P_{\sqrt r}^2\). For \(F(z)=(-z)_+\), its Rayleigh quotient strictly exceeds \(r\). Indeed for two successive stationary samples \(X,Y\),
\[
 E[F(X)F(Y)] = E[F(X)(-Y)] + E[F(X) Y_+]
 = r E[F(X)^2]+ E[F(X)Y_+] > r E[F(X)^2].
\]
Thus a bounded truncation \(F_m=\min(F,m)\) has quotient \(q>r\), with \(q<1\) by strict Cauchy–Schwarz for the nonconstant functions of a nonsingular Gaussian pair. The spectral theorem and Jensen give
\[
 \Pr(X_0,\ldots,X_n\le0)
 =\langle M1,Q^n M1\rangle
 \ge m^{-2}\langle F_m,Q^n F_m\rangle
 \ge m^{-2}\|F_m\|_2^2 q^n
 \gtrsim x^\gamma,\qquad
 \gamma=-\log(q)/h\in(0,\alpha).
\]
All other factors have fixed positive lower bounds. This gives the stronger claim. The discrete comparison yields a strict gap in power without evaluating the persistence exponent of the limiting process.
