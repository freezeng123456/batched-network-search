# Independent check of the sharp expected-loss construction

**Verdict.** The upper bound in [SHARP §§3–4](SHARP.md) survives for the stated torus model, with the finite-stencil theorem and Gaussian quantization limit as inputs. I find no missing loss term or prohibited selection. The concentration of the posterior pilot used here is a joint probability statement for any given adaptive policy. A bound conditional on every possible realized transcript, including failed cloud geometry, is unnecessary. The [proposed short-list and curvature extensions](EXTENSIONS.md) are independent of this verdict.

## I. Where the errors go

Use \(\alpha=\nu-2\), \(d=\alpha/(2\nu)\), \(b/h=T^{-d}\), \(r=bL^{-1/m}\), \(A_0=(\log T)^2\), \(s\asymp h(\log T)^P\), and \(l=\lambda_{\min}(-D^2f(X))\). Constants in the argument may depend on the fixed dimension and smoothness. In the cloud case the pilot, grid, stencil, and any padding before placement use only the training sites, independent coins and their own readings. Call this complete information \(\mathcal F\). Reserve sites and all responses at placement remain unused until both ideal lists are decided.

**Counts and cloud.** In [INSURANCE](INSURANCE.md), take \(2\nu P>4m+10\). The pilot uses \(O(T\log^{4m+5-2\nu P}T)\) readings and its cover takes \(O(L/\log^4 T)\) visits. These are deterministic caps including children of surviving cubes, with room for an emergency singleton. For the count in [PATCHES](PATCHES.md), each local affine shift vanishes on all earlier cubes. The local oscillation condition is residual-measurable. Removing the global good event before integrating the shift prevents an invalid product of conditional probabilities. The recurrence up to order \(\lceil\log T\rceil\) supports the claimed cap, since the exceptional cost is at most \(\exp(O(\log^2 T)-c\log^4 T)\).

The grid costs \(O(T^{\beta(m+2\nu)})=o(T)\). On the training half the sample counts times \(g^m,h^m\) exceed constant multiples of \(LT^{m(a-\beta)},LT^{md}\), respectively, eventually. For either mesh size \(v\) use a deterministic net at spacing \(vT^{-\gamma}\) with \(0<\gamma<\min(a-\beta,d)\). A union bound costs only a polynomial times an exponentially small empty-cell probability. This handles random locations, does not use \(\log N\), and also handles the larger mesh s. At \(q_T=q_*(L/T)\), \(K=\lfloor q_TL\rfloor-\lceil 2L/\log T\rceil\) leaves enough slots for the cover. The remaining stencil count satisfies \(n/T\to p_0=1-\lambda q_*\ge am/(1+am)>0\). Duplicate visits, unused slots, padding and fit rejection can all be handled inside deterministic caps. One may put unused readings after placement and ignore them.

**Probability of failure.** The gradient, Hessian and value error scales of the pilots follow by quadratic Taylor approximation on the actual enlarged cells and bounded interpolation inverses. Test all potential Gaussian batches, or condition on the history before each batch. For the global grid the error for order j is \(O(A_0g^{\nu-j})\), with superpolynomially small failure. The posterior replica argument remains valid with further adaptive observations. The conditional likelihood is the product of Gaussian likelihoods at the realized sites. Taking two conditionally iid paths and subtracting their common grid predictor gives the same rate for \(f-\bar f\) by the conditional law of their difference. If a fit is rejected on bad geometry, add its failure probability.

Set \(v=T^{-\beta\nu/2}\), \(R=T^{-\eta}\). Choose \(0<\eta<\min\{1/(2\nu),\beta\nu/4,\beta\nu/(2C'_m)\}\), where \(C'_m\) is the separation exponent of INSURANCE. Then both pilot value errors \(O(A_0s^\nu),O(A_0g^\nu)\) are \(o(v)\), and the cost of having either u or w outside the R-ball of X is at most
\[
 O((\log T)^C T^{-\beta\nu/2+C'_m\eta})+O_D(T^{-D}).
\]
Discard \(l<T^{-\kappa}\) at cost \(O(T^{-\kappa})\), choosing \(0<\kappa<\min(\alpha\eta,\alpha\beta,d)\). Absolute Hessian errors relative to l inside the \(4R\)-ball are \(O(A_0 T^\kappa(R^\alpha+g^\alpha))=o(1)\). The gradient bound at u implies \(|u-X|=O(A_0s^{1+\alpha}/l)=o(h)\). All these bounds hold with deterministic error thresholds.

**Adaptive stencil.** For the realized stencil, [GRADIENT](../GRADIENT.md) bounds the conditional covariance at u, since the earlier data can only reduce the fixed-design covariance. Conditional centering gives a residual gradient \(O(b\log T)\) at u except with superpolynomially small probability. Integrate the posterior Hessian between u and w to get \(|w-u|=O(b\log^C T/l)=o(h)\). Both applications of the stencil theorem use displacements vanishing relative to \(n^{-1/(2\nu)}\asymp h\).

For \(D_n=S/n^{-2a}\) at w, the trace bound is \(\operatorname{tr} D_n\le mC+O(\xi)+o_T(1)\) and the precision bound for \(n+o(T)\) observations is \(\operatorname{tr} D_n^{-1}\le m/C+o_T(1)\). Together these bound all eigenvalues above and below, with eventual constants uniform for small fixed \(\xi\). For eigenvalues t use
\[
 \sum_t (t-C)^2/t=\operatorname{tr}D_n+C^2\operatorname{tr}D_n^{-1}-2mC
 \le O(\xi)+o_T(1).
\]
This gives \(S/b^2\to Cp_0^{-2a}I\) in the stated successive limits. It gives no exact equality at a fixed finite stencil.

**Selection and total variation.** Given \(\mathcal F\), w is fixed and \(\nabla\bar f(w)=0\). Therefore \(Z=S^{-1/2}\nabla f(w)\) is exactly standard normal. The good event E depends on the path, so use unconditional moments of Z. Integrated Hessians between X and w and \(B=A+o(l)\) yield
\[
 |X-w|\lesssim b|Z|/l,\qquad |B(X-w)|\lesssim b|Z|,\qquad |\Gamma^{-1/2}Y|\lesssim |Z|.
\]
In particular \((X-w)/b\) is tight without any truncation that grows with T. The proof of [DENSE §3](../tolerance/DENSE.md) needs just this tightness, global \(C^2\) consistency and spectral tightness in both directions. Its regression residual R is independent of Z given \(\mathcal F\). The local inverse-map estimates hold on events measurable in \((R,\mathcal F)\), since they involve the posterior mean, the regression coefficients and R alone. The local critical-point subprobability can disagree with the maximizing location only at the cost of a tail outside the ball. Taking that ball large after fixed spectral truncations gives conditional TV convergence in probability and in mean. Conditioning on E instead would not justify this step.

**Placement.** Write \(W=L^{2/m}d(Y,P)^2\) using transcript-based fallbacks everywhere. On E the safety centers give
\[
 W\le C_\delta l^{-1}(1+|Z|)^4.
\]
For \(1\le p<p'<2\) use Hölder with \(E l^{-p'}<\infty\) and unrestricted Gaussian moments. This controls \(W1_E\) in \(L^p\) uniformly for small fixed stencil errors after taking the horizon limit. Restrict further to \(|Z|\le\log T\), obtaining G. The ideal witness has distance at most \(C_\delta r l^{-1}(1+\log T)^2=o(R)\) from X in a common lift. The physical gap is bounded by \((1+o(1))r^2 W/2\) by relative quadratic comparison. No additive \(o(b^2)\) is used.

Choose a single ideal witness using \((f,\mathcal F)\) before revealing the independent reserve. Its snapping distance \(U\) then satisfies \(E[U^j\mid f,\mathcal F]\lesssim_j N^{-j/m}\). The same reserve may serve the backup. Even when \(Nb^m/L\) diverges arbitrarily slowly,
\[
 \|\sqrt{H/2}\, U/r\|_{2p}=O((Nb^m/L)^{-1/m})=o(1),\qquad H=\|D^2 f\|_\infty .
\]
Taylor's ascent inequality bounds the increment of the square-root gap by \(\sqrt{H/2}\,U\). Thus both the cross term and the squared error are negligible in \(L^p\) after division by \(r^2\). For the excluded events the normalized backup loss I satisfies
\[
 \|(D/r^2)1_{G^c}\|_p\le\|I\|_{p'}\Pr(G^c)^{1/p-1/p'}
 =O(\log^B T\ T^{-c(1/p-1/p')})=o(1).
\]
This includes the rare pilot selecting the wrong peak. The backup itself only uses the trivial sup-norm bound on superpolynomial exceptions. There the deterministic factor \(r^{-2}\le T^{2a+2/m}\) is harmless.

**Order of limits.** Bound \(E[W1_G]\) from above by \(E\min(M,W)+O_\delta(M^{1-p})\) with \(p>1\). Replace Y by its conditional Gaussian proxy only in the clipped term, at cost \(o_T(1)M\). Concavity of clipping gives its upper bound using the ordinary Gaussian quantizer, and \(L^{2/m-3}\to0\). Apply uniform compact-spectral Gaussian quantization, using boundedness by M off compact sets. Take \(T\to\infty\), then \(\xi\downarrow0\), then \(M\to\infty\), finally \(\delta\downarrow0\). The determinant power comes from \((\det\Gamma)^{1/m}=(\det(S/b^2))^{1/m}(\det B)^{-1/m}\). This recovers
\[
 \limsup_T\inf_\pi E D_\pi/r^2\le
 \frac{Z_m C}{2q_*^{2/m}(1-\lambda q_*)^{2a}} E[(\det A)^{-1/m}].
\]
The ceiling/floor choices and the case \(\lambda=0\) introduce no limiting term. For the cloud benchmark the continuous maximum dominates, so no additional upper correction is needed.
