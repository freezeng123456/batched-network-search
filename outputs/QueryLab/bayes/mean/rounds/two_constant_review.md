# Independent review of the two-batch constant

## Verdict on [the proposed result](twobatch_constant.md)

I did not find a counterexample or a material gap under the stated model. My checks are local to the supplied arguments and references. The extension below gives an independent, quantitative deleted-ball test and a proposed exact criterion for **unmodified deterministic** first lists. It has not had a second independent check.

- The normalization in (3) is correct. In the field-plus-noise Cameron–Martin product space pair the error representer \((D-\sum c_i E_i,-c)\) with \((g,-(g(x_i))_i)\), with \(E_i\) the evaluation representers. This makes the cancellation explicit. The factor is \(b^2 h^2=1/(Th^d)\). Scaling the continuum integral gives \(C_p=Cp^{(d+2)/(2s)-1}=Cp^{-2a}\). The Gaussian density integral in the squared-distance theorem gives the factor \(2\pi(1+2/d)^{(d+2)/2}\) times \((\det\Gamma)^{1/d}\). Minimizing the remaining split factor gives the stated unique \(p_*\).
- A fixed auxiliary grid is legitimate in the converse. First visits near the augmented center are negligible by comparison with a ball about the latent, uniform X. For the outside comparison use \(|w-X|\le\sqrt b/2\), an event of probability tending to one. No second responses enter the conditioning. The conditional critical-point map works on good events measurable in the residual and the first transcript, independent of the remaining Gaussian vector given that transcript. The unclipped determinant on the right of the replacement is uniformly integrable for fixed augmentation. Taking the clipping limit before reducing the augmentation is essential.
- The Fourier alias calculation uses the conjugate covariance and the open symmetric block correctly. In the backup, \(W(\tau_W/s_W)^d\asymp W^{1+d\delta}n_W\) is summable over dyadic W within the stated budget. The conditional tail at the maximizing cell follows by summing over deterministic centers before any conditioning on X. Fill unused backup slots arbitrarily, including on total failure. The linked count lemma allows any moment strictly below two, which suffices for the diagonal limit.
- The passage from (8) to (9) uses (8) on every subsequence. The quadratic variation in (10) is legitimate pointwise, and removing the auxiliary grid in averaged absolute value costs only its fraction times the integral of the absolute test product. One nonvanishing open patch of a minimizing function suffices by Haar translation, with a finite partition for any compact support. The finite-net argument, quadratic moment correction and both lattice tail powers in (13) check out. Sampling without replacement and adding the replacement grid retains (2). Round its size to a perfect \(d\)-th power.
- The fixed-hole proof correctly takes the horizon limit before sending the extra-grid density to zero, then uses a diagonal over fixed radii. It does not justify substituting an arbitrary shrinking radius into (8). The argument below gives explicit shrinking radii without this interchange.

## Extension under review — an exact test for the unmodified first list

Keep \(p\in(0,1)\), a fixed deterministic first list at each T, and all notation of the proposed result. Write \(N(B)\) for its visit count including repetitions, \(j=2\nu-2\), and \(\kappa_d\) for the Euclidean unit ball volume. For a fixed sufficiently small \(r_0>0\), set
\[
 R(x)=\sup\{0<t\le r_0:t^{2\nu}N(B(x,t))\le1\},\qquad
 L_0=(p\kappa_d)^{-1/(2\nu+d)} .
\]
The function R is 1-Lipschitz by ball inclusion. Every radius strictly below R is feasible. My proposed criterion for attaining (1) with this first list exactly as given is
\[
 \boxed{\quad (2)\quad\text{and}\quad R/h\longrightarrow L_0
                    \text{ in }L^j(dx).\quad}                         \tag{A}
\]
Indeed (2) implies convergence in probability already. For fixed L, testing the radius-L ball by continuous upper and lower approximations gives \((Lh)^{2\nu}N(B(x,Lh))\to p\kappa_d L^{2\nu+d}\) in Haar probability. Monotonicity gives the assertion. Thus the extra condition is precisely uniform integrability of \((R/h)^j\).

### A sparse ball gives an unavoidable contribution

Uniformly in all policies using this fixed first list, all centers x and all small radii t satisfying \(t^{2\nu}N(B(x,t))\le 1\),
\[
 E[D\,1_{\{X\in B(x,t/2)\}}]\ \ge\ c\,T^{-2/d} t^{d+j}.             \tag{B}
\]

Choose smooth functions \(g_i(v)=v_i\chi(v)\) with cutoff supported inside the unit ball and equal to one on the half ball. The functions \(\psi_i(z)=c_0t^\nu g_i((z-x)/t)\) have squared Cameron–Martin norms summing to at most one for a small fixed \(c_0>0\), by the same Riemann scaling as (3). Thus the prior has a representation
\[
 f=F+\psi^\top Z,\qquad Z\sim N(0,I_d),\qquad F\perp Z.
\]
In fact the kernel minus \(\sum_i\psi_i\otimes\psi_i\) is positive semidefinite by Cauchy–Schwarz in the Cameron–Martin space. The residual has a twice continuously differentiable version, also seen by subtracting the smooth component from the sum having the prior law.

With probability at least \(c t^d\) in F alone, F has a maximizer w within \(t/8\) of x, uniformly negative Hessian on a fixed neighborhood of w, bounded Hessian everywhere, and a fixed positive gap outside a smaller fixed neighborhood. To see this, choose \(\ell,g,M,\delta>0\) so that the following translation-invariant event of the original f has positive probability. Its Hessian is bounded by M everywhere and at most \(-4\ell I\) within \(3\delta\) of X, and its gap is at least \(4g\) beyond distance \(\delta/4\). Such constants exist by nondegeneracy, uniqueness and compactness. Intersect with \(X\in B(x,t/16)\), multiplying probability by the volume by stationarity. Exclude \(|Z|>\log(1/t)\), of probability \(o(t^d)\), without needing independence from f. The perturbation in value, gradient and Hessian is respectively \(o(t^2),o(t),o(1)\). The gap puts w within \(\delta/4\) of X, and strict concavity then gives \(|w-X|=o(t)\). Hence the claimed event for F holds with Hessian bound \(2M\), upper Hessian \(-2\ell I\) within \(2\delta\), and gap \(2g\) beyond \(\delta/2\).

On this F-event, for **every** \(|z|\le1\) the maximizer \(X_z\) of \(F+\psi^\top z\) lies within \(t/4\) of x by the same stability argument. The gap everywhere is at least a fixed constant times the squared torus distance to \(X_z\). Moreover
\[
 \nabla F(X_z)=-c_0 t^{\nu-1}z,\qquad
 |z-z'|\le C t^{1-\nu} d(X_z,X_{z'}).
\]
Condition on F, policy coins and all first readings. The covariance of Z is \((I+\sum_{i\le n}\psi(x_i)\psi(x_i)^\top)^{-1}\succeq c I\) by feasibility. Its conditional density is bounded independently of the readings. All T visited sites are now fixed. The set of \(|z|\le1\) for which \(X_z\) lies within distance u of any one visit has diameter at most \(C t^{1-\nu}u\). Thus the conditional chance of any such hit with \(|Z|\le1\) is at most \(C T(t^{1-\nu}u)^d\). Take \(u=c_1 t^{\nu-1}T^{-1/d}\) so this is less than half the original Gaussian mass of the unit ball. Average over readings before using \(Z\perp F\). On a fixed positive conditional probability given good F there is no such hit and \(|Z|\le1\). This proves (B).

In particular an empty ball of radius \(t_T=h^\beta\) with \(0<\beta<j/(d+j)\) forces
\[
 ED/r^2\ge c h^{\beta(d+j)-j}\to\infty.
\]
Moving the first grid points inside this ball to its complement changes only \(o(T)\) visits and retains (2).

For the general necessity, take \(t=R(x)/2\) in (B), divide by \(r^2t^d\), then integrate over \(R(x)>Lh\). If \(X\in B(x,R(x)/4)\), Lipschitz continuity gives \(R(X)\ge3R(x)/4\), and the integral in x of \(t^{-d}\) over such centers is bounded by a dimensional constant since \(R(x)\asymp R(X)\). Consequently
\[
 \int_{R>Lh}(R/h)^j dx
 \ \le C E[(D/r^2)1_{\{R(X)>3Lh/4\}}].                              \tag{C}
\]
A sharp sequence has uniformly integrable \(D/r^2\) by the **clipped** lower bound of §4. Indeed it bounds \(\min(D/r^2,M)\) as well, and the successive limits there give \(\lim_{M\to\infty}\liminf_T E\min(D/r^2,M)\) at least (1), while the means converge to (1). Sharpness implies (2), so for fixed \(L>2L_0\) the event on the right of (C) has vanishing probability. This proves necessity in (A).

### Sufficiency, step 1. Local posterior bounds

Assume (A). For a sufficiently small fixed \(c>0\), put
\[
 a_0(x)=\max\{h,\ \sup_y[R(y)-c d(x,y)]\},\qquad
 \sigma(x)=a_0(x)^{\nu-1}.
\]
Use \(a_0\) solely as a length in this proof. It is c-Lipschitz, and its supremum tends to zero since \(\int R^j=O(h^j)\) and R is 1-Lipschitz. The family \((\sigma/b)^2=(a_0/h)^j\) is uniformly integrable in Haar measure. In fact, for \(t>h\), every x with \(a_0(x)>t\) lies in some ball \(B(y,R(y)/c)\) with \(R(y)>t\). Choose a disjoint subfamily of \(B(y,R(y)/2)\) whose fivefold enlargements cover the original small balls, choosing in decreasing dyadic size so each discarded ball intersects a selected one of at least half its radius. Enlarging the selected balls by a fixed factor depending on c covers the large balls as well. The disjoint balls lie in \(\{R>t/2\}\). Hence \(|\{a_0>t\}|\le C_c|\{R>t/2\}|\), proving the assertion by tail integration.

For the full first posterior mean \(\bar f\), the residual standard deviations at deterministic x for derivative orders \(k=0,1,2\) are at most
\[
                         C a_0(x)^{\nu-k}.                          \tag{D}
\]
To see this take finitely many distinct nodes \(v_i\) in the Euclidean unit ball unisolvent for polynomials through degree two. Use centers \(y_i=x+L a_0(x)v_i\) with fixed large L, then choose \(c\le 1/L\). Now \(R(y_i)\le2a_0(x)\). Each radius-\(3a_0(x)\) ball about a center has more than \((3a_0(x))^{-2\nu}\) visits for all large T. The balls can be made disjoint by L. Average the observations in each ball. In coordinates scaled by \(L a_0(x)\), the matrix of **averaged monomials at the actual sites** is within \(O(1/L)\) of the fixed invertible interpolation matrix. Invert it to reproduce quadratic jets exactly. The averaged noise has standard deviation \(O(a_0(x)^\nu)\), and the signal Taylor remainder has the same rms bound by the prior Hessian increment estimate and the triangle inequality. Differentiating costs \(O(a_0(x)^{-k})\). Gaussian regression is at least as accurate. This proves (D).

By the increment argument in §2, (D) implies \(\|f-\bar f\|_{C^2}=o_p(1)\). Equation (12) holds at X by (2). To transfer it to w we use the gradient of the posterior mean at X, since a uniform order-b gradient bound at w is unavailable.

Here and below write \(g=\nabla f,\ \hat g=\nabla\bar f,\ H_x=D^2 f(x)\), and set
\[
 G_x=1+\|D^2 f\|_\infty+\|D^2\bar f\|_\infty+
                      |\hat g(x)-g(x)|/\sigma(x).
\]
For any nonnegative continuous weight \(V_x\) built below, the gradient change of variables gives
\[
 E V_X\le C\int E[|\det H_x|V_x\mid g(x)=0]dx.                         \tag{E}
\]
Indeed integrate \(|\det H_x|V_x 1_{|g(x)|<u}/(\kappa_d u^d)\), use the local inverse at X and Fatou, then condition on \(g(x)\). For fixed T all weights used here are bounded by a T-dependent polynomial of the field and posterior \(C^2\) norms and continuous under a conditional Gaussian mean shift. Conditional moments are bounded for \(|g(x)|\le1\) uniformly in x for that fixed T, so dominated convergence applies. For deterministic Borel restrictions on x the inequality extends as an inequality of finite measures by testing against continuous nonnegative functions.

Conditionally on \(g(x)=0\), every fixed moment of \(G_x\) is bounded uniformly in x and T. The last term follows from (D), as conditional variances only decrease. The suprema follow from the prior Hessian increment bounds and the same bounds under Gaussian projection and conditioning at zero. Thus (E) gives \(G_X=O_p(1)\), and \(\hat g(X)=O_p(b)\) since \(\sigma(X)/b\) is tight. The integrated **posterior mean** Hessian between X and w converges to \(-A\), giving \(|X-w|=O_p(b)\). By (D), residual gradient differences for deterministic sites at distance v have rms at most \(o(1)v\) uniformly, using the supremum of the pointwise Hessian rms. Comparing the square roots of directional residual variances by this bound at X and w gives \(U(w)-U(X)=o_p(1)\), using tightness of \(U(X)\). The proof of (7) now applies unchanged, including \(\|k\|_{C^2}=o(1)\) from (D).

### Sufficiency, step 2. A weighted bound for the backup density

Fix \(m>d+1\), and define from the first readings
\[
 q(y)=\sigma(y)^{-d}(1+|\hat g(y)|/\sigma(y))^{-m},\qquad Q=\int q(y)dy .
\]
Two facts suffice:
\[
 \begin{split}
 &Q\text{ is uniformly integrable},\\
 &E[|\det H_x| G_x^k(1+Q)\mid g(x)=0]\le C_k
       \quad\text{for every fixed }k\ge0,\text{ uniformly in }x,T.
 \end{split}                                                           \tag{F}
\]

For the first fact, \(E q(y)\le C\) by the uniformly bounded density of \(\hat g(y)\), from (D) and nonsingularity of \(g(y)\). Sites with \(\sigma(y)>Ab\) contribute at most \(C|\{\sigma>Ab\}|\) in expectation, uniformly small for A large. On the remaining set, \(b\le\sigma\le Ab\), so
\[
 q(y)\le C b^{-d}\sum_{i\ge0}2^{-mi} 1_{\{|\hat g(y)|\le 2^i Ab\}} .
\]
For fixed A the integral over this set has bounded \(L^v\) norm for \(1<v<2\), by the estimated-gradient count lemma of [UPPER §1](UPPER.md) and summability of \(2^{(d-m)i}\). Specifically apply the lattice lemma at mesh l tending to zero with threshold \(\tau=2^i Ab\ge l\), using the estimate on this deterministic set and the exact gradient outside. The resulting jointly Gaussian estimates have rms error at most \(C\tau\) everywhere. Average the counts multiplied by \(l^d\) over a uniform lattice shift and use Jensen to bound the corresponding volume in \(L^v\) by \(C_v\tau^d\). Arbitrary thresholds bounded away from zero use the trivial volume bound. This proves the first fact by uniform approximation in \(L^1\).

For the second fact condition throughout on \(g(x)=0\). The term without Q was proved above. Integrate the term with \(q(y)\) over y, writing \(u=d(x,y)\), \(\alpha=\nu-2\). For \(u\le K\sigma(x)\) with fixed large K, \(\sigma(y)\asymp\sigma(x)\) since \(a_0\) is Lipschitz and \(\sigma(x)=o(a_0(x))\) uniformly. Here the crude bound \(q(y)\le C\sigma(x)^{-d}\) suffices after integration. Elsewhere,
\[
 \sigma(y)\le C(\sigma(x)+u^{1+\alpha}),\qquad
 V=\hat g(y)/u .
\]
The conditional covariance of V is bounded above and below by positive constants for K large and T sufficiently large. Indeed \(g(y)/u\) has this property by the two-gradient argument in UPPER §1. Its rms discrepancy from V is at most \(C\sigma(y)/u\), arbitrarily small by first restricting to small u with K large and using \(\sup\sigma=o(1)\) on the remaining distances. For a unit shortest direction e from x to y, the conditional rms of \(H_x e-V\) is bounded by
\[
                         C(u^\alpha+\sigma(y)/u)
\]
by the Hessian increment estimate. Conditioning further on \(V=v\), ordinary Gaussian regression therefore yields
\[
 E[|\det H_x|G_x^k\mid g(x)=0,V=v]
 \ \le C_k(1+|v|)^{k+d+1}(|v|+u^\alpha+\sigma(y)/u).
\]
Indeed \(|\det H_x|\le\|H_x\|^{d-1}|H_x e|\). The discrepancy \(H_x e-V\) has conditional rms at most its previous bound times \(C(1+|v|)\). The conditional moments of \(G_x\) grow at most as the corresponding powers of \(1+|v|\), since the regression coefficients are uniformly bounded and the centered residuals still have the increment and pointwise bounds.

Multiply by \(\sigma(y)^{-d}(1+u|v|/\sigma(y))^{-m}\) and integrate in v. The Gaussian density absorbs the polynomial, and \(m>d+1\) ensures a finite first moment after rescaling. The result is at most
\[
                    C_k u^{-d}(u^\alpha+\sigma(y)/u).
\]
Radial integration reduces to a constant times
\(\int_{K\sigma(x)}^{\operatorname{diam}}(u^\alpha+\sigma(x)/u)du/u=O(1)\).
This proves (F). The factor \(|H_x e|\) supplied by the determinant removes the possible logarithmic divergence.

### Sufficiency, step 3. Insurance and attainment

Use a fixed small second fraction \(0<\rho<1-p\) for insurance. Split it about equally between a regular covering grid and iid draws from density \(q/Q\). The main visits use (7) and the Gaussian placements in §5. Conditional on the field and first readings, throughout \(B(X,s)\) with \(s=\sigma(X)\),
\[
 q(y)\ge c s^{-d} G_X^{-m}.
\]
Indeed \(\sigma(y)\asymp s\) there and \(|\hat g(y)|\le|\hat g(X)|+s\|D^2\bar f\|_\infty\le sG_X\). With \(W=1+QG_X^m\), the conditional probability that the nearest iid draw is farther than t is at most
\[
                 \exp[-c_\rho T(t/s)^d/W],\qquad 0\le t\le s .
\]
The grid guarantees distance at most \(C_\rho T^{-1/d}\) on every outcome.

By Taylor's inequality, on a hit within s the normalized backup loss, set to zero on a miss, is conditionally stochastically dominated by
\[
 C_\rho\,(s/b)^2 G_X W^{2/d} E_0^{2/d},\qquad E_0\sim\mathrm{Exp}(1)
\]
with \(E_0\) independent. On a miss the expected contribution is at most
\[
 C_\rho b^{-2}E[G_X\exp(-c_\rho T/W)]
 \le C'_\rho (Tb^2)^{-1}E[G_X W]=o(1),
\]
by (E), (F) and \(2a<1\).

For the hit term, \(d\ge2\) gives the bound \(G_X W^{2/d}\le C G_X^{m+1}(1+Q)\). For any fixed k the family
\[
                     (s/b)^2 G_X^k (1+Q)
\]
is uniformly integrable. Indeed (E)–(F) bound its expectation over \(s>Ab\) by \(C_k\int_{\sigma>Ab}(\sigma/b)^2 dx\), uniformly small by step 1. Over \(G_X>B\), the next power of \(G_X\) gives a uniform bound \(C_k/B\). On the remaining event apply uniform integrability of Q. Multiplication by the independent integrable factor \(E_0^{2/d}\) preserves this property. Hence the normalized backup loss is uniformly integrable. The argument includes \(d=2\), where a moment of Q above order one on the full domain has not been assumed.

The clipped comparison of §5 now delivers the upper bound there for every fixed \(\rho\), since \(U(w)\to C_p I\) and (7) holds. Uniform integrability removes clipping at fixed \(\rho\). Send \(\rho\downarrow0\) by a slow diagonal, leaving the original first list untouched. This completes the proposed proof of (A). No improvement to the leading constant itself is claimed.

## A simpler consequence for arbitrary first lists

For every fixed \(\epsilon>0\), uniformly over deterministic first lists leaving at least \(\epsilon T\) second visits, the same estimates imply
\[
 \boxed{\quad \inf_{\text{second list rule}} E D
       \ \asymp_{\epsilon,d,\nu,r_0}\ T^{-2/d}\int R(x)^j dx .\quad}      \tag{G}
\]
This statement requires neither (2) nor convergence of the first fraction. It compares orders and does not use the Gaussian quantization theorem.

For the lower bound use (C) at \(L=0\), whose derivation only used (B). For the upper bound, \(\int R^j\ge c h^j\) for large T since \(t^{2\nu}\int N(B(x,t))dx\le\kappa_d T t^{2\nu+d}\le1/2\) at \(t=c_1 h\) for small \(c_1\). If \(\sup R\) exceeds a fixed small threshold, Lipschitz continuity gives \(\int R^j\ge c>0\), so a second covering grid suffices by the Hessian moment bound.

Otherwise take the threshold and h sufficiently small that \(3\sup a_0<r_0\) and the local interpolation, variance comparison and near-ball estimates of (D)–(F) apply. In those estimates, \(\sup a_0\to0\) was used only to meet fixed smallness bounds. The envelope covering inequality yields
\(\int\sigma^2\le C(h^j+\int R^j)\le C'\int R^j\).
Use the second grid and iid draws alone. The hit bound and (E)–(F) give
\[
 E[D\,1_{\rm hit}]\le C T^{-2/d} E[\sigma(X)^2 G_X^{m+1}(1+Q)]
                 \le C' T^{-2/d}\int\sigma^2 .
\]
The miss contribution is \(O(T^{-2/d-1})\), absorbed since \(h^j=T^{-2a}\) and \(2a<1\). This proof only uses the conditional first moment in (F). The rule is measurable from the first sites and readings, and every sampled backup point is a scoring visit.

### The transition for one deleted ball

Start with the grid of §5 at fixed split \(p\), and move every first visit in a ball of radius \(t=t_T\to0\) to its complement. Write \(C_*\) for the right side of (1). Then
\[
 \inf_{\text{second list rule}} ED/r^2\asymp 1+t^{d+j}/h^j,
 \qquad
 \liminf_T ED/r^2\ \ge\ C_*+c\liminf_T t^{d+j}/h^j .
\]
The first claim follows from (G). Outside the concentric ball of radius \(t+Lh\), \(R\le Lh\) for a fixed large L by the original grid count. Everywhere \(R\le C(t+h)\), since a ball of that radius contains a radius-\(Lh\) ball avoiding the deletion, and \(R\ge t/2\) in the half hole. For the second claim add the clipped lower bound of §4 on the complement of the half hole to (B) inside it. For fixed clipping the excluded probability is \(O(t^d)\). Apply the successive limits as in the proof of (C).

Thus the unmodified list attains \(C_*\) exactly when \(t=o(h^{j/(d+j)})\). In this regime (2) holds and the exceptional region of radius \(t+Lh\) contributes at most \(C(t+h)^{d+j}/h^j=o(1)\) to the moment in (A). Conversely any violation has a subsequence with a strictly positive excess. At comparable radius the order remains optimal with a strict constant penalty. At asymptotically larger radius the normalized mean diverges.
