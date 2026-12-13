# Proposed extensions to the expected-loss audit

These deductions are separate from [Part I, the audit of SHARP §§3–4](UPPER_AUDIT.md). They use its notation and model. Part II relaxes list growth with the original moment range. Part III gives an independent curvature bound and then combines the two arguments.

## II. A smaller backup removes the polynomial lower bound on list size

Keep \(L\to\infty\), \(L\le T\), \(L/T\to\lambda\), and the same density requirement in the cloud. The proof above only needs a replacement for the insurance cover when \(L<(\log T)^{4m+11}\). In this range **one reported anchor u suffices for insurance**, snapped to the reserve if needed. The pilot producing u is unchanged. In particular this uses one slot even when \(L/\log T<1\), within the slack \(\lceil 2L/\log T\rceil\) in K.

Here is a two-point bound to justify that claim. Put \(v=C_0 A_0s^\nu\) at the pilot's value tolerance. Off an event of probability \(O_D(T^{-D})\), take the modulus and Hessian sup bounds from PATCHES. Then
\[
 \Pr\{\exists x,y\text{ critical},\ d(x,y)\ge s,\ |f(x)-f(y)|\le v\}
 \le C(\log T)^C s^{2\alpha}+O_D(T^{-D}).                     \tag{A}
\]
The exponent matters because \(s^\nu/(s^{1+\alpha})^2=s^{-\alpha}\).

First, all critical points are nondegenerate almost surely. Truncate the Hessian sup norm at M. If a degenerate point exists, a grid of mesh \(\epsilon\) contains a point with gradient norm \(O(M\epsilon)\) and Hessian smallest singular value at most \(\gamma\), up to the event of Hessian oscillation exceeding \(\gamma\) on that mesh. The latter probability vanishes at fixed \(\gamma\) by continuity. The joint jet density is bounded on compact sets, and the gradient volume cancels the grid count. The volume of a bounded \(\gamma\)-neighborhood of singular symmetric matrices tends to zero. Send \(\gamma\downarrow0\), then \(M\uparrow\infty\).

For separation \(D=d(x,y)\) the density of
\[
 (\nabla f(x),\nabla f(y),f(y)-f(x))
\]
is at most \(C D^{-m-\nu}\). Indeed the covariance of \((\nabla f(x),(\nabla f(y)-\nabla f(x))/D)\) stays uniformly positive as \(D\downarrow0\) by mean-square Taylor expansion and nondegeneracy of \((\nabla f(x),D^2f(x)e)\) for every unit direction e, uniformly by compactness. The value difference conditional on both gradients has variance at least \(cD^{2\nu}\). Pair its error after arbitrary linear prediction from the gradients with a smooth bump equal to one near y, supported inside \(B(y,D/4)\) and of Cameron–Martin norm \(O(D^{-\nu})\). The test annihilates both gradients. At distances bounded away from zero the joint covariance is uniformly positive by separate local jet tests and compactness.

Consider a shell \([d,2d]\) for dyadic \(d\ge s\), up to the torus diameter. Use a double integral over \(x,y\) with the shell enlarged to \([d/2,4d]\), tolerance doubled, each gradient restricted to the \(\epsilon\)-ball and normalized by its volume, and integrand weighted by \(|\det D^2f(x)\det D^2f(y)|\). If a pair exists, the liminf as \(\epsilon\downarrow0\) is at least one by the inverse function theorem near that pair. On the modulus event, integration along a shortest lift gives
\[
 |D^2f(x)e|+|D^2f(y)e|\le C(A_0 d^\alpha+\epsilon/d)
\]
for the unit displacement e. Hence the product of determinants is at most \(C A_0^{2m-2}(A_0 d^\alpha+\epsilon/d)^2\). Use this deterministic bound **before** dropping the modulus restriction. Fatou, the joint density estimate, and shell volume \(O(d^m)\) give probability at most \(C A_0^{2m}v d^{2\alpha-\nu}\) on that event. Here \(\epsilon\to0\) at fixed T and d. Sum the geometric series using \(2\alpha-\nu<0\), and add the modulus exception only once. This proves (A).

On successful pilot fits \(f(X)-f(u)\le v\) and \(|\nabla f(u)|\lesssim A_0s^{1+\alpha}\). For \(l\le C_1 A_0s^\alpha\), the crude value bound already gives
\[
 f(X)-f(u)\lesssim (A_0 s^{1+\alpha})^2/l.                         \tag{B}
\]
For larger l, choose \(C_1\) so the negative Hessian on \(B(X,s)\) dominates \(l I/2\) and the gap on its boundary exceeds v. If u lies inside this ball, strong concavity gives (B) from the gradient bound at u. Otherwise maximization on the compact complement of the ball supplies a critical point y strictly away from the boundary, of gap at most v. This is the event in (A) with \(x=X\).

Use (B), \(E l^{-p}<\infty\), and on this last event use the crude v bound. For \(1\le p<2\),
\[
 \|(f(X)-f(u))/b^2\|_p
 \lesssim (\log T)^C[1+s^{-\alpha+2\alpha/p}]+o(1).
\]
The negligible term covers failed fits and modulus exceptions by the same sup-norm argument as above. The square-root increment bound of Part I gives a snapping contribution of \(O(N^{-2/m})\) to the gap in \(L^p\), up to an absolute factor on the original gap. Since \(L^{2/m}\) grows at most polylogarithmically in this regime, the normalized backup at scale \(r^2\) has the required polylogarithmic moments. For larger L the original k-per-cube choice and caps still work by direct rounding. The converse uses only \(L\to\infty\) for high-resolution quantization and does not need an insurance list. This argument does not identify a sharp fixed-L constant.

## III. An improvement at and beyond the second moment

For this specific stationary torus process, global maximality yields a gain over the one-point determinant bound. There exists \(\tau=\tau(m,\nu)>0\) such that
\[
                 \Pr(l\le t)\le C t^{2+\tau}\quad (0<t\le1).          \tag{C}
\]
Here is a proof. All calculations use the prior. The comparison events use a direction determined by the local Hessian alone.

**Conditional Taylor remainders.** At a deterministic site x write \(g=\nabla f(x)\), \(H=D^2f(x)\), \(J=(g,H)\). For a unit vector e and \(r\in(0,1/8)\) define
\[
 U_r=r^{-\nu}\{f(x+re)-f(x)-r g\cdot e-r^2 e^\top H e/2\}.
\]
Uniformly in x and e,
\[
 c\le \operatorname{Var}(U_r\mid J)\le C,\quad
 |E[U_r\mid J]|\le C(r^{1-\alpha}|g|+r^\alpha\|H\|).
                                                                    \tag{D}
\]
The upper variance follows by integrating directional Hessian increments in
\[
 U_r=r^{-\alpha}\int_0^1(1-v)e^\top[D^2f(x+vre)-H]e\,dv.
\]
For the lower bound, a smooth bump of unit value at \(x+re\), supported in its radius-\(r/4\) ball, pairs to \(r^{-\nu}\) with the error after arbitrary linear prediction from J and has Cameron–Martin norm \(O(r^{-\nu})\). The covariance with g is \(O(r^{3-\nu})\) by the third-order bound on the quadratic Taylor remainder of a Fourier mode and finite fourth spectral moment. The covariance with H is \(O(r^\alpha)\). Indeed, covariance of a directional Hessian increment with a Hessian component at x is \(O(r^{2\alpha})\) by evenness of the cross-covariance and Cauchy–Schwarz on both increments. The gradient and Hessian are independent by reflection and have invertible covariance blocks. This proves (D).

For any fixed \(0<\theta<\min(\alpha,1-\alpha)\) and \(r\le u<1/8\),
\[
 |\operatorname{Cov}(U_r,U_u\mid J)|\le C_\theta (r/u)^\theta.       \tag{E}
\]
On frequency shells \(|j|\asymp2^k\), \(k\ge0\), the total fourth spectral weight is \(O(2^{-2\alpha k})\). By the increment representation, the unconditioned covariance is bounded by
\[
 C(ru)^{-\alpha}\sum_{k\ge0}2^{-2\alpha k}
     \min(1,2^kr)\min(1,2^ku).
\]
Use \(\min(1,2^kr)\le (2^kr)^{\alpha+\theta}\) and sum the other factor against \(2^{-k(\alpha-\theta)}\) by splitting at \(2^ku=1\). This gives (E) before conditioning. The correction is bounded by \(C[(ru)^\alpha+(ru)^{1-\alpha}]\) by the covariance estimates in (D), proving (E).

**Many simultaneous comparisons.** Choose \(M>1\) large and fixed. For small t take all radii
\[
 r_j=t^{1/(2\alpha)}M^{-j}\ge t^{3/(4\alpha)},\qquad j=0,1,\ldots .
\]
Their count n is at least \(\log(1/t)/(4\alpha\log M)\). Conditional on J, choose e as a measurable unit eigenvector of H corresponding to the smallest absolute eigenvalue. Uniformity of (D)–(E) permits this choice since the remaining Gaussian field is independent of J, and the evaluations vary continuously in e. Standardize each \(U_{r_j}\) by its conditional mean and standard deviation. The correlation matrix has off-diagonal absolute row sums at most \(2C_\theta c^{-1}\sum_{j\ge1}M^{-j\theta}\), which we take below \(\rho=1/10\). Hence all eigenvalues are in \([1-\rho,1+\rho]\).

Suppose \(\sigma_{\min}(H)\le2t\), \(\|H\|\le t^{-1/4}\), and \(|g|\le\epsilon\). For fixed sufficiently small t and then sufficiently small \(\epsilon\), the event
\[
 f(x+r_je)-f(x)\le t^{1/4} r_j^\nu\quad\text{for all }j             \tag{F}
\]
forces each standardized variable to be at most \(1/10\). Indeed the upper thresholds are bounded by a constant times
\[
 t^{1/4}+\epsilon r_j^{1-\nu}+t r_j^{-\alpha}
                +r_j^{1-\alpha}\epsilon+r_j^\alpha t^{-1/4},
\]
where the two terms involving t and a radius are at most \(t^{1/4}\) each. A centered Gaussian density with the preceding spectral bounds is dominated by \(((1+\rho)/(1-\rho))^{n/2}\) times the isotropic Gaussian density of variance \(1+\rho\). Thus the conditional probability of (F) is at most
\[
 \left[\sqrt{(1+\rho)/(1-\rho)}\,\Phi\!\left(\frac{1}{10\sqrt{1+\rho}}\right)\right]^n
  =\omega^n\le t^\tau,
 \qquad \omega<1,\quad \tau=\frac{-\log\omega}{4\alpha\log M}>0 .
\]

**From deterministic sites to the maximizer.** In the smoothed one-point count, integrate over x the product
\[
 \frac{1_{\{|g|<\epsilon\}}}{\kappa_m\epsilon^m}\,|\det H|\,
 1_{\{\sigma_{\min}(H)\le2t\}}\,1_{\{\text{(F) holds}\}}.
\]
On \(l\le t\) its liminf as \(\epsilon\to0\) is at least one. In a neighborhood of the nondegenerate X the singular-value constraint holds by continuity. At X maximality gives every comparison with zero instead of the positive tolerance, uniformly over **all** directions. For fixed t there are finitely many radii, so continuity on the compact torus gives (F) throughout a neighborhood of X regardless of eigenvector selection. Apply local change of variables by the gradient. Fatou now bounds the required probability by the liminf of expected integrals.

Given the small gradient, the Gaussian Hessian tail with \(\|H\|>t^{-1/4}\), weighted by \(|\det H|\), contributes \(O_D(t^D)\) for every D. Otherwise use the conditional \(t^\tau\) bound. Finally
\[
 E[|\det H|1_{\{\sigma_{\min}(H)\le 2t\}}\mid g]\le C t^2
\]
by \(|\det H|\le 2t\|H\|^{m-1}\) on that event and integration of the Gaussian density along the scalar identity direction over at most m intervals of length \(4t\). This proves (C).

**Consequences.** Under the original polynomial list assumption, replace every inverse-curvature moment threshold 2 in the backup and Part I by \(2+\tau\), using strict inequality for the exponents. In particular the stated policy has \(\|D\|_2=O(r^2)\) and this holds in some higher moments as well. This does not identify a sharp leading constant for the second moment.

For the slowly growing lists of Part II one also gets a positive gain. In the shell proof it suffices to consider pairs with \(x=X\). Stationarity at y and the modulus imply \(l\lesssim A_0 d^\alpha\). By (C), each shell on the modulus event has probability at most
\[
 C(\log T)^C\min\{d^{(2+\tau)\alpha},\ s^\nu d^{2\alpha-\nu}\}.
\]
Sum the first bound below \(d_0=s^{\nu/(\nu+\tau\alpha)}\) and the second above it. The resulting exponent of s is \(\alpha p_0'\), where
\[
               p_0'=\frac{(2+\tau)\nu}{\nu+\tau\alpha}>2
\]
because \(\nu>2\alpha\). The anchor proof and then Part I therefore give the log-free moment conclusion for every \(1\le p<p_0'\), uniformly in the sense of Part I at fixed safety fraction. The original expected-loss constant is unchanged.
