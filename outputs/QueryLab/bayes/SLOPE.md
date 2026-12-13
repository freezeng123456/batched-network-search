# Sharp local variance for a slope on the circle

Let \(2<\nu<3\), \(s=\nu+1/2\), \(h=n^{-1/(2\nu)}\), and \(b=h^{\nu-1}\). The circle has length one, its prior eigenvalues are \((1+4\pi^2j^2)^{-s}\), and each observation adds an independent standard normal error. Write \(V_n\) for the infimum over lists of \(n\) sites, with repetitions, of the posterior variance of \(f'(0)\).

Use \(\widehat g(\xi)=\int e^{-ix\xi}g(x)\,dx\) on the line, and define
\[
 \|g\|_{\dot H^a}^2=\int_{\mathbb R}|\xi|^{2a}|\widehat g(\xi)|^2\,\frac{d\xi}{2\pi}.
\]
For negative order \(-s\) this notation requires a distribution with a Fourier transform given by a function of finite displayed norm. Put \(D\phi=\phi'(0)\), so \(\widehat D(\xi)=-i\xi\).

**Result.** We have \(V_n/b^2\to C_\nu\in(0,\infty)\), with the same number given by each of
\[
\begin{aligned}
 C_\nu
 &=\sup_{0\ne\phi\in C_c^\infty(\mathbb R;\mathbb R)}
 \frac{|\phi'(0)|^2}{\|\phi\|_\infty^2+\|\phi\|_{\dot H^s}^2}\\
 &=\min_{\mu}\left\{\|\mu\|_{\rm TV}^2+\|D-\mu\|_{\dot H^{-s}}^2\right\}\\
 &=\inf_{\substack{\mu=\sum_{k=1}^K c_k\delta_{t_k},\ K<\infty\\
             \sum c_k=\sum c_k t_k^2=0,\ \sum c_k t_k=1}}
 \left\{\Big(\sum_k|c_k|\Big)^2+
 \int_{\mathbb R}\frac{|{-i\xi}-\sum_k c_k e^{-it_k\xi}|^2}{|\xi|^{1+2\nu}}\,\frac{d\xi}{2\pi}\right\}.
\end{aligned}
\]
The minimum is over finite real signed measures on the line. No moment or support restriction on that minimum is needed. The last infimum uses distinct real nodes, and can even be restricted to odd stencils. At any fixed desired accuracy one such finite stencil suffices for all large \(n\). Translate the sites for a slope at any other center.

## Lower bound, uniform in the observed sites

Gaussian regression gives the posterior variance as the minimum over real linear estimators \(\sum_i a_iY_i\) of their mean square error at fixed sites \(x_i\). The error is
\[
 \sum_i a_i^2+\sum_{j\in\mathbb Z}(1+4\pi^2j^2)^{-s}
 \left|2\pi i j-\sum_i a_i e^{2\pi i jx_i}\right|^2.
\]
For any smooth real periodic \(g\), Cauchy–Schwarz applied to the Fourier series of \(g'(0)-\sum_i a_i g(x_i)\) and the remaining term \(\sum_i a_i g(x_i)\) bounds this error below by
\[
 \frac{|g'(0)|^2}{\sum_j(1+4\pi^2j^2)^s|g_j|^2+\sum_i |g(x_i)|^2}.
\]
Take \(g\) to be the periodization of \(\phi(x/h)\) with \(\phi\) from the supremum. For sufficiently small \(h\) the copies have disjoint supports, \(g'(0)=h^{-1}\phi'(0)\), and \(g_j=h\widehat\phi(2\pi jh)\). With \(\xi_j=2\pi jh\), the Fourier term divided by \(n\) is
\[
 h\sum_j (h^2+\xi_j^2)^s|\widehat\phi(\xi_j)|^2\longrightarrow\|\phi\|_{\dot H^s}^2
\]
by rapid decay and locally uniform convergence. The site term divided by \(n\) is at most \(\|\phi\|_\infty^2\). Since \(1/(nh^2)=b^2\), this proves the liminf bound. The bound holds pathwise for the posterior variance after adaptive sampling too. Conditional on independent learner coins, the successive Gaussian likelihoods at the chosen sites give the same posterior covariance formula at each realized transcript.

## Realizing any fixed finite stencil

Use the sites \(ht_k\pmod 1\), discarding zero coefficients, with positive counts \(n_k\) summing to \(n\) and \(n_k/n\to |c_k|/\sum_\ell|c_\ell|\). Rounding down and distributing the remainder achieves this for large \(n\). For \(h^{-1}\sum_k c_k\overline Y_k\) using the site averages, the noise contribution divided by \(b^2\) is \(n\sum c_k^2/n_k\to(\sum |c_k|)^2\). The prior contribution divided by \(b^2\) is
\[
 h\sum_j(h^2+\xi_j^2)^{-s}
 \left|{-i\xi_j}-\sum_k c_ke^{-it_k\xi_j}\right|^2.
\]
The moment identities make the amplitude \(O(|\xi|^3)\) at zero and exactly zero there. On \(0<|\xi|\le1\) the summand without \(h\) is bounded by \(C|\xi|^{6-2s}\), while on \(|\xi|\ge1\) it is bounded by \(C|\xi|^{2-2s}\). The exponents are respectively greater than \(-1\) and less than \(-1\), so the Riemann sums converge to the integral by summing these powers at both ends and using uniform convergence on compact annuli. This proves the limsup bound by the finite infimum.

## Dual representation

For every finite signed measure with finite residual norm, Cauchy–Schwarz gives
\[
 |\phi'(0)|\le \|\mu\|_{\rm TV}\|\phi\|_\infty+
 \|D-\mu\|_{\dot H^{-s}}\|\phi\|_{\dot H^s}
 \le\left(\|\mu\|_{\rm TV}^2+\|D-\mu\|_{\dot H^{-s}}^2\right)^{1/2}
 \left(\|\phi\|_\infty^2+\|\phi\|_{\dot H^s}^2\right)^{1/2}.
\]
One admissible example is \((\delta_1-\delta_{-1})/2\) by the two power bounds just given. A test with nonzero slope gives strict positivity.

Map \(\phi\) to \((\phi,|\xi|^s\widehat\phi)\) in the real Banach space
\[
 C_0(\mathbb R;\mathbb R)\oplus_2 L^2_{\rm sym}(d\xi/(2\pi)),
\]
where the second factor consists of conjugate-symmetric functions viewed as a real Hilbert space. The functional taking that pair to \(\phi'(0)\) has norm equal to the square root of the supremum. Extend it isometrically by Hahn–Banach. Riesz representation on each factor gives a finite real measure \(\mu\) and a vector \(v\) such that
\[
 \phi'(0)=\int\phi\,d\mu+\int |\xi|^s\widehat\phi(\xi)\overline{v(\xi)}\,\frac{d\xi}{2\pi},
 \qquad
 \|\mu\|_{\rm TV}^2+\|v\|_2^2=\text{the supremum}.
\]
The norm formula follows from the Euclidean sum of the component norms. The second term represents the tempered distribution with Fourier transform \(|\xi|^s v\), since this product is locally integrable with polynomially weighted integrability at infinity. Equality on compact smooth tests identifies that distribution with \(D-\mu\), giving the claimed minimum. This argument leaves no distribution at frequency zero unspecified.

## Truncation preserving the low frequencies

We prove that for any such minimizing measure, finite stencils can have residuals converging in \(\dot H^{-s}\) and total variations with limsup at most \(\|\mu\|_{\rm TV}\). This is the step where an uncorrected spatial cutoff might give infinite residual norm.

Choose \(0\le\chi\le1\) smooth and compactly supported, equal to one near zero. At scale \(R>0\) set
\[
 \beta_{0,R}=\delta_0,\qquad
 \beta_{1,R}=(\delta_R-\delta_{-R})/2,\qquad
 \beta_{2,R}=(\delta_R+\delta_{-R}-2\delta_0)/2.
\]
They pair with \((x/R)^\ell\), \(\ell=0,1,2\), to give the Kronecker matrix. Define
\[
 d_{k,R}(r)=\langle r,\chi(x/R)(x/R)^k\rangle,\qquad
 T_R r=\chi(x/R)r-\sum_{k=0}^2 d_{k,R}(r)\beta_{k,R}.
\]
Thus \(T_Rr\) has compact support and zero moments through degree two. By homogeneous duality and scaling,
\[
 |d_{k,R}(r)|\le C R^{-\nu}\|r\|_{\dot H^{-s}}.
\]

**Uniform boundedness.** Under the pushforward \(S_Rr(\phi)=r(\phi(\cdot/R))\), the \(\dot H^{-s}\) norm scales by \(R^{1/2-s}\) and \(T_R=S_R^{-1}T_1S_R\). We need only bound \(T_1\). Write \(p_k(\xi)=\widehat\beta_{k,1}(\xi)\). For \(|\xi|\le1\),
\[
 \widehat{T_1r}(\xi)=\left\langle r,\chi(x)\left(e^{-ix\xi}-\sum_{k=0}^2x^kp_k(\xi)\right)\right\rangle.
\]
The test on the right has its first three Taylor coefficients in \(\xi\) equal to zero by the Kronecker identities. Its \(\dot H^s\) norm is at most \(C|\xi|^3\) by Taylor's theorem in that norm, since its third frequency derivative is uniformly smooth on fixed compact spatial support. Consequently the low-frequency squared norm is bounded by \(C\|r\|_{\dot H^{-s}}^2\int_0^1 u^{6-2s}du\).

On \(|\xi|\ge1\) the three corrections have bounded weighted norms by their total variations and the coefficient bound. To control \(\chi r\), use \(\langle\xi\rangle=(1+\xi^2)^{1/2}\) and
\[
 \langle\xi\rangle^{-s}\le C\langle\xi-\eta\rangle^s\langle\eta\rangle^{-s}.
\]
Young's convolution inequality bounds \(\|\langle\xi\rangle^{-s}\widehat{\chi r}\|_2\) by \(C\|\langle\cdot\rangle^s\widehat\chi\|_1\|r\|_{\dot H^{-s}}\). This suffices at high frequencies and completes the uniform bound.

**Strong convergence.** Functions \(g\) whose Fourier transforms are smooth and compactly supported away from zero are dense in the weighted Fourier norm, by truncation to annuli and smooth approximation there. Such \(g\) are Schwartz with all moments zero. Thus \((\chi(x/R)-1)g\to0\) in \(L^1((1+|x|^3)dx)\) and the coefficients \(d_{k,R}(g)\) decay faster than any inverse power of \(R\). It follows that the weighted total variation \(\int(1+|x|^3)d|T_Rg-g|\to0\). This difference has zero moments through degree two. Taylor's remainder at low frequencies and the total variation estimate at high frequencies give \(\|T_Rg-g\|_{\dot H^{-s}}\to0\). Density and the uniform bound imply \(T_Rr\to r\) in that norm for all \(r\).

Apply this to \(r=D-\mu\). As \(\chi(x/R)D=D\), we have
\[
 T_Rr=D-\mu_R,\qquad
 \mu_R=\chi(x/R)\mu+\sum_{k=0}^2 d_{k,R}(r)\beta_{k,R}.
\]
The compact measure \(\mu_R\) has the required moments, and \(\|\mu_R\|_{\rm TV}\le\|\mu\|_{\rm TV}+O(R^{-\nu})\). For each fixed \(R\), push \(\mu_R\) onto a finite mesh of its compact support and correct the three scaled moments using the same \(\beta_{k,R}\). The pushforward contracts total variation and the correction coefficients tend to zero as the mesh size vanishes. The differences from \(\mu_R\) converge weakly to zero, have uniformly bounded variation on a fixed compact set and exactly vanishing first three moments (degrees zero through two). Their Fourier transforms tend pointwise to zero and are bounded by \(C_R\min(|\xi|^3,1)\). Dominated convergence proves convergence in \(\dot H^{-s}\), completing the equality of the three formulas.

## Consequences for designs

Reflection followed by sign change fixes \(D\) and preserves the objective. Averaging therefore permits odd stencils, and the measure minimizer is uniquely determined and odd by strict convexity of the residual squared norm. For a stencil or measure \(\mu\), write \(A=\|\mu\|_{\rm TV}^2\) and \(B=\|D-\mu\|_{\dot H^{-s}}^2\). Replacing \(\mu\) by \(a^{-1}\) times its pushforward under \(x\mapsto ax\), \(a>0\), changes the objective to \(a^{-2}A+a^{2\nu-2}B\). Thus at the minimizer the noise and prior contributions are \((\nu-1)C_\nu/\nu\) and \(C_\nu/\nu\), respectively. Every finite stencil can also be put in this optimal scale for its shape. A single asymptotically optimal sequence of exact integer designs follows by taking stencils of accuracy \(1/q\), \(q=1,2,\ldots\), and increasing the sample size thresholds so their rounded designs incur at most another \(1/q\) in scaled error for all subsequent sample sizes. The thresholds may also enforce \(h\max_k|t_k|\le1/q\) and \(\min_k n_k\ge q\).

**Uniformity for displaced targets and sites.** Fix an accuracy and take a finite near-optimal stencil with at least three nonzero nodes. This is possible by mixing in an arbitrarily small fraction of another odd stencil on a new pair of nodes. At center \(z\), allow every observation in group \(k\) to be perturbed from \(z+ht_k\) by at most \(\epsilon_n h\), and the slope target \(y\) to lie within \(\epsilon_n h\) of \(z\), where \(\epsilon_n\to0\). The same upper bound on scaled posterior variance holds uniformly. Indeed, in local coordinates \(u_{ki}=(x_{ki}-y)/h=t_k+O(\epsilon_n)\), form the matrix with columns
\[
 M_k=n_k^{-1}\sum_{i=1}^{n_k}(1,u_{ki},u_{ki}^2)^\top .
\]
Change the group coefficients \(c_k\) on three distinct nodes so that \(Mc=(0,1,0)^\top\) exactly. The corresponding minor tends to an invertible Vandermonde matrix, so all changes are \(O(\epsilon_n)\). With these coefficients the group averages have the same limiting noise term. The Fourier amplitude now uses \(n_k^{-1}\sum_i e^{-iu_{ki}\xi}\) in each group. It converges uniformly on compact annuli to the original amplitude after summation with the corrected coefficients, and both power bounds hold uniformly by the exact moment equations and bounded local coordinates. This proves the assertion for the posterior covariance evaluated at each fixed argument of the kernel, simultaneously over the neighborhood. A slope at an unobserved random location depending on the latent path would need its own conditioning argument.

**Local sample count.** Suppose for every fixed \(0<\delta<R\) at most \((p+o(1))n\) observations lie at distances in \([\delta h,Rh]\) from the target, with \(0\le p\le1\). The test supremum is unchanged by restricting to odd functions, since taking the odd part preserves the slope and contracts both norms. In the lower proof use \(R\) covering the support and bound the site term divided by \(n\) by \((p+o(1))\|\phi\|_\infty^2+\sup_{|x|\le\delta}|\phi(x)|^2\). Letting \(\delta\downarrow0\) eliminates the last term. Replacing \(\phi(x)\) by \(\phi(x/a)\) with \(a=p^{-1/(2\nu)}\) gives the scaled liminf \(p^{-(\nu-1)/\nu}C_\nu\) as a lower bound when \(p>0\). For \(p=0\) the scaled liminf is infinite by taking \(p\downarrow0\) in these bounds. In particular a positive fraction of samples at distances \(o(h)\) creates a strict penalty.

**Necessary limiting sampling distribution.** Let \(\mu_*\) be the unique minimizer. For any sequence of designs attaining \(C_\nu\) asymptotically, the empirical law of the signed site offsets \(t_i=x_i/h\), with \(x_i\) represented in the centered unit interval, converges weakly to \(|\mu_*|/\|\mu_*\|_{\rm TV}\).

To see this, take the optimal regression coefficients \(a_i\), put \(c_i=ha_i\) and write the scaled risk as \(A_n+B_n\), with \(A_n=n\sum_i c_i^2\) the noise term. Along a further subsequence of any subsequence, take limits \(A_n\to A\), \(B_n\to B\), and weak-star limits on \(C_0\) of \(\mu_n=\sum_i c_i\delta_{t_i}\) and \(\rho_n=\sum_i|c_i|\delta_{t_i}\), denoted by \(\mu,\rho\). This uses \(\rho_n(\mathbb R)\le\sqrt{A_n}\) and separability of \(C_0\). We have \(|\mu|\le\rho\) and \(\rho(\mathbb R)\le\sqrt A\). Applying just the Fourier part of the lower bound to the periodized test gives
\[
 |D\phi-\mu(\phi)|\le \sqrt B\,\|\phi\|_{\dot H^s}.
\]
The same extension and representation argument on the Hilbert factor alone gives \(\|D-\mu\|_{\dot H^{-s}}^2\le B\). Since \(A+B=C_\nu\), equality holds in both norm bounds and \(\mu=\mu_*\), \(\rho=|\mu_*|\). In particular \(\sum_i|c_i|\to\sqrt A>0\), so no mass of \(\rho_n\) escapes and it converges weakly on bounded continuous functions. Finally
\[
 \sum_i\left||c_i|-\frac{\sum_j |c_j|}{n}\right|
 \le \left(A_n-(\sum_i |c_i|)^2\right)^{1/2}\longrightarrow0 .
\]
Thus the empirical sampling law has the claimed limit on every extracted subsequence, proving convergence.
