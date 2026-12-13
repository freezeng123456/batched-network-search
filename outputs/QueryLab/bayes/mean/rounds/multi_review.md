# Independent stress test of the multistage mean coefficient

I reviewed [MULTISTAGE.md](MULTISTAGE.md) at SHA-256 cb7094e830b2b25874b3e8dd454d6e79d958e2d40de391d0e27d0c3ec2c0527e, including the localization and clipping arguments in [twobatch_constant.md](twobatch_constant.md) and the insurance estimate in [UPPER.md](UPPER.md). Equation numbers below follow MULTISTAGE. This is an internal mathematical review.

**Verdict.** I found no counterexample to (1) for fixed \(d,\nu,m\), the unit periodic torus, independent field, noise and randomization, a hard pathwise total of T visits, and \(a_{m-1}<1/(2\nu)\). The strongest vulnerabilities I tested were post hoc choice of batch sizes, posterior inference at a random critical point, old samples piling up at the new scale, and boundary mass in (6). The proof survives. Below is a direct proof of (6) avoiding random-measure subsequences, followed by a strengthening. Every asymptotically optimal policy must have \(\tau_i\to w_i/\gamma\) in probability, even with data-dependent batch sizes. Minimizing a product pointwise gives a sufficient split. Necessity also needs control of the lower tail of the random weight on the excess cost.

## Filtration, conditional law and transport

* Expose independent original seeds at time zero. Let \(\mathcal F_{j-1}\) include all readings through \(j-1\), including analyst readings. Let \(\mathcal G_j\) also include the independent new analyst location coins. Both designs in stage j are \(\mathcal G_j\)-measurable. Its conditional field law equals the one given \(\mathcal F_{j-1}\). After observing the new responses the field is conditionally Gaussian with the usual fixed-design covariance evaluated at all observed locations. This follows one batch at a time by conditioning before each regression. Conditioning on the random design alone would generally be invalid.
* Given \(\mathcal G_j\), the innovation of the posterior mean gradient at \(z_{j-1}\) is centered Gaussian with covariance \(S_{j-1}(z_{j-1})-S_j(z_{j-1})\). Thus it is \(O_P(b_{j-1})\), by tightness at the previous stage. Both fitted maximizers are consistent from the first grid. Integrating the new fitted Hessian between them yields their \(O_P(b_{j-1})\) separation. The integral tends to \(-A\), invertible almost surely.
* The additional samples collapse the posterior gradient variance uniformly on fixed preceding windows. There are polynomially many cells, each with expected count bounded below by a positive multiple of \(h_j^{-2\nu}\). For any x in a protected window, averaging near the nodes of a quadratic unisolvent pattern and using the averaged monomial rows keeps the inverse interpolation matrix bounded. Taylor error and averaged independent noise are both \(O(h_j^\nu)\) in rms, hence \(O(b_j)\) for gradients. This is a deterministic covariance comparison once sites are given. At the transcript-measurable \(z_j\) the true gradient conditionally has mean zero, giving \(|X-z_j|=O_P(b_j)\) by integration of the true Hessian.
* For any realized design the rms difference of residual gradients at x and y is at most \(c_T|x-y|\), where \(c_T=O(h_1^{\nu-2})\to0\) by the initial grid. Apply this deterministic estimate at the realized pair \(z_j,X\). On \(|X-z_j|\le Lb_j\) and \(\|U_j(z_j)\|\le K\), the operator norm of the change in U is at most \(2\sqrt K c_TL+c_T^2 L^2\), allowing a dimension factor in \(c_T\). This argument takes no conditional Gaussian law at the latent X. Tightness of precision at X comes from the preceding TV approximation applied to level sets of precision, which are known before the responses. The final section below gives a bound uniform in the analyst fraction after taking limits.
* For the conditional TV step, write \(f=\bar f_j+R+k^\top Z\) given \(\mathcal F_j\), where \(Z=S_j(z_j)^{-1/2}\nabla f(z_j)\) is standard normal, R independent of Z, and \(\nabla R(z_j)=0\). Cauchy–Schwarz bounds \(\|D^2 k\|_\infty\le O(c_T)\) even if the gradient covariance is small. In scaled coordinate t the matrix \(\nabla k(z_j+b_jt)/b_j\) differs in \(C^1\) on fixed balls by \(o(1)\) from \(U_j(z_j)^{1/2}\). Similarly \(\nabla(\bar f_j+R)(z_j+b_jt)/b_j\) differs by \(o_P(1)\) in \(C^1\) from \(-B_jt\), by consistency and the modulus of the true Hessian. On compact spectral restrictions, solving the critical point equation for Z gives an injective map close in \(C^1\) to \(U_j(z_j)^{-1/2}B_j t\). The event of this closeness depends only on data and R. The density of the critical point in that ball follows by a change of variables. The measure of the maximizer restricted to the ball is dominated by this critical-point measure, with discrepancy at most the probability of a maximizer outside. Integrating over R, exhausting balls by tightness, and applying Markov justifies the conditional TV claim. The argument needs no rate for TV because the moving losses are clipped first.

## A direct proof of (6) with no compactness of random designs

Fix \(\varepsilon>0\) and a stage \(j\ge2\). Keep joint weak limits only of the finite-dimensional variables in (5), the fractions and curvature. Write \(b=b_{j-1}\), \(\ell=h_j/b\), \(Y=(X-z_{j-1})/b\), and \(\mu=T^{-1}\sum_{i\le\text{end of }j}\delta_{(x_i-z_{j-1})/b}\), using centered lifts. Let \(a(y)=\operatorname{tr}(U_j(z_{j-1}+by)^{-1})/d\) and \(p(y)=\det(U_j(z_{j-1}+by))^{1/d}\). All are pre-response quantities except Y. On fixed bounded windows lifts do not cross the boundary eventually. We have \(\ell\to0\), \(h_j^{2\nu}\ell^d=1/T\).

Fix a symmetric, nonnegative smooth convolution kernel K of integral one supported in a ball of radius \(\delta>0\) in y, and put \(q=K*\mu\). Smooth (2) against K. For a fixed coordinate test g the observation term becomes
\[
 \frac1T\sum_i\int g(t)^2 K(y-y_i+\ell t)\,dt
 =q(y)\|g\|_2^2+O_{K,g,m,\varepsilon}(\ell).
\]
This error is deterministic and uniform in y and the designs. Also \(0\le q\le(1+m\varepsilon)\|K\|_\infty\). At any fixed density u in that compact interval the infimum of the limiting coordinate test cost is \(C^{-1}u^{2\alpha}\), including zero by approximation from positive u. For any \(\lambda>0\), each u admits a compact smooth test with cost strictly below \(C^{-1}(u+\lambda)^{2\alpha}\). By continuity choose a finite family and retain a uniform positive margin by compactness. Consequently for all sufficiently large T,
\[
 K*a\le C^{-1}(q+\lambda)^{2\alpha},
 \qquad K*(p^e)\ge (K*a)^{-e}\ge C^e(q+\lambda)^{-w},
 \quad w=2\alpha e .
\]
The middle comparison uses \(p\ge1/a\) and convexity.

Let W be a bounded cube and \(W^+\) its closed \(\delta\)-enlargement. With probability tending to one, \(p^e\le M\) throughout \(W^+\) for a deterministic M depending on the window and fixed augmentation. This event is pre-response. Use \(F(t)=\min(M,t^e)\). The transfer \(F(P_j)=F(p(Y))+o_P(1)\) is bounded. For each multiplier in (6), using \(B_{j-1}\) for A, its weighted expectation is bounded below, up to \(o(1)\), by the weighted expectation of \(\int_{W^+}\phi_V(y)F(p(y))\,dy\), where \(V=V_{j-1}\). This uses TV only on a bounded integrand. Put \(l_\delta(y)=\inf_{|v|\le\delta}\phi_V(y+v)\). On the good event,
\[
 \begin{aligned}
 \int_{W^+}\phi_V F(p)
 &\ge\int_W l_\delta(y)\,[K*(p^e)] (y)\,dy\\
 &\ge C^e\left(\int_W l_\delta(y)^{1/(1+w)}\,dy\right)^{1+w}
          \big(\tau_j+\varepsilon+\mu_{\rm old}(W^+)+\lambda |W|\big)^{-w}.
 \end{aligned}
\]
The first step is Fubini, the second is Hölder and \(\int_W q\le\mu(W^+)\). The right side is bounded by \(C^e |W|^w\varepsilon^{-w}\), since \(l_\delta\le\phi_V\). Thus dropping the exceptional event incurs \(o(1)\).

For old locations through \(j-1\), condition on \(\mathcal G_{j-1}\) when they are already chosen. Each ball of radius \(L b_{j-1}\) around such a site has conditional mass at most \(O_L((b_{j-1}/b_{j-2})^d)\) on compact restrictions of \(V_{j-2}\), plus the same TV error, with boundedly many copies at a seam. For \(j=2\) use Haar uniformity instead. Sum with weight \(1/T\) per point, then use Markov. The \(O_P(b_{j-1})\) difference between X and \(z_{j-1}\) gives \(\mu_{\rm old}(W^+)=o_P(1)\). No independence of the earlier locations and \(z_{j-1}\) is assumed.

Pass to the finite-dimensional weak limit for each fixed window and smoothing parameters. The displayed bound is continuous at positive V. Take \(\lambda\downarrow0\), \(\delta\downarrow0\) and then \(W\uparrow\mathbb R^d\). The clipped left side was bounded above by the desired untruncated limit expectation throughout. Monotone convergence gives (6) with \(L(w)(\det V)^{w/2}\), as claimed. The first stage only needs the whole-torus integrated precision bound and independence of Haar X, A and the first design.

The original vague-limit argument is also viable. A Skorokhod representation need preserve only deterministic relations and converging scalar integrals. The TV comparison must be made in the original law. If using almost sure eventual protection of a countable list of windows, pass to a further subsequence on which their failure probabilities are summable. The smoothing argument bypasses this detail, random boundary mass and escape of designs to infinity.

## Placement and the adaptive budget recursion

With \(r_T=\sqrt{b_{m-1}b_m}\), the old-mass estimate at the last measurement gives \(o_P(T)\) old locations in \(B(z_m,r_T)\). It still applies because \(r_T/b_{m-1}\to0\) and \(|X-z_m|=O_P(b_m)=o_P(r_T)\). The final list and all inner-ball indicators are \(\mathcal F_m\)-measurable. The probability that an outer visit has loss at most \(MT^{-\gamma}\) tends to zero for each fixed M by uniqueness, positive curvature and \(r_T^2 T^\gamma\to\infty\). Taylor comparison in the inner ball has relative error \(o_P(1)\) on compact spectral restrictions and bounded error after clipping. In the \(B_m^{1/2}\) coordinates the Gaussian covariance has determinant \(P_m^d/\det B_m\). This gives the factor \(P_m(\det A)^{-1/d}\). The safety centers from the two-batch converse keep the effective list size at least \(\eta T\) even when the final batch is empty. First take the horizon limit on compact positive spectra, then remove clipping there and finally exhaust the spectra. Nonnegative cutoffs suffice in (8).

To see what survives optimization, let
\[
 c_j=\tau_j+\varepsilon\quad(j\le m),\qquad c_{m+1}=\tau_{m+1}+\eta,\qquad
 s_j=\sum_{i=j}^{m+1}c_i,\qquad W_j=\sum_{i=j}^{m+1} w_i,\qquad
 H_j=\prod_{i=j}^{m+1}(W_j/w_i)^{w_i}.
\]
These are limit variables. Since total spending is T pathwise, \(s_{j+1}=1+m\varepsilon+\eta-\sum_{i\le j}c_i\) has a pre-response representative at j. This point would fail with an expected budget only. For \(x\in(0,1)\), put
\[
 R_j(x)=\left(\frac{w_j/W_j}{x}\right)^{w_j}
        \left(\frac{W_{j+1}/W_j}{1-x}\right)^{W_{j+1}} .
\]
It is at least one, uniquely minimized at \(w_j/W_j\), and
\[
 H_{j+1} c_j^{-w_j}s_{j+1}^{-W_{j+1}}
   = H_j s_j^{-W_j} R_j(c_j/s_j).
\]
After (6) at j the multiplier on this cost contains the power \(e_{j-1}=dw_j/2\) of \(P_{j-1}\). Only after replacing R by one in this part is the remaining factor known before the preceding responses. Keep the difference as a nonnegative excess. Define
\[
 r_j^*=\frac1d+\sum_{i=\max(2,j)}^m w_i,\qquad
 k_j=\frac{Z_d}2 H_j\prod_{i=j}^m C^{e_i}\prod_{i=\max(2,j)}^m L(w_i),
 \qquad
 G_j=(\det A)^{-r_j^*}
 \begin{cases}
 P_{j-1}^{e_{j-1}},&j\ge2,\\
 1,&j=1.
 \end{cases}
\]
At \(j=1\) use (7) and independence of A and the first fraction. Bounded truncations from below justify every nonnegative multiplier. If \(K_*\) denotes (1), iterating gives the stronger lower bound along each joint convergent subsequence,
\[
 \liminf T^\gamma E D
 \ \ge\ K_*(1+m\varepsilon+\eta)^{-\gamma}
 +\sum_{j=1}^{m} k_j E\!\left[G_j s_j^{-W_j}\{R_j(c_j/s_j)-1\}\right].
 \tag{A}
\]
In particular the placement fraction need never be conditioned on a future response. Random future fractions disappear through their remaining sum.

## Why asymptotic optimality forces all fractions

We need a lower-tail estimate uniform in the family of all limit laws at fixed \(0<\varepsilon\le1\). Here the order is first \(T\to\infty\) for each fixed \(\varepsilon\), then \(\varepsilon\downarrow0\). No uniform finite-horizon TV claim is needed.

At stage one, \(E[P_1^{-1}]\) in each limit is bounded by a common constant, by the integrated precision test at Haar X and bounded truncation before transport. For \(j\ge2\) put
\[
 q_{j-1}=\sup_y\phi_{V_{j-1}}(y)
   =(2\pi)^{-d/2}\det(B_{j-1}) P_{j-1}^{-d/2}
\]
on good spectra, with consistent positive fallbacks. Use a continuous cutoff \(\chi_K(q)\) equal to one for \(q\le K\), vanishing for \(q\ge K+1\), between zero and one. For each fixed N, transfer \(\chi_K(q_{j-1})\min(N,a(Y))\) by conditional TV to the Gaussian on the centered lift cube, extending the integrand by zero outside. Integrate (2) with one fixed test per coordinate. The prior term is bounded absolutely, and each observation contributes at most \(q_{j-1}\|g\|_2^2/T\) by periodic integration on the cube. Hence, passing to the limit and transporting from X to \(z_j\),
\[
 E\left[\chi_K(q_{j-1})\min(N,P_j^{-1})\right]
 \le C_0\{1+(1+m)(K+1)\}.
\]
Here \(P_j^{-1}\le\operatorname{tr}(U_j^{-1})/d\), and truncation extends continuously to singular matrices by value N. Let N increase. Tightness of \(\det A\) and inverse tightness at stage \(j-1\) give uniform tightness of \(q_{j-1}\). First choose K large, then use Markov on \(q_{j-1}\le K\). Inductively \(P_j^{-1}\) is tight uniformly over all these limits. In particular each \(G_j\) has a uniformly negligible lower tail, since \(\det A\) has a fixed finite law.

Take any weak subsequential limit of the original fraction vector for an asymptotically optimal sequence. For each positive pair of slacks, further subsequences give joint limits with that same fraction marginal. By (A) each excess expectation is at most \(K_*\{1-(1+m\varepsilon+\eta)^{-\gamma}\}/k_j\). Since \(s_j\le1+m\varepsilon+\eta\), the uniform lower-tail bound just proved implies \(R_j(c_j/s_j)\to1\) in probability as both slacks vanish. These ratios depend on the fixed marginal of the fractions only. Strict minimization with divergence at both endpoints therefore gives \(c_j/s_j\to w_j/W_j\) in probability. The exact identities
\[
 \frac{c_j}{s_1}=\frac{c_j}{s_j}\prod_{i<j}(1-c_i/s_i),\qquad
 \frac{c_{m+1}}{s_1}=\prod_{i\le m}(1-c_i/s_i)
\]
give \(\tau_i=w_i/\gamma\) almost surely in that marginal. Every subsequential marginal is this point mass, proving convergence in probability of the original fractions.

## Remaining scope checks

For the upper bound I checked that the independent current design gives (4) in probability on compact spectral and displacement windows. Its variance is \(O(h_j^{2\nu})\) for a fixed compact test. For the old contribution it is important to truncate the compact-test integral at one before TV transfer, as the draft already does. The limiting weighted conditional expectation uses the Gaussian displacement given the previous fitted parameters. Including A is legitimate through \(B_{j-1}\to A\). No finite-T moment identity for the main policy is required. At fixed positive backup fraction, the small-gradient count and dyadic copies in UPPER give a \(1+\delta\) moment since \(\gamma\le 2/d+(\nu-1)/\nu<2\). Parallel backup cannot increase the best-visit gap. Thus removing clipping before letting the backup fraction vanish is justified.

The determinant exponent is \(1/d+2a_{m-1}<1/d+1/\nu<1\), so one-point critical-point integration leaves a positive power of the absolute determinant. For \(m=1\), (A) reduces to the usual two-factor loss. At equality \(a_{m-1}=1/(2\nu)\), the smoothing error \(O_{K,g}(\ell)\) no longer goes to zero. Neither this review nor the displayed lower bound covers that boundary, a growing number of rounds, or an expected-only total budget.
