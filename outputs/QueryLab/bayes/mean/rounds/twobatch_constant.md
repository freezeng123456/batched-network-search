# The exact price of two batches

On the volume-one flat torus of dimension \(d\ge2\) use the centered real Gaussian field with covariance \((I+\Delta)^{-s}\), \(s=\nu+d/2\), \(2<\nu<3\), and the nonnegative Laplacian. Each visit has fresh independent \(N(0,1)\) error. The first list is chosen before any data and the second is chosen after seeing the whole first batch. Repetitions count. Loss D is the continuum maximum minus the best **true** value at any of the T visits. Random coins are independent of the field and errors. The result concerns Bayes risk with unrestricted computation.

Write
\[
 X=\arg\max f,\quad A=-D^2f(X),\quad h=T^{-1/(2s)},\quad
 a=\frac{\nu-1}{2s},\quad b=h^{\nu-1}=T^{-a},\quad r=bT^{-1/d}.
\]
Define \(d\lambda=d\xi/(2\pi)^d\), and let \(J_d\) be the limiting squared-distance quantization coefficient for a uniform unit cube. Set
\[
 C=\int_{\mathbb R^d}\frac{\xi_1^2}{1+|\xi|^{2s}}\,d\lambda,\qquad
 Z_d=2\pi J_d(1+2/d)^{(d+2)/2},\qquad H=E[(\det A)^{-1/d}].
\]
Equivalently, polar integration gives \(C= |\mathbb S^{d-1}|\pi/[d(2\pi)^d(2s)\sin(\pi(d+2)/(2s))]\). Here C is a **global first-batch** gradient variance constant. It comes from averaging the design information over all target locations.

**Result.** For any prescribed deterministic first count \(n/T\to p\in(0,1)\),
\[
 \lim_{T\to\infty}\inf_{\pi:\,|D_1|=n}\frac{E D}{r^2}
       = \frac{Z_d}{2} C H\ p^{-2a}(1-p)^{-2/d}.                     \tag{1}
\]
The limit diverges at either endpoint. The unrestricted answer is (1) at the unique split
\[
                      p_* = \frac{ad}{1+ad}.
\]
A regular lattice in batch one attains this answer, with only second-batch slots reserved for insurance. Every sharp design is uniform even at bandwidth h in the following averaged sense. For each continuous compactly supported \(v\) on \(\mathbb R^d\),
\[
 \int_{\mathbb T^d}\left|
  \frac{1}{T h^d}\sum_{i\le n}v((x_i-x)/h)-p\int v(t)\,dt
 \right|dx\ \longrightarrow\ 0 .                                    \tag{2}
\]
Use centered lifts or periodization. For randomized designs take expectation also over coins. At the unrestricted optimum the random first fraction must converge in probability to \(p_*\). Sections 6–7 give the proof and a converse to (2) allowing replacement of \(o(T)\) visits to control rare failures. In particular, weak convergence of the original empirical probability to Haar measure alone is insufficient.

We use the regularity and nondegeneracy facts from [the model](../problem.md). The curvature argument in [the insurance analysis](../INSURANCE.md) gives \(0<H<\infty\). In brief the local gradient change of variables at X bounds the inverse least-curvature moment by an integral over fixed-point Hessians weighted by their absolute determinant. This weight cancels the inverse least singular value, leaving a polynomial under a Gaussian density. The joint jet is nonsingular by smooth prescribed jets. Stationarity and uniqueness imply that **X is Haar independent of A** by translating the path and averaging. This independence is used only with designs fixed before the data.

## 1. Integrated information from a nonadaptive list

For a deterministic list \(D_1\) of n visits let \(S(x)\) be the posterior gradient covariance at x and write
\[
 U(x)=S(x)/b^2,\qquad P(x)=U(x)^{-1},\qquad
 M_x=\frac1{Th^d}\sum_{i\le n}\delta_{(x_i-x)/h}.
\]
These covariance and design measures depend on the list alone. For a real smooth compact test g on \(\mathbb R^d\), use the periodization \(g_{x,h}(z)=g((z-x)/h)\). The posterior precision inequality gives
\[
 \nabla g(0)^\top P(x)\nabla g(0)
 \le F_x(g):=h^{2\nu}\|g_{x,h}\|_{H^s(\mathbb T^d)}^2+\int g^2\,dM_x. \tag{3}
\]
Indeed, pair the error in estimating \(u^\top\nabla f(x)\) by any linear combination of observations against a Cameron–Martin test and its vector of observation-site values. Cauchy–Schwarz bounds the squared directional derivative of the test by that error variance times the sum of squared norms. Minimize over coefficients by Gaussian regression, then optimize over u. Arbitrary jet tests also give positive definiteness. For any fixed compact support and sufficiently small h the periodic copies do not overlap. Applying this to the periodized test and multiplying by \(h^2 b^2=h^{2\nu}=1/(Th^d)\) yields (3).

Use Fourier transform \(\widehat g(\xi)=\int e^{-it\cdot\xi}g(t)dt\). The first term in (3) is independent of x and tends by Riemann sums to \(\int |\xi|^{2s}|\widehat g|^2 d\lambda\). The second averages exactly to \((n/T)\int g^2\). If \(n/T\to p>0\), minimize the limiting sum
\[
 F_p(g)=\int (|\xi|^{2s}+p)|\widehat g|^2 d\lambda
\]
subject to \(\nabla g(0)=e_j\). The infimum is \(1/C_p\), where
\[
 C_p=\int \frac{\xi_j^2}{|\xi|^{2s}+p}d\lambda=Cp^{-2a},\qquad
 \widehat g_{p,j}(\xi)=\frac{-i\xi_j}{C_p(|\xi|^{2s}+p)}.
\]
This follows by Cauchy–Schwarz and reflections. The displayed minimizer belongs to \(H^s\), which controls first derivatives continuously. Compact smooth functions are dense, and gradients can be corrected exactly using fixed compact jet tests. Thus for every design sequence
\[
 \limsup_T\int \mathrm{tr}(P(x))/d\,dx\le 1/C_p.                       \tag{4}
\]
By harmonic-geometric means and Jensen,
\[
 \int (\det U(x))^{1/d}dx
 \ \ge\ \int\frac{d}{\mathrm{tr}P(x)}dx
 \ \ge\ \left(\int\mathrm{tr}P(x)/d\,dx\right)^{-1}.                \tag{5}
\]
No regularity of the list is needed. In particular (4) controls very small eigenvalues of U **in probability at a Haar point**, even for highly clustered lists.

## 2. A grid gives uniform posterior bounds

For a regular \(m^d=N\sim cT\) grid with \(c>0\), uniformly in x,
\[
 S_{\rm grid}(x)/b^2=C_c I+o(1).                                      \tag{6}
\]
The posterior pointwise variance for each derivative of order \(j=0,1,2\) is \(O_c(h^{2(\nu-j)})\). These upper bounds remain true when arbitrary additional sites are included.

Here is a Fourier check. Write \(q_k=(1+4\pi^2|k|^2)^{-s}\). On the centered open frequency block \(|k|_\infty<m/2\), estimate each Fourier coefficient by its noisy grid Fourier coefficient times \(Nq_k/(1+Nq_k)\). Discard frequencies outside the block, including Nyquist boundaries. For an order-j derivative, the in-block signal plus noise error variance is the sum over the block of the squared derivative multiplier times \((q_k^{-1}+N)^{-1}\). The remaining signal is independent of the in-block signal and noise. Its discarded derivative has variance \(O(m^{2j-2\nu})\). Its aliases in the estimator have variance at most \(C m^{2j}\sum_{|k|_\infty\ge m/2}q_k=O(m^{2j-2\nu})\), because each omitted mode feeds at most one retained mode and shrinkage factors are bounded by one. The two omitted contributions can be dependent, so use the squared triangle bound. These calculations use orthogonality of the complex Fourier modes in the conjugate covariance and symmetric weights for a real estimate. Since \(m h\to\infty\), both orders are negligible. Extending the in-block sum to all frequencies and using \(\xi=2\pi h k\) gives the stated derivative orders, with \(C_c I\) for the leading gradient upper bound by reflections and permutation symmetry. Riemann tails are integrable since \(j<\nu\).

For the reverse gradient bound use (3) at every x. Each compact test integral against the grid measure \(M_x\) converges to \(c\int g^2\) uniformly by the mesh \(1/(mh)\to0\). Rotate the optimizing test to any fixed unit direction and use a finite net, or combine the coordinate trace bound on P with the spectral upper bound on U. This proves (6).

For any list containing this grid, \(\|f-\bar f\|_{C^2}=o_p(1)\) for the posterior mean \(\bar f\). Indeed, conditional residual derivative increments have variances bounded by the prior ones by Gaussian projection. Their moments of fixed high order give tight equicontinuity by the Hessian increment bound and the usual continuity criterion. The pointwise variance bounds give convergence on every fixed net. All estimates here are uniform over lists with the stated grid fraction.

## 3. Transport to the maximum and posterior localization

Suppose the observed list includes the grid of §2 and has total size \(O(T)\). Let w maximize \(\bar f\), \(B=-D^2\bar f(w)\), with measurable ties and arbitrary fallbacks on failed positive definiteness. Compactness, pathwise uniqueness and consistency give \(w-X=o_p(1)\), \(B-A=o_p(1)\). The true gradient at w, conditional on the transcript, is centered Gaussian with covariance \(S(w)\preceq C' b^2 I\), since the gradient of the posterior mean vanishes at w. Integrating the true Hessian on the segment to X gives
\[
                  w-X=O_p(b).
\]
There is no independence assumption about w and X in this argument. Inverting the integrated Hessian is harmless in probability since it converges to \(-A\prec0\).

The posterior residual Hessian pointwise standard deviations are bounded uniformly by \(C'h^{\nu-2}\). Integrating along a deterministic segment and using Cauchy–Schwarz for covariance differences gives, for all x,y,
\[
 \|U(x)-U(y)\|\le C' h^{\nu-2}|x-y|/b.
\]
Hence \(U(w)-U(X)=o_p(1)\). The spectra and inverse spectra of \(B,U(w)\) are tight by (4), the uniform upper bound, and X uniform independent of the preassigned list. This step permits information estimates at X despite evaluating a posterior law at w.

For clarity the conditional approximation needed below is
\[
 Y=B^{1/2}(X-w)/b,\qquad
 \Gamma=B^{-1/2} U(w) B^{-1/2},\qquad
 d_{\rm TV}(\mathcal L(Y\mid\text{transcript}),N(0,\Gamma))=o_p(1).   \tag{7}
\]
It applies to the **entire list of second-batch decisions at once**. Here and below use local lifts at w. We give the argument from [the continuous-location lemma](../../tolerance/DENSE.md#3-what-is-needed-from-the-posterior-analysis) to specify the hypotheses. Conditional on the data, write \(f=\bar f+R+k^\top Z\), where \(Z=S(w)^{-1/2}\nabla f(w)\sim N(0,I)\), \(k(z)=\mathrm{Cov}(Z,f(z)\mid\text{data})\), and R is independent of Z with \(\nabla R(w)=0\). Pointwise residual bounds give \(\|k\|_{C^2}=o(1)\), by Cauchy–Schwarz. Consequently \(\|R\|_{C^2}=o_p(1)\). With J having columns \(\nabla k_j\), one has \(J(w)=S(w)^{1/2}\).

On any fixed ball in \(t=(z-w)/b\), the critical-point equation is
\[
 Z=-[J(w+bt)/b]^{-1}\nabla(\bar f+R)(w+bt)/b.
\]
On compact spectral restrictions the right-hand map is \(o_p(1)\) in \(C^1\) from \(U(w)^{-1/2}Bt\). This uses the vanishing Hessian of k, tight continuity modulus of \(D^2\bar f\), and zero gradient of \(\bar f+R\) at w. Thus on events measurable given R and data the map is injective on the convex ball by the derivative bound. The change-of-variables density of a critical point there, obtained by multiplying the Gaussian density at the map by its absolute Jacobian, is close in \(L^1\) to that of the linear map's inverse applied to Z. A maximizer in the ball must be that critical point. The difference of the two subprobabilities costs at most the probability of a maximizer outside, which tends to zero as the ball grows by tightness of \((X-w)/b\). Integrate over R, exhaust the ball and spectral restrictions, and use boundedness and Markov. The linear change by \(B^{1/2}\) yields (7). Weak convergence alone would not justify quantizing at a mesh tending to zero.

## 4. Lower bound with the first visits counted

Freeze a deterministic first list with \(n/T\to p\in[0,1]\). Include independent policy coins in the conditioning. Augment the analyst's first transcript by a grid of \(\sim\epsilon T\) additional readings, for fixed \(\epsilon>0\). The original second decisions remain measurable, and the extra sites do not score. There is no conditioning on any second-batch responses. Use §§1–3 with total fraction \(p+\epsilon\) and denote the augmented covariance by \(U^\epsilon\).

Count K original visits within \(\sqrt b\) of w. There are at most \(T-n\) second visits. On \(|w-X|\le\sqrt b\) the number of inner first visits is bounded by the number within \(2\sqrt b\) of X, whose expectation is \(O(Tb^{d/2})\) by independence of the first design. Thus \(K/T\le 1-p+o_p(1)\). Outside the inner ball all visits have gaps greater than \(Mr^2\) with probability tending to one for every fixed M, by local quadratic growth and the positive gap away from the unique maximum. On the inner ball Taylor expansion at X and Hessian continuity give the relative comparison with \(B\) uniformly, after spectral restriction. Transform the inner visits to \(P_0=\{B^{1/2}(z-w)/b\}\), with distance to an empty set infinite. Then
\[
 D/r^2\ge \tfrac12\min(M,T^{2/d}\mathrm{dist}(Y,P_0)^2)-o_p(1).
\]
The bounded comparison passes to lower limits of expectations even without moment bounds.

Use the [Gaussian quantization and clipping bound](../SHARP.md#1-gaussian-quantization-and-a-bounded-comparison). For a centered Gaussian with covariance \(\Gamma\) in any compact positive spectral range, its optimal k-point squared error times \(k^{2/d}\) tends uniformly to \(Z_d(\det\Gamma)^{1/d}\) by Zador's theorem and linear transport. For every \(\eta>0\) append \(\lceil\eta T\rceil\) safety centers covering standard coordinates t within \(C_d(\eta T)^{-1/d}(1+|t|)^2\), then transform by \(\Gamma^{1/2}\). Such a list follows by allocating geometrically decreasing counts to dyadic balls. The enlarged error after scaling is at most the clipped old error plus the tail of an integrable polynomial envelope above M. Thus conditional expectation of the clipped expression, before the factor \(1/2\), is bounded below by
\[
 \frac{Z_d(\det\Gamma)^{1/d}}{(K/T+\eta)^{2/d}}-o_T(1)-e_\eta(M),
 \qquad e_\eta(M)\to0.
\]
Equation (7) justifies replacing the conditional law for each fixed M. Spectral restrictions can be made transcript-measurable. To pass to the limit observe that
\[
 (\det\Gamma)^{1/d}=
 (\det A)^{-1/d}(\det U^\epsilon(X))^{1/d}+o_p(1).
\]
The product on the right is uniformly integrable for fixed \(\epsilon\), since \(U^\epsilon\) is bounded by §2 and H is finite. On any fixed restriction the left side is bounded. Therefore replacing the left side there costs \(o(1)\) in expectation, and removing restrictions on the right costs arbitrarily little. Take the horizon limit, then M to infinity, then exhaust spectral bounds. Independence of X and A yields
\[
 \liminf_T ED/r^2
 \ \ge\ \frac{Z_d H}{2(1-p+\eta)^{2/d}}
 \liminf_T\int(\det U^\epsilon(x))^{1/d}dx
 \ \ge\ \frac{Z_d H C_{p+\epsilon}}{2(1-p+\eta)^{2/d}}.              \tag{8}
\]
This is valid on **every subsequence**, with fixed positive \(\epsilon,\eta\). Send both to zero. The endpoints follow as well. Compactness of the possible first fractions and the unique minimizer give the unrestricted lower bound. Independent randomization cannot reduce an infimum of mean losses.

## 5. Attainment and uniform integrability

Use an \(m^d\) grid, \(m=\lfloor n^{1/d}\rfloor\), and fill the remaining \(o(T)\) first slots arbitrarily. Use only the grid for the posterior, giving \(U(w)\to C_p I\) uniformly. Fix \(0<\rho<1-p\). Reserve \(\lfloor\rho T\rfloor\) second slots for a backup and use the other \(k\sim(1-p-\rho)T\) for main placements.

**Backup using the same first grid.** The [log-free moment bound](UPPER.md), for \(R=2\), gives \(\|D_{\rm ins}/r^2\|_q\le C_{p,\rho}\) for some \(q>1\) since \(\gamma=2/d+2a<2\). Its first fits can all be replaced by the same posterior gradient \(\nabla\bar f(z)\) from the grid. Here is why this does not require additional first slots. For \(W=1,2,4,\dots\) use effective size \(n_W=\lfloor c\rho T W^{-u}\rfloor\) until below a fixed minimum, with \(u>1+d\delta\) and \(q u\gamma<v<2\) for small \(\delta>0\). On a lattice of mesh \(s_W\asymp n_W^{-1/d-a}\), retain centers with predicted gradient norm at most \(\tau_W=C_0 W^\delta n_W^{-a}\). Skip this copy if the number exceeds \(\lceil W(\tau_W/s_W)^d\rceil\), otherwise visit them all. The counts sum to at most \(\rho T\) for c small.

At every deterministic center the estimates are jointly centered Gaussian with f and their rms error is at most \(C_p' b\le C_p'n_W^{-a}\). Thus the estimated-gradient count lemma in §1 of the linked proof makes overflow probability \(O(W^{-v})\). The cell containing X has center z with true gradient norm at most \(C_d W^\delta s_W\) when \(\|D^2f\|_\infty\le W^\delta\). At a deterministic z under this true-gradient restriction the conditional error has standard deviation \(O(n_W^{-a})\) and mean bounded by \(C_p' n_W^{-a}|\nabla f(z)|\), by Gaussian regression. With \(C_0\) large the conditional rejection probability is at most \(C\exp(-c' W^{2\delta})\). Each true-gradient restriction costs at most \(C W^{d\delta}s_W^d\) in probability. Sum over the deterministic centers and use all finite moments of the Hessian supremum to bound failure of this copy by \(O(W^{-v})\). Here all constants may depend on the fixed split. The first successful copy has the corresponding dyadic tail, using the next dyadic index on total failure. Taylor bounds its loss by \(C_{p,\rho}(1+\|D^2f\|_\infty)r^2 W^{u\gamma}\) including total failure since \(W^u\gtrsim T\) then. Hölder gives the stated moment bound. Independence between copies is unnecessary.

**Main placements.** Select a list \(P_0\) of k main centers in Y coordinates with Gaussian squared error at most the optimum for \(N(0,\Gamma)\) plus \(T^{-3}\), then map back by \(y\mapsto w+bB^{-1/2}y\) modulo the torus. Rational enumeration makes this measurable. The following argument avoids any rate of posterior convergence or specific growth control on the largest centers. On spectral restrictions and \(|X-w|\le\sqrt b\), if the closest transformed center has squared distance at most \(4M T^{-2/d}\), its lift is within \(O_M(r)\) of X. Taylor compares the resulting gap to half its squared transformed distance times \(b^2\), with vanishing relative error. If it is farther, clipping at M makes the upper comparison automatic. Thus for the full score
\[
 \min(M,D/r^2)
 \le \min(M,\tfrac12 T^{2/d}\mathrm{dist}(Y,P_0)^2)+o_p(1).
\]
The error can be taken bounded for fixed M. By conditional TV and Gaussian quantization, the upper limit of the expected left side is at most
\[
 E\min\left(M,\frac{Z_d C_p}{2(1-p-\rho)^{2/d}}
                              (\det A)^{-1/d}\right).
\]
Here bounded clipping permits compact spectral exhaustion, and the inequality \(E\min(M,W)\le\min(M,EW)\) applies in the Gaussian experiment. Since \(D\le D_{\rm ins}\), the omitted upper tail of \(D/r^2\) in expectation is at most \(C_{p,\rho}^q M^{1-q}\). Send M to infinity first and then \(\rho\downarrow0\). This proves (1), with one attaining sequence by a slow diagonal. No polynomial rate of posterior localization is needed.

## 6. Uniformity at the statistical bandwidth is necessary

Fix a sequence attaining (1) with \(p\in(0,1)\). Lower bound (8) on each subsequence forces for every fixed positive augmentation fraction \(\epsilon\)
\[
 \limsup_T\int(\det U^\epsilon(x))^{1/d}dx\le C_p,
 \qquad
 \liminf_T\int\mathrm{tr}(P^\epsilon(x))/d\,dx\ge1/C_p,              \tag{9}
\]
the latter by (5). This leaves enough information to test *every* local fluctuation of the original design, including ones whose wavelengths are comparable to h.

Let \(F_x^\epsilon\) be the quadratic form (3) for the augmented list, \(L_x^\epsilon\) its symmetric bilinear form, and use \(F_p,L_p\) for the analogous continuum forms. For compact smooth \(g_j\) with \(\nabla g_j(0)=e_j\), and a nonzero compact smooth \(v\) with \(\nabla v(0)=0\), minimize (3) over \(g_j+t v\) at each x to obtain
\[
  |L_x^\epsilon(g_j,v)|^2
    \le F_x^\epsilon(v)\{F_x^\epsilon(g_j)-P^\epsilon_{jj}(x)\}.
\]
Integrate by Cauchy–Schwarz and bound the last nonnegative discrepancy by the sum over all coordinates. By (9),
\[
 \limsup_T \int |L_x^\epsilon(g_j,v)|dx
 \le \left[
 F_{p+\epsilon}(v)\left(\sum_i F_{p+\epsilon}(g_i)-d/C_p\right)
 \right]^{1/2}.                                                      \tag{10}
\]
Removing the added grid from the bilinear form costs at most \((\epsilon+o(1))\int |g_j v|\) in averaged absolute value. Take \(\epsilon\downarrow0\) for fixed tests, then approximate each \(g_{p,i}\) in \(H^s\) by the admissible \(g_i\) of §1. The residual on the right vanishes. For fixed tests the prior inner product converges deterministically to its homogeneous counterpart. Also \(L_p(g_{p,j},v)=0\) by the Euler equation, and replacing \(g_j\) in the measurement term by \(g_{p,j}\) costs at most \((n/T)\int |(g_j-g_{p,j})v|\) on average. Thus for each j
\[
 \int \left|\int g_{p,j}v\,(dM_x-p\,dt)\right|dx\longrightarrow0.    \tag{11}
\]

Choose one j and an open ball away from the origin on which \(|g_{p,j}|\) is bounded below. Such a ball exists because its derivative at zero equals \(e_j\). Every continuous test supported compactly in this ball can be uniformly approximated by \(g_{p,j}v\) with v smooth supported in the ball, by dividing and approximating. The approximation cost is uniform since the average mass of \(M_x\) in each fixed compact set is bounded. Translating a test by a fixed vector c merely translates x by \(hc\) under the Haar integral, with periodization taking care of seams. A finite partition of unity now yields (2) for all compact continuous tests.

For the unrestricted case the uniqueness of \(p_*\) and (8) imply that any sequence of deterministic lists staying a fixed distance from \(p_*\) pays a strictly positive excess above the optimal limit. The same subsequence argument using (11) applies to a fixed test in (2) with discrepancy bounded below. Thus in a randomized optimal procedure the probability of either defect tends to zero by conditioning on all random coins and using the uniform asymptotic lower bound on the remaining cases. The averaged discrepancy is bounded by \((1+p)\int |v|\), hence its expectation also tends to zero. The proof for a fixed split and randomized locations is identical.

**Example.** Take a regular grid with side count \(m\sim h^{-1}\), repeating visits as evenly as possible up to n. This is weakly equidistributed. At a uniformly random x, with probability bounded away from zero there is no site in \(B(x,h/5)\). A nonnegative test supported inside the radius-\(1/5\) ball with positive integral violates (2), so even the best second batch on this design has a strictly larger limiting lower bound. The obstruction is the first-batch spacing at bandwidth h.

## 7. Sufficiency up to a vanishing change of the first list

Suppose a deterministic sequence satisfies (2) with \(p\in(0,1)\). At an independent Haar x, or at the latent X before conditioning, we claim
\[
                       U(x)\ \xrightarrow{p}\ C_p I.                 \tag{12}
\]
Here the arrow denotes convergence in probability. In one direction, (3) applied to fixed near-optimizers for each direction and (2) bound the precision matrix above by \((1/C_p+o_p(1))I\). To pass from each direction to operator order use a finite unit net and positivity, then let the mesh tend to zero. In the other direction we give a direct estimator.

For each unit u let \(D_u(\xi)=-i u\cdot\xi\). The infimum over real smooth compact weights w reproducing the directional derivative of every quadratic, \(\int w(t) q(t)dt=u\cdot\nabla q(0)\), is
\[
 \inf_w\ \int\left\{|D_u-\widehat w|^2 |\xi|^{-2s}
                       +p^{-1}|\widehat w|^2\right\}d\lambda = C_p.    \tag{13}
\]
Pointwise minimization gives the lower bound and the ideal multiplier \(pD_u/(p+|\xi|^{2s})\). For approximation, smoothly cut it to \(D_u\) near zero and to zero beyond a growing outer radius. The error tends to zero in the squared norm weighted by \(|\xi|^{-2s}+p^{-1}\) using the multiplier's behavior at both ends. The corresponding weights are real Schwartz functions reproducing the required moments because the multiplier equals \(D_u\) near zero. Truncate them in space at increasing radii, restoring the finitely many moments by fixed smooth compact dual weights. Such weights exist by inverting the monomial Gram matrix against a smooth positive bump on a ball. The differences have vanishing \(L^2\), vanishing absolute third moments and zero moments through degree two. Their transforms are therefore bounded by \(o(1)|\xi|^3\) near zero and the remaining weighted integral is controlled by Plancherel. Integrability at zero uses \(\nu<3\). This proves (13).

Fix such a w. With \(t_i=(x_i-x)/h\), use coefficients
\[
                     \frac{w_x(t_i)}{p T h^{d+1}}
\]
on the noisy observations. Take \(w_x=w\) plus linear combinations of the fixed dual weights with coefficients \(o_p(1)\) to enforce the moments exactly against \(M_x/p\). Indeed all entries of the moment matrix converge in probability by (2), and its limit is the identity. On the exceptional failure of invertibility use any fallback. After division by \(b^2\), the noise variance converges to \(p^{-1}\int w^2dt\). The scaled prior error variance is
\[
 h^d\sum_{k\in\mathbb Z^d}(h^2+|\xi_k|^2)^{-s}
 \left|D_u(\xi_k)-\int e^{-it\cdot\xi_k}w_x(t)\,dM_x(t)/p\right|^2,
 \quad \xi_k=2\pi h k .
\]
The signed measures have fixed compact support and tight total variation by (2), and the transforms converge in probability uniformly on compact frequency sets by a finite net. The residual in absolute value is \(O_p(|\xi|^3)\) for \(|\xi|\le1\) by moment reproduction, and \(O_p(1+|\xi|)\) elsewhere with tight common constants. Lattice shell bounds give contributions \(O_p(\delta^{6-2\nu})\) inside radius \(\delta\) and \(O_p(R^{2-2\nu})\) beyond R. The zero mode vanishes. Riemann convergence on the remaining annulus yields the first integral in (13). Optimal Gaussian regression is no worse than this estimator at each deterministic x. Taking successively near-optimal weights and a finite direction net finishes (12).

For fixed small \(\rho>0\), replace \(\rho T\) first observations by a regular grid. Remove a uniformly random subset of that size. The retained empirical integrals in (2) concentrate about the retained fraction times their previous values. For bounded compact v, the integrated conditional variance of sampling without replacement is at most
\[
        \frac{1}{(Th^d)^2}\int\sum_{i\le n}v((x_i-x)/h)^2 dx
          = O((Th^d)^{-1})=o(1)
\]
(up to an immaterial finite-population factor). Including the grid restores (2) in averaged expectation with fraction \(p\). Hence (12) holds jointly over the thinning and X. The grid ensures §3 applies and transports (12) to w. Run the Gaussian quantization policy of §5 and its backup using the main-data posterior gradient. The grid ensures the required uniform rms bound with a constant depending on \(\rho\). The same successive limits yield (1). By taking \(\rho\) to zero slowly this modifies only \(o(T)\) first visits. One can fix the thinning coins by averaging loss. This argument leaves open the contribution of rare events for an unmodified list.

**A shrinking hole can destroy the mean.** For each fixed small \(R>0\), start with the first grid and move every site in a prescribed ball of radius R to the complement. For x in the concentric ball of radius \(R/2\) each fixed compact test in (3) sees only the analyst's \(\epsilon T\) grid for all sufficiently large T. Its integrals converge uniformly there. The coordinate precision argument gives \(\mathrm{tr}(P^\epsilon(x))/d\le 1/C_\epsilon+o(1)\) there in upper limit. Thus (8) forces the normalized optimal mean for this design to have lower limit at least
\[
    \frac{Z_d H}{2(1-p)^{2/d}}\,|B(0,R/2)|\,C_\epsilon .
\]
Letting \(\epsilon\downarrow0\) proves divergence for each fixed R. Now shrink R to zero by a sufficiently slow diagonal, requiring the normalized optimal mean to exceed j at all horizons in stage j. The moved fraction tends to zero, so (2) still holds by the translated \(L^1\) norm of each test. This shows exactly why (2) alone cannot guarantee the mean constant for an unmodified list, even though it gives (12).
