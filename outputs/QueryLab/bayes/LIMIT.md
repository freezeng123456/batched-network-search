# A sharp visit allocation for Matérn search on an unknown manifold

## Result and assumptions

Let \(M\subset\mathbb R^D\) be a fixed closed smooth embedded manifold with induced volume one, dimension \(m\ge2\), with \(N\ge T\) iid uniform sites. Use the continuous version of a centered Gaussian process f independent of the sites. Take covariance operator \((1+\Delta_M)^{-(\nu+m/2)}\) with nonnegative Laplacian and fixed \(2<\nu<3\), including the constant mode. Each visit returns one value plus a fresh independent standard normal error. Repeats are permitted. The learner sees the cloud, dimension, smoothness and budgets. It reports at most \(L\le T\) distinct visited sites. It succeeds when one maximizes f on the cloud. For \(L=T\) this is zero loss under [Kim, Sanz-Alonso and Yang (2.3)](https://arxiv.org/pdf/2210.10962#page=4) with their evaluation count renamed T. We specialize their [intrinsic Matérn family](https://arxiv.org/pdf/2210.10962#page=7) to unit length parameter and noise.

Write
\[
 a=\frac{\nu-1}{2\nu},\quad b=T^{-a},\quad h=T^{-1/(2\nu)},\qquad
 L\to\infty,\quad L/T\to\lambda\in[0,1],\quad Nb^m/L\to c\in(0,\infty).
\]
Let X maximize the sample path on M and \(A=-\nabla^2 f(X)\) in any orthonormal frame. Almost surely X is unique and A is positive definite by [MANIFOLD §1](MANIFOLD.md). Keep the prior distribution of A in the formula below. Let \(C=c_{m,\nu}>0\) be the per-coordinate constant of [GRADIENT (3)](GRADIENT.md). Let W be the volume of the cell of the origin after adding it to a unit-intensity homogeneous Poisson process in \(\mathbb R^m\). Define
\[
 H_m(x)=\inf_{t\ge0}\left\{xt+\int_{\mathbb R^m}
       \mathbb E[(W\phi_m(z)-t)_+]\,dz\right\}
\]
with \(\phi_m\) the standard Gaussian density. The [cell proof](POISSON.md) gives continuity and monotonicity. For finite positive x this is strictly between zero and one by integrability, positivity of the typical volume and infinite support of the Gaussian density.

The proposed optimal limit is
\[
 \boxed{\displaystyle
 \lim_{T\to\infty}\ \sup_\pi
 \Pr_\pi\{\text{best cloud site on reported list}\}
  =\mathbb E H_m\left(\frac{\det A}{c C^{m/2}}\,
                     q_*(1-\lambda q_*)^{am}\right),\qquad
 q_*=\min\left(1,\frac1{\lambda(1+am)}\right).}                    \tag{1}
\]
Use \(q_*=1\) at \(\lambda=0\). The upper bound on success grants the learner the entire manifold and prior. For the lower bound a finite design of arbitrarily high fixed accuracy uses the site coordinates without an atlas, graph Laplacian, prior covariance matrix or actual Hessian. We prove equality as a limit of optimal values, taking design accuracy to zero after the horizon limit. This is a query result with no efficiency claim for high-dimensional Gaussian cell integration.

For example at \(m=2,\nu=5/2,L=T\), reserve \(5/8\) of visits for possible winners and use the remaining \(3/8\) to learn their location. In the [one-dimensional theorem](ALLOCATION.md) the analogous fractions are \(10/13\) and \(3/13\). Dimension enters through the volume of the remaining location uncertainty. The condition \(L\to\infty\) matters. A bounded L and a finite positive ratio are compatible with \(N\ge T\) in some dimensions. A local law of large numbers is then unavailable.

## 1. Derivative information and the cost of a visit near the peak

Work at a point u in an orthonormal projection chart or a uniformly smooth chart whose metric at u tends to identity. Neighborhood radii for these charts have a fixed positive lower bound. One can take the charts to be normal charts at u. Write S for posterior covariance of the coordinate gradient at u, conditioned on a Gaussian reading transcript, cloud, and learner coins. Given these data the locations in the Gaussian likelihood are fixed, even for an adaptive algorithm. All covariance bounds in this section are simultaneous over deterministic designs and targets. They may be used at a transcript-measurable u.

**Precision.** If there are at most \(D_0 T\) readings in total, at most \(pT\) outside an \(o(h)\) ball around u, \(0\le p\le D_0\), then
\[
 b^2\operatorname{tr}S^{-1}\le (m/C)p^{2a}+o(1),\qquad
 b^{-m}\sqrt{\det S}\ge C^{m/2}p^{-am}-o(1)\quad(p\ge p_0>0).
                                                                    \tag{2}
\]
For clarity, D with a subscript denotes a fixed bound on the number of readings relative to T. The first inequality follows exactly as in [GRADIENT §§2–3](GRADIENT.md) replacing the periodic energy by [HEAT (1)](HEAT.md). The test vector G is compactly supported and odd after averaging over signed permutations, with \(DG(0)=d I\). Summing the precision bound for its components scaled by h in the argument, then dividing by T, gives
\[
 b^2 d^2\operatorname{tr}S^{-1}
 \le \|G\|_{\dot H^{\nu+m/2}}^2+p\|G\|_\infty^2+o(1).
\]
The inner readings contribute at most \(D_0\sup_{|v|=o(1)}\|G(v)\|^2=o(1)\). Horizontal dilation, optimization and the arithmetic-geometric mean bound for the precision eigenvalues give (2). The errors are uniform along fixed vanishing bounds on the inner radius divided by h and on the metric defect. First pass to a subsequence where p converges, then optimize over fixed tests. This proves uniformity on the compact parameter sets used here.

**Sampling.** For any fixed \(\eta>0\), choose a finite gradient stencil as in [GRADIENT](GRADIENT.md) with quadratic reproduction, a full-rank quadratic evaluation matrix, and trace objective at most \(m C+\eta\). All retained nodes have strictly positive sampling fractions. With n observations center it at u, use
\(h_n=n^{-1/(2\nu)},\, b_n=n^{-a}\), and visit the nearest projected sites at offsets \(h_n t_i\), with integer counts proportional to the lengths of its vector coefficients. The errors in the offsets must be \(o(h_n)\). Correct the coefficients on a fixed invertible minor to match the moments through degree two at the actual projected sites. Write \(\widehat g\) for the sum of the group averages weighted by these corrected vectors divided by \(h_n\).

If u and the design are fixed independently of the path and readings, the *unconditional* trace mean squared error of this estimate is at most
\[
 b_n^2(mC+\eta+o(1)) .                                               \tag{3}
\]
This follows from [HEAT (2)](HEAT.md), including its moment correction, and the noise calculation in GRADIENT. Locations, charts and the design may be fixed by conditioning on the independent cloud. At the same sites the posterior trace bound is valid at each realized design, even if u was selected adaptively. The estimator's unconditional risk statement (3) cannot simply be applied at an adaptive u. Section 4 treats this selection.

A stably invertible quadratic minor also gives a Hessian estimator \(\widehat B\) of the negative coordinate Hessian at u, by interpolation and differentiation of the averages. At a fixed u its posterior covariance error for the Hessian is \(O_\eta(h_n^{2\nu-4})\) per entry. Indeed [MANIFOLD (3)](MANIFOLD.md) for \(2<\nu<3\) bounds the dual norm of each interpolation error by \(O_\eta(h_n^{\nu-2})\) after differentiation in physical coordinates. Averaged noise contributes the same order in standard deviation. Uniform chart constants follow by using smooth projection charts with a fixed angle margin. The deterministic bound on posterior covariance again holds for realized designs. An actual estimator at the selected u is treated below.

## 2. Preliminary observations and projections

Put \(\beta\in(1/(\nu-1),1)\), \(d=T^{-a\beta}\), so \(b\ll d\ll h\) and \(d h^{\nu-2}=o(b)\). Use \(\lfloor T^\beta\rfloor\) observations for the locator of [MANIFOLD §4](MANIFOLD.md) to obtain a site within \(O_p(d)\) of X. Its cloud mesh term \(N^{-1/m}=o(b)\) since \(Nb^m\sim cL\to\infty\). Move to the nearest point u of a maximal d-separated net of the cloud constructed **before** observing data. The net has \(O(d^{-m})\) members by packing. Thus \(u-X=O_p(d)\) in ambient distance. All preliminary budgets may be padded deterministically.

Add a global consistency batch. Form a maximal \(T^{-1/(4m)}\)-separated subset of the cloud, take \(\lfloor T^{1/4}\rfloor\) readings at each and impose a total cap \(T^{2/3}\) with arbitrary fallback. By packing the cap is eventually inactive. Nearest-representative prediction is uniformly consistent on M in probability, since the cloud fills M in probability, sample paths are continuous and the maximum averaged noise vanishes. This argument is for an analyst with M supplied, and requires no interpolation from the learner. Given any transcript containing this batch, a draw from the posterior and the original path are therefore \(o_p(1)\) apart in sup norm, by the tower property applied to that predictor. Both have the same unconditional prior law, tight on \(C^2(M)\). On compact subsets of \(C^2\), convergence in sup norm implies convergence in \(C^2\) by compactness and injectivity. The difference is thus \(o_p(1)\) in \(C^2\). By conditional Gaussianity its joint law is that of \(\sqrt2(f-\bar f)\), with \(\bar f\) the posterior mean. This proves the needed consistency, uniformly over additional adaptive readings.

At each potential u select an orthonormal frame E spanning the m displacement vectors with greatest m-volume among sites within distance \(h_n\) of u. The number n of gradient readings will be comparable to T. The coverage radius is \(O_p((\log N/N)^{1/m})=o_p(h_n)\) by an ordinary uniform mesh bound and the polynomial growth of \(Nh_n^m\). Indeed \(Nh_n^m\gtrsim L(h/b)^m\) and \(N\asymp L b^{-m}\) with \(L\le T\). On this event all these frames have tangent-plane error \(O(h_n)\). An approximate tangent basis is available among the sites, giving a lower bound on the normalized winning volume. Each displacement has normal component \(O(h_n^2)\) by smoothness. Dividing by \(h_n\) and inverting the bounded normalized frame gives the bound. Use the chart \(x\mapsto E^\top(x-u)\). The estimate need not identify the abstract tangent coordinates. For each fixed stencil, search for nearest projected sites within ambient radius \(2(1+\max_i\|t_i\|)h_n\). These exist with the required \(o(h_n)\) error by the same mesh bound. These deterministic geometric events are uniform over the net. On exceptional geometry or failed rank checks one can make arbitrary legal visits.

## 3. A selection bound for the posterior center

Let \(n\asymp T\) be deterministic. Use the preliminary batches and stencil above, and allow additional observations for analysis when indicated. On the good cloud geometry and rank event of §2, for every transcript with at most \(D_0T\) observations including these, the derivative covariance at u is \(O_\eta(b^2)I\) in positive semidefinite order by (3) as a bound on the fixed-design kernel. The eigenvalues are bounded below by \(c_{D_0} b^2\) by (2). The conditional derivative mean differs from the true gradient there by \(O_p(b)\). Since u is \(O_p(d)\) from X, this gives \(\nabla\bar f(u)=O_p(d)\). Global consistency and strict concavity near X imply the maximizer w of \(\bar f\) is \(O_p(d)\) from u. Thus its displacement from u is \(o_p(h_n)\). Reapply (3) for the covariance at w, now with corrected moments centered at w, in the same projected coordinates. The construction is a deterministic upper bound for the kernel and does not require new readings. At w, \(\nabla\bar f(w)=0\) and the true gradient is \(O_p(b)\), so \(\|w-X\|=O_p(b)\). These conclusions require no precision estimate at the latent X.

By [the multivariate posterior lemma](POSTERIOR_M.md) in local charts, the conditional winner distribution is within \(o_p(1)\) in total variation of Gaussian nearest-cell probabilities. The center is w, the metric is the negative coordinate Hessian \(\bar A=-\nabla^2\bar f(w)\), and the covariance is \(\bar A^{-1}S_w\bar A^{-1}\), with \(S_w\) the posterior gradient covariance there. To spell out the localization, use a fixed finite atlas with inner margins selected by w for the conditioning argument. The event that the true maximum is outside the chart has probability tending to zero, hence negligible posterior probability by the tower property. Gaussian regression on the standardized gradient and the inverse-function argument need only local \(C^2\) consistency and bounded coordinate transformations. For the last step comparing true winners with nearest sites, condition on the original path only. In tangent coordinates at X the squared Hessian distance gives ball volumes \(c_f t^m(1+o(1))\). The ratio test for the two nearest sites in POSTERIOR_M therefore holds, since the ratio of their accumulated volumes is uniform on \([0,1]\) for continuous local volumes. Uniform relative quadratic comparison holds for the fitted chart as well, because its metric and derivative converge in aligned coordinates near X. This avoids conditioning iid sites on the fitted Hessian.

In the E coordinates, \(\det\bar A-\det A=o_p(1)\), since the chart metric tends to identity. By [CHARTS](CHARTS.md) and [POISSON](POISSON.md) the best K possible posterior cell probabilities have sum
\[
 H_m\left(\frac{K\det\bar A}{N\sqrt{\det S_w}}\right)+o_p(1) .           \tag{4}
\]
The error is uniform even for data-dependent K. This is where \(Nb^m\to\infty\) is used. The formula requires the distribution of the typical cell volume, not merely its mean.

## 4. Estimating the posterior center from observed sites alone

Here and in the attainment argument, first fix the stencil accuracy \(\eta>0\). Then let T tend to infinity and finally let \(\eta\downarrow0\). Write \(o_*(1)\) for convergence in probability in this order. No iterations with retuned accuracy after observing a path are allowed. Let n be the predetermined number of stencil readings with \(n/T\to p>0\). Here the transcript contains the preliminary batches and this stencil only, with \(n+o(T)\) observations in total.

**A potential selection bias.** The derivative estimate in (3) is centered at the net point u chosen from the pilot data. Even if a fixed-location squared error is nearly minimal, a policy could select an unusual location. We show
\[
  \|\widehat g-\nabla\bar f(u)\|/b_n=o_*(1).                         \tag{5}
\]
This is stronger than tightness. It recovers the posterior center to the precision needed for ranking.

Condition on a cloud satisfying the simultaneous geometric conditions of §2. For each net point z use the same pilot and take hypothetical fresh stencil readings always at z, whether the pilot selected it or not. The frame, nodes, displacements, corrected weights and counts here depend only on the cloud. Couple these experiments with the actual one by sharing the pilot and preassigning independent fresh noises for each candidate. Let \(g_z\) be the true gradient in its chart, \(Y_z=\widehat g_z\) the linear stencil estimate, \(D_z\) the hypothetical data including the pilot and all learner coins, \(m_z=E[g_z\mid D_z]\), and \(S_z=\operatorname{Cov}(g_z\mid D_z)\). Conditioning on the cloud is implicit. On \(\{u=z\}\) the data, likelihood and posterior are the actual ones because this selection was determined by the common pilot.

At fixed z, \(Y_z,e_z=Y_z-g_z\) are jointly centered Gaussian, even when the pilot is adaptive. By (3),
\[
 E\|e_z\|^2 \le b_n^2(m C+\eta+o(1)).
\]
All gradient covariances at individual points have eigenvalues uniformly bounded above and away from zero by smooth test functions and compactness. The same holds for \(Y_z\) for large T by the displayed bound. Thus \(\Pr(\|Y_z\|\le B_0 d)\le C_{B_0}d^m\). Conditional on \(Y_z=t\) for \(\|t\|\le B_0d\), the covariance of \(e_z\) decreases and its conditional mean has norm \(O_\eta(b_n\|t\|)\) by regression. By (2) counting all \(n+o(T)\) observations, the conditional posterior trace \(\operatorname{tr}S_z\) is at least \(b_n^2(mC-o(1))\) on every hypothetical history. Since \(Y_z\) is itself in \(D_z\), posterior risk decomposition gives
\[
 E\{\|Y_z-m_z\|^2\mid Y_z=t\}
 = E\{\|e_z\|^2\mid Y_z=t\}-
 E\{\operatorname{tr}S_z\mid Y_z=t\}
 \le b_n^2(\eta+o(1)).                                               \tag{6}
\]
Only a deterministic stencil is used in the joint Gaussian comparison. No conditioning on the latent true gradient is permitted in the posterior variance lower bound.

Integrate (6) over \(\|t\|\le B_0d\). By Markov and a union over \(O(d^{-m})\) locations the probability of discrepancy above \(\epsilon b_n\) at the selected u together with \(\|Y_u\|\le B_0d\) is at most \(C_{B_0}\epsilon^{-2}(\eta+o(1))\). For the complement, fixed-candidate Gaussian tails imply \(\max_z\|e_z\|=O_p(b_n\sqrt{\log T})=o_p(d)\). Also \(\|g_u\|=O_p(d)\) by the pilot, uniformly in the successive limits. Thus \(B_0\) can exhaust the excluded probability after the horizon and accuracy limits. Discarding the vanishing geometry failure probability proves (5).

**A feasible Newton step.** Estimate \(\widehat B\) by quadratic interpolation on the same stencil. Choose \((\nu-1)(1-\beta)<\alpha<\nu-2\). This is possible since \(\beta>1/(\nu-1)\), and implies \(\beta(1+\alpha)>1\). The prior has finite second moment of its \(C^{2,\alpha}\) norm by the derivative estimates of [MANIFOLD §1](MANIFOLD.md) with an intermediate exponent strictly above \(\alpha\) and Gaussian moments. The posterior mean has tight norm by conditional Jensen, using countable dense derivative evaluations. Smooth chart changes preserve these bounds. Taylor expansion of f at the selected u, the bounded inverse minor, and the fresh Gaussian block averages give
\[
 \|\widehat B+\nabla^2 f(u)\|=O_{p,\eta}(h_n^\alpha).
\]
The posterior-mean Hessian at u also differs from the true one by \(O_{p,\eta}(h_n^{\nu-2})\) by the fixed-design covariance bound in §1. Consequently in the E coordinates, writing \(\Delta_w=E^\top(w-u)\),
\[
 0=\nabla\bar f(u)-\widehat B\Delta_w+
             O_{p,\eta}(d h_n^\alpha+d^{1+\alpha})
   =\nabla\bar f(u)-\widehat B\Delta_w+o_p(b_n).
\]
All inverse Hessian norms are tight on events of probability tending to one for each fixed accuracy. Using (5), the displacement \(\widehat\Delta=\widehat B^{-1}\widehat g\) satisfies
\[
 \|\widehat\Delta-\Delta_w\|/b_n=o_*(1).
\]
In ambient coordinates \(v=u+E\widehat\Delta\) is within \(o_*(b_n)\) of w. Indeed the unprojected residual is \(O_p(d h_n+d^2)=o_p(b_n)\) by the frame estimate, \(d=o(h_n)\) and \(\nu<3\).

**Replacing the posterior covariance.** The precision trace bound (2) using all \(n+o(T)\) probes, and the trace upper bound (3) at w, yield
\[
 S_w/b_n^2=C I_m+o_*(1).
\]
For this step use both the upper trace \(mC+\eta+o_p(1)\) and the inverse trace \(m/C+o_p(1)\). Equality in the arithmetic-harmonic mean inequality is attained only at a scalar matrix. Tightness, followed by \(\eta\downarrow0\), gives the assertion. In the chart of E the negative posterior-mean Hessian at w differs from \(\widehat B\) by \(o_p(1)\) at each accuracy. The following site-only ranking is thus available. Retain sites within ambient distance \(\sqrt b\) of v, project their displacements from v by \(E^\top\), and give each the Gaussian probability of its nearest-site cell in metric \(\widehat B\) under the law
\[
                    N(0,\;C b_n^2\widehat B^{-2}).
\]
The rule uses C as a fixed design constant. A converging deterministic approximation works as well. Fall back to any admissible list when a required matrix is singular or fails a positivity check. By [CHARTS](CHARTS.md) the sum of absolute differences from the actual posterior site probabilities is \(o_*(1)\). Indeed the center discrepancy divided by b vanishes in the successive limits, and the normalized covariance and metric discrepancies do too. For the two-limit assertion use compact truncation followed by the uniform continuity bounds in that proof, or apply the single-sequence statement along a diagonal contradicting convergence. Thus selecting the K largest computed probabilities loses \(o_*(1)\) probability against the best posterior list of size K. The argument requires no center precision on the scale of an individual site spacing.

## 5. Converse and budget allocation

Allow an analyst to take \(\varepsilon T\) extra visits after any original policy, freezing its reported list first. Use §2 with a fixed finite stable stencil and \(\lfloor\varepsilon T/2\rfloor\) derivative visits, which fits eventually for each fixed \(\varepsilon>0\). The analyst may use the full manifold. By §3 the augmented posterior satisfies (4). No accuracy comparison between the policy and the analyst is required.

Count the K distinct reports inside a ball of radius \(\sqrt{bh}\) about the augmented posterior maximizer w. Reports outside contribute \(o_p(1)\) to success because the actual best cloud site is \(O_p(N^{-1/m})=o_p(b)\) from X and \(w-X=O_p(b)\). Take unconditional probability first and apply the tower property. Every one of the K original reports in the ball required a visit there. By (2), at most \((1+\varepsilon)T-K\) readings elsewhere give
\[
 \sqrt{\det S_w}/b^m\ \ge\ C^{m/2}(1+\varepsilon-K/T)^{-am}-o_p(1).
\]
In this application the fraction is bounded below by \(\varepsilon\). Maximizing (4) over \(q=K/L\in[0,1]\), then averaging, bounding all probabilities by one and letting T tend to infinity followed by \(\varepsilon\downarrow0\), bounds optimal success by the right side of (1). Indeed \(q(1-\lambda q)^{am}\) is maximized at \(q_*\). The estimates hold along any sequence of policies including those approaching each finite-horizon supremum.

For attainment reserve \(K=\lfloor q_*L\rfloor\) visits, using \(L/T\) in place of the limiting ratio if needed. Use the deterministic preliminary budgets of §2, then \(n=T-K-o(T)\) slope readings. Thus \(n/T\to1-\lambda q_*>0\). Compute the §4 site probabilities, visit and report their K largest sites. Duplicates with earlier visits require no new observations and any remaining slots may be filled arbitrarily. For the full-list score the additional early visits can only help. Apply (4) to the transcript *before* the final K choices. Since \(\sqrt{\det S_w}/b_n^m=C^{m/2}+o_*(1)\), the success probabilities converge to (1) in the stated order. This proves the matching lower bound on the optimal values. The [selection audit](SELECTION_AUDIT.md) gives an additional way to use a single schedule without supplying any geometry or the exact constant C. Search rational stencils of slowly increasing complexity, enforce exact moment equations, and cap size, radius, conditioning, inverse fractions and inverse separation by \(\log(2+T)\). Use the chosen trace objective divided by m in the ranking. The proof tracks powers of these bounds in the local approximation errors. This extension concerns query cost, and the finite rational search could be impractical. No transition horizon is asserted uniformly over embeddings.

**Open limits.** This proof does not address a bounded L in the critical regime, arbitrary nonuniform sampling densities, unknown smoothness, sharp constants for expected value loss, or rates of convergence in T. The [separate exact-hit rate result](ISOLATION_AUDIT.md) does not need the uniform-volume assumption but gives order bounds only. The numerical trial used a finite trigonometric prior and a different pilot.
