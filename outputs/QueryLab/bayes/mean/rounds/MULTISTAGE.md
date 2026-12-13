# Sharp allocation before the rate saturates

## Question and candidate answer

Consider a known volume-one flat torus, dimension \(d\ge2\), centered Gaussian prior with covariance \((I+\Delta)^{-\nu-d/2}\), \(2<\nu<3\), and T continuum visits with independent standard Gaussian errors. A batch is fully chosen before revealing any of its answers. The loss D is the difference between the best true function value and the best true visited value. Repetitions count. All analysis here concerns the mean.

Let \(R=m+1\ge2\), with m measurement stages before the final placement. Put
\[
 s=\nu+d/2,\quad \alpha=(\nu-1)/(2\nu+d),\quad \theta=d\alpha,\qquad
 a_0=0,\quad a_j=\alpha(1+d a_{j-1}).
\]
Assume \(a_{m-1}<1/(2\nu)\). At equality see [the strict penalty](SATURATION.md). Define
\[
 e_j=\theta^{m-j},\quad w_j=2\alpha e_j\quad(1\le j\le m),\quad
 w_{m+1}=2/d,\quad \gamma=\sum_j w_j=2a_m+2/d .
\]
Let \(X=\arg\max f,\ A=-D^2f(X)\), and use \(C=(2\pi)^{-d}\int \xi_1^2/(1+|\xi|^{2s})\,d\xi\) and the Gaussian quantization coefficient \(Z_d\) of the [two-batch calculation](twobatch_constant.md). Define
\[
 L(w)=(2\pi)^{dw/2}(1+w)^{d(1+w)/2}.
\]

**Proposed equivalent.** With the infimum over all policies including data-dependent batch lengths,
\[
 \boxed{\displaystyle
 \lim_{T\to\infty} T^\gamma \inf E D=
 \frac{Z_d}{2}\;
 C^{\sum_{j=1}^m e_j}
 \prod_{j=2}^m L(w_j)\;
 E[(\det A)^{-1/d-\sum_{j=2}^m w_j}]
 \prod_{j=1}^{m+1}(\gamma/w_j)^{w_j}.}
 \tag{1}
\]
In particular the optimal asymptotic fractions are \(w_j/\gamma\). The exponent of inverse determinant is \(1/d+2a_{m-1}<1/d+1/\nu<1\). Integrability follows from the one-point gradient change of variables with determinant weight as in [the curvature argument](../INSURANCE.md), using the nonsingular Gaussian jet and absolute determinant to the remaining positive power. When \(m=1\) all intermediate factors disappear and (1) gives the [two-batch result](twobatch_constant.md).

**Allocation.** Begin with a regular grid. At each intermediate stage j approximate the posterior distribution of X by a Gaussian in local coordinates about the maximum of the current posterior mean. Inflate its covariance by **\(1+w_j\)**, and place that stage's visits according to the resulting density. In the final batch quantize in the metric of the fitted negative Hessian. For expected loss, reserve a small part of the budget for the [parallel safety lists](UPPER.md) and let that fraction vanish after the horizon limit. This is an existence result for policies with no computational restriction.

## 1. Scales and local information

Let \(b_0=1,\ h_j=T^{-(1+d a_{j-1})/(2\nu+d)},\ b_j=h_j^{\nu-1}=T^{-a_j}\). For every \(j\le m\),
\[
 T h_j^{2\nu+d}=b_{j-1}^d,\qquad h_j/b_{j-1}\to0,\quad b_j/h_j\to0.
\]
The second statement uses strict nonsaturation. The previous location uncertainty therefore spans many new smoothing neighborhoods.

Given the data through batch j let \(S_j(x)\) be the posterior gradient covariance at x, \(U_j(x)=S_j(x)/b_j^2\). For a compactly supported smooth scalar function g in Euclidean coordinates, the [precision test](twobatch_constant.md) gives
\[
 \nabla g(0)^\top U_j(x)^{-1}\nabla g(0)
 \le \|g\|_{\dot H^s}^2+o(1)
      + h_j^{2\nu}\sum_{i\ \mathrm{through}\ j} g((x_i-x)/h_j)^2 .
 \tag{2}
\]
Local lifts or periodization are understood. For fixed g the error is deterministic, independent of x and all data. Design points can be arbitrary once the transcript is fixed.

Write \(z_{j-1}\) for the preceding posterior mean maximizer. In the coordinate \(y=(x-z_{j-1})/b_{j-1}\), integrate (2) over a fixed bounded box Q and divide by its volume. A point contributes at most \(T^{-1}\int g^2/|Q|\) and contributes nothing outside an enlargement of Q of width \(O(h_j/b_{j-1})\). Therefore along a deterministic convergent sequence of rescaled design measures (mass \(1/T\) per visit), with no mass of the limit \(\mu\) on the boundary,
\[
 \limsup |Q|^{-1}\int_Q \operatorname{tr}(U_j(x)^{-1})/d\,dy
 \ \le C^{-1}(\mu(Q)/|Q|)^{2\alpha}. \tag{3}
\]
Minimize the integrated bound separately for each prescribed coordinate gradient as in §1 of the two-batch calculation. Zero density follows by comparison with arbitrarily small positive density. Vague convergence on bounded sets suffices. At the first stage use torus coordinates and the whole domain as Q. These tests also bound the average trace of precision over a bounded box by a finite constant using just the total budget, without a limiting measure.

If the limiting local design density at x exists in the stronger sense
\[
 h_j^{2\nu}\sum_{i\ \mathrm{through}\ j}v((x_i-x)/h_j)\to p\int v,\qquad 0<p<\infty \tag{4}
\]
for all continuous compact tests, then \(U_j(x)\to C p^{-2\alpha}I\). For the lower bound apply (2) in each direction. For the upper bound use §7, (13) of [the two-batch calculation](twobatch_constant.md) with coefficients \(h_j^{2\nu-1}g_x((x_i-x)/h_j)/p\) for a compact estimator kernel whose moments through degree two are corrected using (4). Both factors follow by replacing \(1/(T h^d)\) there by \(h_j^{2\nu}\). The scaled noise contribution tends to \(p^{-1}\int g^2\), the Fourier error is the same homogeneous Sobolev integral, and the low and high frequency truncations are uniform on compact ranges of p. Even if only a subdesign satisfies (4), it gives the upper bound by monotonicity. These statements apply along deterministic subsequences also for targets and densities varying with the data. Vague convergence requires only a countable determining class.

## 2. Regularizing the analyst and controlling the posterior

For the lower bound, add \(\lfloor\varepsilon T\rfloor\) analyst visits per measurement stage at each fixed \(\varepsilon>0\). Give the analyst an independent uniform lattice at stage 1 (a deterministic regular lattice suffices), and at stage \(j\ge2\) independent draws centered at \(z_{j-1}\) with scale \(b_{j-1}\) and any fixed continuous everywhere positive probability density in y, for example standard Gaussian. Use local lifts, wrapping on the torus. Do not change the original choices or show the analyst readings to the learner. Observe the added readings at the end of their designated batch. Include all independent original random seeds at the beginning and generate analyst locations before the corresponding responses. At stage m the entire original final placement is then measurable. The covariance update is that for a fixed design at the realized sites, by the product likelihood.

After each j the following properties hold, uniformly over policy sequences for fixed augmentation.
\[
 \begin{gathered}
 z_j-X=O_P(b_j),\quad B_j=-D^2\bar f_j(z_j)=A+o_P(1),\\
 U_j(z_j)-U_j(X)=o_P(1),\qquad
 \|U_j(z_j)\|+\|U_j(z_j)^{-1}\|=O_P(1),\\
 d_{\rm TV}\left(\mathcal L((X-z_j)/b_j\mid\mathcal F_j),
        N(0,V_j)\right)=o_P(1),\qquad
 V_j=B_j^{-1}U_j(z_j)B_j^{-1}. \tag{5}
 \end{gathered}
\]
Fallbacks on failed definiteness are harmless here. The stage-one proof is [§§1–3 of the two-batch note](twobatch_constant.md). The initial grid gives global \(C^2\) posterior consistency and vanishing conditional Hessian error standard deviations, retained after any further adaptively chosen measurements by covariance monotonicity and Gaussian equicontinuity.

For induction, at \(z_{j-1}\) the change in posterior mean gradient after batch j is \(O_P(b_{j-1})\) by conditioning before responses and the previous posterior covariance bound. Both posterior mean maximizers are consistent. Integrating the fitted Hessian gives \(z_j-z_{j-1}=O_P(b_{j-1})\). Uniformly on each fixed bounded y-window, the added design satisfies a local lower density bound giving \(U_j(x)\preceq C_\varepsilon I\) with probability tending to one. To verify it, divide the window enlarged by one into cells of side \(c h_j/b_{j-1}\) for a small fixed c. Every cell has expected count at least \(c' h_j^{-2\nu}\); a binomial tail and polynomial union bound give this order simultaneously. For each target use disjoint cells near a fixed unisolvent quadratic pattern at radius \(O(h_j)\). Within each cell average values and use the average of monomial rows at the actual sites for that interpolation equation. The moment matrix is uniformly well conditioned for c small. Mean-square Taylor remainder \(O(h_j^\nu)\) in rms and averaged noise of the same order yield gradient error \(O(b_j)\) in rms. These are fixed-design covariance bounds. This reasoning also works for densities depending on prior data when they have positive lower bounds on every fixed window on compact parameter restrictions.

Apply this bound at \(z_j\) and integrate the true Hessian using conditional stationarity of the posterior mean to get \(|z_j-X|=O_P(b_j)\). Vanishing conditional Hessian errors then transport \(U_j(z_j)\) to X: the conditional rms increment of residual gradient over that segment is at most a uniformly vanishing coefficient times its length, by a fixed-design estimate valid for all points. To see inverse tightness at X, use (2) integrated over the preceding y-window and the bounded total mass. By Markov the volume of the large-precision region there is small. This region is known before the batch responses, including the new design. The previous conditional location law in (5) has tight Gaussian density bound on spectral restrictions and a vanishing total variation error. Use this to bound its mass there and exhaust the window. Transport back to \(z_j\). Finally the local conditional critical-point change of variables of §3 in the same note gives the total variation assertion in (5). Its requirements are precisely the established \(C^2\) consistency, vanishing Hessian residual standard deviations, tight spectra, and \(O_P(b_j)\) displacement. In particular one does not condition a Gaussian gradient at the latent X as though X were fixed.

## 3. One step of the converse

Use \(P_j=(\det U_j(z_j))^{1/d}\), a **variance** factor. Let \(\tau_j\) be the original number of locations in stage j divided by T. These fractions are random in general, with \(\tau_j\) known before its responses. In the next argument one can pass to joint subsequential limits of the fractions, \(A,B_j,U_j(z_j),P_j\), previous normalized displacements \((X-z_j)/b_j\) when needed, and the rescaled design measures at each stage in the vague topology. They are tight by (5) and the bounded total masses. Use the same symbols for limiting quantities when the meaning is clear.

**Claim.** At each \(2\le j\le m\), for every \(e>0\) and nonnegative bounded continuous multiplier D depending on \(A,\tau_1,\ldots,\tau_j\) and the earlier covariance factors, the limit variables satisfy
\[
 E[D P_j^e]\ \ge\
 E\!\left[D C^e L(w)(\tau_j+\varepsilon)^{-w}
             P_{j-1}^{d w/2}(\det A)^{-w}\right],\qquad w=2\alpha e. \tag{6}
\]
Extended nonnegative expectations are allowed. A may enter because \(B_{j-1}\) is already known and converges to A. For \(j=1\) the corresponding bound for any nonnegative continuous function F of A and any nonnegative continuous bounded D of \(\tau_1\) is
\[
 E[D F(A) P_1^e]\ge C^e E F(A)\, E[D(\tau_1+\varepsilon)^{-2\alpha e}]. \tag{7}
\]

To prove (6), first note that **old observations disappear in the new window** in mass relative to T. The locations through stage \(j-1\) are already fixed before receiving stage \(j-1\)'s readings. The previous conditional location approximation, now at stage \(j-2\), bounds the fraction of such points within any fixed multiple of \(b_{j-1}\) of X by \(o_P(1)\). Indeed condition on the stage \(j-1\) choices and use the bound on the mass of each ball, since \(b_{j-1}/b_{j-2}\to0\), with tight scaled density and total variation error. When \(j=2\), use the uniform law of X independent of the first batch. Moving the center to \(z_{j-1}\) is allowed by tightness in (5), by enlarging the fixed multiple first. Therefore only \(\tau_j+\varepsilon\) mass can survive on bounded y-windows in the limiting measure. Mass can escape to infinity.

Before responses, the entire field of matrices \(U_j(x)\) is determined by locations. The sequence of functions \(p_j(y)=(\det U_j(z_{j-1}+b_{j-1}y))^{1/d}\) is bounded on each fixed window on compact restrictions to the preceding \(V_{j-1}\) and except on events of vanishing probability by the analyst design of §2. For a single positive \(\varepsilon\) the lower-bound analyst can simply use a fixed Gaussian density in y. By (5), at the realized y corresponding to X its determinant factor differs from \(P_j\) by \(o_P(1)\).

For precision about passage to the limit, take a subsequence realizing joint convergence of the pre-response variables, including the finite design measures and their centering, and use an almost sure representation for the convergent variables. Include the conditional integrals below as bounded scalar variables after clipping. With high probability tending to one on any particular window the upper bound on \(p_j\) is deterministic, so clip its e-th power above that bound. The actual expectation of the clipped quantity on that window, weighted by pre-response variables, is given up to \(o(1)\) by integrating against \(\phi_{V_{j-1}}\), the centered Gaussian density of the preceding approximation. This follows by (5), since the new independent analyst coins add no information about X. The transported limit \(P_j^e\) without clipping has expectation at least this restricted limit for a nonnegative multiplier: one can compare to \(\min(P_j^e,M)\) without any window indicator and use ordinary convergence of bounded continuous functions. The curvature multiplier before taking the limit uses \(B_{j-1}\) in place of A. On the almost sure representation the local precision inequalities (2)–(3) still hold. Equivalently one may first extract convergence of the finitely many box integrals used in (3) on a countable family of partitions. The dependence on locations is deterministic for each horizon through the rescaled full measure. A measurable fundamental cube of lifts gives all locations back, and any torus seam is away from fixed windows for large T.

For a fixed box Q of a partition, the arithmetic-geometric mean inequality and Jensen applied to (3) give
\[
 \liminf\int_Q p_j(y)^e\,dy\ \ge\
 C^e |Q|(\mu(Q)/|Q|)^{-w}.
\]
This is still true with the clipping just described, because the fixed window is protected by the added observations. Partition a bounded window into smaller boxes having null boundary mass for the limiting design. Such partitions of arbitrarily small mesh exist by shifting the cutting planes. If a deterministic family is desired choose planes avoiding atoms of the **expected** limiting measure. Multiply by the infimum of the limiting Gaussian density in each box, using its uniform convergence on compact sets. For nonnegative \(l_Q\) equal to these infima, Hölder or direct minimization gives
\[
 \sum_Q l_Q |Q|(\mu(Q)/|Q|)^{-w}
 \ \ge\ (\tau_j+\varepsilon)^{-w}
             \left(\sum_Q l_Q^{1/(1+w)} |Q|\right)^{1+w}.
\]
Exhaust the window, applying Fatou to nonnegative terms. The Gaussian integral equals
\[
 \left(\int \phi_V^{1/(1+w)}\right)^{1+w}
    =L(w)(\det V)^{w/2}.
\]
Since \(\det V_{j-1}=P_{j-1}^d/(\det A)^2\) in the limit, this proves (6). The same box proof on the whole torus with density one gives (7): replace \(P_1\) by its value at X, use the analyst lattice bound, and use independence of the Haar X from A and from the initial design. Nonnegative continuous unbounded multipliers needed below follow by truncation and monotone convergence.

## 4. Assemble the lower bound

Apply the clipped quantization converse of [the two-batch calculation, §4](twobatch_constant.md) to the full list of original visits after stage m. Among the earlier visits only \(o_P(T)\) lie in a ball of radius \(\sqrt{b_m b_{m-1}}\) about \(z_m\). This follows by the same old-mass argument using (5) at \(m-1\), or Haar uniformity when \(m=1\). The ball is large compared with \(b_m\), and visits outside have losses larger than any fixed multiple of \(T^{-\gamma}\) with high probability by nondegeneracy and global separation. The fraction available for placement is at most \(\tau_{m+1}+o_P(1)\). For fixed \(\eta>0\) use \(\eta T\) fictitious safety centers for the clipping lower bound. Taking subsequential limits, removing clipping on compact spectral restrictions and exhausting the spectra as in that calculation gives
\[
 \liminf T^\gamma E D\ \ge\
 \frac{Z_d}{2} E[(\det A)^{-1/d}P_m(\tau_{m+1}+\eta)^{-2/d}].
 \tag{8}
\]
For rigor on restrictions one can use continuous cutoffs from below on compact positive spectra, with values between zero and one and increasing to one, before applying bounded convergence. No upper moment bound on the sequence of designed covariances is needed.

The last fraction is known before stage m responses since the original policy spends T visits in total. Apply (6) at \(j=m\) with \(e=1\). The preceding variance factor enters at power \(d w_m/2=\theta\). Minimize the product of the two cost factors at fixed sum of the two remaining fractions, including the added slacks. The minimum of \(x^{-u}y^{-v}\) at \(x+y=l\) is \(((u+v)/u)^u((u+v)/v)^v l^{-u-v}\). Thus the merged remaining budget factor depends only on the fractions up to \(m-1\). This measurability is essential when batch lengths depend on data.

Continue backwards. At stage j the power is \(e_j\); each step contributes \(C^{e_j}L(w_j)(\det A)^{-w_j}\) before minimizing the merged cost. Stage 1 instead contributes \(C^{e_1}\) from (7). Together the budget multipliers yield
\[
 (1+m\varepsilon+\eta)^{-\gamma}\prod_{j=1}^{m+1}(\gamma/w_j)^{w_j}.
\]
The determinant factor in (8) picks up exactly the additional powers \(w_2,\dots,w_m\). This proves the lower bound (1) on sending \(\varepsilon,\eta\) down to zero. The argument includes randomized designs since original coins are in the filtration from the outset.

## 5. Attaining the coefficient

Fix a small fraction \(\rho>0\) for the [moment backup](UPPER.md), running in exactly the same R batches with independent errors. The main policy ignores its feedback. Put \(\tau_j=(1-\rho)w_j/\gamma\) with immaterial rounding. Begin with a uniform lattice of \(\sim \tau_1 T\) observations. For \(2\le j\le m\), draw \(\sim\tau_j T\) independent measurement sites with lift
\[
 x=z_{j-1}+b_{j-1} y,\qquad
 y\sim N(0,(1+w_j)V_{j-1}),
\]
wrapping modulo one. Use any positive definite fallback on a failed covariance check. Refit the exact posterior after each batch. In the last batch place \(\sim\tau_{m+1}T\) points using an arbitrarily close Gaussian quantizer for the scaled variable \(B_m^{1/2}(X-z_m)/b_m\) with fitted covariance \(B_m^{-1/2} U_m(z_m)B_m^{-1/2}\), mapping back to torus coordinates. The quantizer can be projected into a ball of radius \(\log T\) in scaled coordinates when bounding clipped loss, since on this ball projection does not increase distance. No arbitrary global optimization over all T visits is needed.

The entire induction (5) applies to this design without analyst augmentation. At each stage the fitted parameters stay on compact positive spectral ranges with arbitrarily high probability, and the Gaussian sampling density is bounded below on fixed windows there. The first grid gives \(U_1(z_1)\to C\tau_1^{-2\alpha}I\). For later stages write \(\psi_j(y)=\phi_{(1+w_j)V_{j-1}}(y)\). In the local coordinates of §1 the full design has density, at the latent X,
\[
 p=\tau_j\psi_j((X-z_{j-1})/b_{j-1})
\]
in the sense of (4) in probability with this moving right side. To see this, condition on all prior data and the true field when generating the new independent design coins. For a fixed test, a change of variables gives the stated limit for its mean, uniformly on the compact parameter and y-windows, since \(h_j/b_{j-1}\to0\) and nonlocal wraps make a vanishing contribution. Its conditional variance is \(O(h_j^{2\nu})\) by the same identity \(T h_j^{2\nu+d}=b_{j-1}^d\). For older visits, their rescaled mass on each fixed window vanishes in probability as shown in §3. Integrating the compact microscopic test against the preceding Gaussian density on that window gives a bound by a constant times the older window mass. With total variation error one must first truncate this nonnegative microscopic integral at one and use Markov, since its supremum can grow. This proves convergence in probability of the old contribution to zero.

Consequently (4) and (5) imply, in probability,
\[
 P_j-C[\tau_j\psi_j((X-z_{j-1})/b_{j-1})]^{-2\alpha}\to0 .
\]
To identify its conditional limiting moments, take joint subsequential limits of previous transcript parameters and this displacement. By (5) its limiting conditional density given these parameters is \(\phi_{V_{j-1}}\), with A included via the consistent previous curvature estimate. In the limit system, for \(w_j=2\alpha e_j\),
\[
 \int\phi_V(y)\,\phi_{(1+w_j)V}(y)^{-w_j}\,dy
   = L(w_j)(\det V)^{w_j/2}.
\]
The integral is finite for each positive definite V. Thus (6) is attained with equality without slacks in the **limit system** at the needed powers. Iteration gives exactly the right side of (1) times \((1-\rho)^{-\gamma}\) for the limiting expected placement coefficient.

This computation makes no claim that finite-T main placement coefficients are uniformly integrable. For each fixed clipping level use (5), the uniform Gaussian quantization result on compact spectra and local Taylor comparison to bound the upper limit of the clipped normalized expected loss by the limiting expected placement coefficient just calculated. Indeed one can first use continuous compact spectral cutoffs, bounding the complementary contribution by the clipping level times its probability, then exhaust the spectra. The backup has a bounded normalized \(1+\delta\) moment at each fixed \(\rho\) across all horizons, and the combined gap is no larger. Remove clipping and then take \(\rho\downarrow0\) to obtain (1).

## Examples

* With only two batches, the optimal first fraction is \(d\alpha/(1+d\alpha)\), and the analysis reduces to the global-grid case.
* With \(d=4,\ \nu=5/2\) and \(R=3\), \(\alpha=1/6,\ \theta=2/3,\ a_1=1/6<1/5\). The cost powers are \(2/9,1/3,1/2\). The proposed leading split is **4, 6 and 9 visits out of every 19**. In batch two a Gaussian location approximation is widened by a factor \(4/3\) in covariance. The expected gap has power \(19/18\). A fourth batch reaches the unrestricted constant by [strict localization](SATURATION.md).
* The proof depends on many smoothing neighborhoods fitting inside the conditional location window. At \(a_{m-1}=1/(2\nu)\) the last local averaging step (3) is unavailable. In particular, substituting equality into (1) is unsupported.
