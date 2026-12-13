# Planar moment mismatch and the limiting law of a sharp policy

**Verdict.** The divergence in [mean_lower_check](LOWER_AUDIT.md) survives. In the model of [SHARP](SHARP.md), an asymptotically sharp mean in dimension two forces diverging normalized RMS. [POWERS](POWERS.md) gives bounded, attainable optimal normalized RMS for a different policy. Both assertions hold for every allowed polynomial lower bound on the report count. Here “sharp” requires convergence to the leading constant. A bounded multiple of the optimal mean allows bounded RMS, and no horizon-dependent universal divergence rate follows even for sharp sequences.

There is a stronger two-dimensional conclusion. Every asymptotically sharp RMS policy pays **exactly \(9/8\)** of the optimal asymptotic mean. In fact, asymptotic sharpness in either objective determines the entire limiting distribution of normalized loss. The proof below uses a planar geometric inequality in addition to distortion mismatch.

## Source and transfer checks

[Graf, Luschgy and Pagès, pp. 130–131, (2.2)–(2.10), Theorem 1](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=4) use at most \(n\) centers, powered error asymptotic to the optimum, nonzero absolutely continuous part and a moment strictly above the design order. All orders are positive. The design order here is \(2p\), the test order \(2s\). Their mismatch lower bound for a Gaussian density \(g\) involves
\[
 J_{2s,m}\left(\int g^{m/(m+2p)}\right)^{2s/m}
                 \int_{\{g>0\}}g^{1-2s/(m+2p)} .
\]
At \(s=p+m/2\) the second integral is infinite since the entire space has infinite volume. The theorem includes equality at this threshold. The upper bounds elsewhere in that paper for particular optimal quantizers are unnecessary. The same source, (2.5)–(2.6), gives center measure convergence for asymptotically optimal lists. Both results apply along integer budgets tending to infinity with skips and repetitions. A violating subsequence has a strictly increasing further subsequence, and one can fill missing indices with exact minimizers.

Here and below \(p=1,2\) suffice. The proof also covers fixed sharp \(p\) throughout the sufficient range of POWERS. To avoid the different Zador conventions in the notes, write
\[
 W=(\det A)^{-1/m},\quad c_*=C(1-\lambda q_*)^{-2a},\quad
 F=\tfrac12 c_*q_*^{-2/m},\qquad
 Z_p=2\pi J_{2p,m}^{1/p}(1+2p/m)^{1+m/(2p)}.
\]
Thus sharpness means \(E X_T^p\to E(F Z_p W)^p\) for \(X_T=D/r^2\).

* The auxiliary continuum data are acquired after freezing the original reports. With cloud and independent coins fixed, the observation likelihood at a complete transcript is the product at its successive realized sites. This preserves Gaussian regression and allows a data-dependent posterior-mean maximizer \(w\). The change of variables in [DENSE §3](../tolerance/DENSE.md) conditions on the data and the residual independent of the standardized gradient. Its injectivity test involves only these quantities. A critical point in the ball can fail to be the maximizer only if the maximizer is outside it, on the injectivity event. Tightness and exhaustion control this error. No conditioning on the latent curvature \(A\) is used in total variation.
* In the notation of [mean_lower_check, (A) and (D)](LOWER_AUDIT.md), use one sufficiently slow deterministic diagonal of augmentation, safety fraction, observable spectral cutoff \(G\), and clipping height. Use (A) at \(p\) and any fixed additional test moment if needed. For the distribution result also require, for each positive rational \(t\),
\[
 \Pr(X_T>t)\ \ge\
 E\!\left[1_G\int 1_{\{\tfrac12 L^{2/m}d(y,P^+)^2>t+\eta_T\}}g_\Gamma(y)\,dy\right]-o(1)                         \tag{1}
\]
where \(\eta_T\to0\). Impose \(\eta_T=1/j\) for the first \(j\) rationals at stage \(j\). At each fixed stage the outer reports exceed the required gap with high probability, inner Taylor comparison is relative, and enlargement reduces distance. Apply conditional TV to this bounded indicator after the unconditional comparison. Delay each stage until the finite set of errors is below \(1/j\). For a cloud benchmark the normalized benchmark difference tends to zero in every fixed \(L^s\) by independent nearest-site moments given the field. This also transfers sharpness and weak limits.
* Couple horizons with the same field. Write \(R=S/b^2\), \(n=K+\lceil\delta L\rceil\), \(q=K/L\), \(d_T=1+\epsilon-qL/T\). On \(G\), the random Gaussian integral \(H_{p,T}=2^{-p} L^{2p/m}\int d(y,P^+)^{2p}g_\Gamma(y)\,dy\) satisfies
\[
 H_{p,T}\ge
 \left[\tfrac{Z_p}{2}(n/L)^{-2/m}(\det R/\det B)^{1/m}\right]^p-o(1)
 \ge\left[\tfrac{CZ_p}{2}(n/L)^{-2/m} d_T^{-2a}(\det B)^{-1/m}\right]^p-o(1).
\]
These are absolute error bounds on each fixed compact at fixed positive \(\delta,\epsilon\), so they can be imposed on the same diagonal. Put \(H_{p,T}=0\) off \(G\). The deficit below \((F Z_p W)^p\) vanishes in probability by allocation optimization and \(B-A=o_p(1)\), hence in mean by domination. The clipped comparison (A) gives \(E H_{p,T}\le E X_T^p+o(1)\). Sharpness forces \(L^1\) convergence to \((F Z_p W)^p\) and squeezes both intermediate expressions in probability. Uniqueness of the split and the trace precision inequality then force \(n/L\to q_*\), \(R\to c_*I\), \(\Gamma\to\Gamma_*=c_*A^{-1}\) in probability. The matrix step uses bounded sum and converging product of the precision eigenvalues, with equality at the arithmetic-geometric mean bound.
* From any subsequence extract almost sure convergence of these quantities and \(H_{p,T}\), with \(G\) eventually true. At each such outcome transport the enlarged list by \(\Gamma_*^{1/2}\Gamma^{-1/2}\). Both the norm and the inverse norm tend to one. For the fixed law \(g_{\Gamma_*}\), the transported list has \(n^{2p/m}\)-scaled \(2p\)-power distortion converging to \(Z_p^p(\det\Gamma_*)^{p/m}\). Only deterministic Gaussian integrals are transported. The latent \(A\) enters after the conditional comparison. Theorem 1 and Fatou now prove the mismatch obstruction at all fixed \(s\ge p+m/2\). Alternatively the limiting law below proves it in the plane.

## The sharp planar law

Set \(m=2\). Let \(U\) be uniform on the regular hexagon of area one centered at the origin. Let \(V_p\) be independent with \(\Pr(V_p>v)=v^{-(1+p)}\) for \(v\ge1\), and take both independent of \(W\). Then any sharp sequence satisfies
\[
 \boxed{X_T\ \Rightarrow\ X_\infty=2\pi(1+p) F W |U|^2 V_p .}            \tag{2}
\]

**Planar geometry.** [Fejes Tóth’s sums-of-moments theorem, as stated and proved by Gruber, (1)](https://www.dmg.tuwien.ac.at/gruber/gruber_arbeiten/short1.pdf#page=1) applies on a square with any finite set of centers and any nondecreasing function of Euclidean distance. In particular it applies to the indicator of exceeding a radius. For uniform measure on a square of area \(a\) and \(k\) centers, the nearest distance stochastically dominates \(\sqrt{a/k}\,|U|\). Also \(J_{2s,2}=E|U|^{2s}\) for every fixed \(s>0\). The lower bound follows from the same theorem. For the upper bound cover the unit square with the cells of a regular hexagonal tiling of cell area \((1+n^{-1/4})/n\) intersecting it. Their number is at most the reciprocal cell area plus \(O(\sqrt n)\) by the boundary strip, hence at most \(n\) eventually. Summing full cell moments gives the matching limit.

**Localizing the geometry.** Fix an outcome of the almost sure subsequence above. Put \(g=g_{\Gamma_*}\), \(\rho=g^{1/(1+p)}/\int g^{1/(1+p)}\), and denote the transported lists by \(P_n\), retaining their subsequence indexing implicitly. For \(Y\) with density \(g\), every \(z_n\to z>0\) satisfies
\[
 \liminf\Pr\{\sqrt n\,d(Y,P_n)>z_n\}
 \ \ge\ \int g(y)\Pr\{|U|>z\sqrt{\rho(y)}\}\,dy.                        \tag{3}
\]
Partition a fixed box into finitely many half-open squares \(Q\). Assign the contained centers to each square and add a grid on its boundary with mesh at most \(n^{-3/4}\). The local distance to this set is at most the global distance plus \(O(n^{-3/4})\), by intersecting the segment to any exterior nearest point with the boundary. By (2.5)–(2.6) of Graf, Luschgy and Pagès, the local count divided by \(n\) tends to \(\int_Q\rho\), since boundaries have zero limiting mass and the added count is \(o(n)\). The indicator inequality of Fejes Tóth therefore gives the contribution
\[
 |Q|\inf_Q g\ \Pr\!\left\{|U|>z\sqrt{|Q|^{-1}\int_Q\rho}\right\}
\]
as a lower bound on the limit inferior from \(Q\). The threshold perturbation \(O(n^{-1/4})\) after scaling vanishes by continuity of the hexagon radial law. Refine the partition, then exhaust the plane, to obtain (3).

**Equality by sharpness.** Apply (3) to the integral in (1), using the near-isometric transport and \(n/L\to q_*\). Fatou shows that each weak subsequential limit stochastically dominates the unconditional mixture of \(|U|^2/(2q_*\rho(Y))\). For precision, Portmanteau on each closed ray \([t,\infty)\) bounds the limit probability from below by the limsup of the original open-tail probabilities. Take rational thresholds decreasing to any given threshold. Tightness follows from the bounded \(p\)-moment. Under \(Y=\Gamma_*^{1/2}Z\) with \(Z\) standard planar Gaussian,
\[
 \rho(Y)^{-1}=2\pi(1+p)\sqrt{\det\Gamma_*}\,
                   \exp\!\big(|Z|^2/[2(1+p)]\big).
\]
The exponential factor has the law of \(V_p\) and \(\sqrt{\det\Gamma_*}=c_* W\). This gives the mixture in (2). Its \(p\)-th moment is exactly \(E(F Z_p W)^p\), since \(E V_p^p=1+p\). Lower semicontinuity implies \(E(X^\prime)^p\le E X_\infty^p\) for any weak subsequential limit \(X^\prime\). Stochastic domination and equality of this strictly increasing moment force equality of the laws. This proves (2).

For \(0<s\le p\) the moments converge to
\[
 [2\pi(1+p)F]^s E W^s\,J_{2s,2}\frac{1+p}{1+p-s}.
\]
For \(s<p\) use bounded \(p\)-moments, and at \(s=p\) use sharpness. At \(p=2,s=1\) the ratio to the optimal mean is \(3(3/2)/4=9/8\). At \(p=1\) the limit law has infinite second moment, forcing diverging normalized RMS by lower semicontinuity. More precisely, if \(R_*\) denotes the sharp normalized RMS constant, then
\[
 \lim_{x\to\infty}x^2\Pr(X_\infty>x)
   =(4\pi F)^2 E W^2\,J_{4,2}=\tfrac4{27}R_*^2 .
\]
Condition on the multiplier of \(V_1\) and use monotone convergence. This takes the horizon limit first and supplies no estimate at a growing threshold.

## Backup and scope

The original isotropic backup using only inverse minimum curvature would not justify \(p=2\). The anisotropic correction in POWERS is sufficient. The gradient change of variables contributes a determinant factor. For \((\det A)^{-u}\), \(1<u<2\), integrating a diagonal entry of the Hessian costs the complementary minor to power \(1-u\) times a uniformly bounded translated Gaussian singular integral. Iterate on the block, using Gaussian decay on off-diagonal entries. This gives \(E W^s<\infty\) for \(s<4\) in dimension two. It also gives \(E\lambda_1^{-t}<\infty\) for \(t<2\) by Hölder with slack and Hessian supremum moments.

In dimension two the two backup terms in POWERS (3), up to logarithms, are bounded by \(L^{-1}(v+\lambda_1)^{-1}\) and \(W\). At \(s=2+\eta\) with \(\eta>0\) small the first term's moment is at most
\[
 C_t T^{-s\zeta+\alpha(s-t)/(2\nu)},\quad t<2,
\]
so first choose \(\eta\) small and then \(t\) near 2 for strict negative exponent. The second term is integrable at that order. Superpolynomial pilot failures cost negligible moments by path supremum tails. On the less rare main-design failures Hölder absorbs the backup logarithms. The rounded rectangle count is legal by using the first \(j\) ordered widths that exceed the target spacing. Other directions take one interval. Perturbation of the fitted singular values by \(O(v)\) gives the displayed lower bounds on the metric denominators. For the main design, each safety grid has count \(\gtrsim_\delta T^\zeta/\log^2 T\), and \(\kappa<\zeta/2\) makes the smallest side large relative to the equal spacing. The resulting determinant envelope times a Gaussian polynomial has moment strictly above 2 by Hölder. Standardized gradient moments are used without conditioning on path success. The witness is chosen before the independent snapping reserve is exposed, so all fixed snapping moments transfer with no maximum over centers.

Finally use this same anisotropic safety and backup with mean-targeted principal centers. For every fixed positive safety fraction and fixed accurate stencil, normalized RMS is bounded and the limiting upper mean can be made arbitrarily close to optimal. Given any deterministic \(M(T)\to\infty\), choose successive fixed designs with eventual mean excess at most \(1/j\) and eventual RMS bound \(B_j<\infty\). Delay stage \(j\) until also \(M(T)\ge j B_j\) thereafter. This yields a sharp-mean sequence with RMS diverging but \(o(M(T))\). There is no universal divergent lower scale without an additional constraint on the speed of approach to the sharp mean.
