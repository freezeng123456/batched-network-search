# Expected best-visit loss for a smooth Matérn draw

## Statement

On the known flat unit torus of dimension \(m\ge2\) use the [problem's continuous prior](problem.md), with \(2<\nu<3\). Allow either continuum access or a visible cloud of \(N\ge T\) independent uniform sites independent of the prior. Every one of T visits, including any repeat, returns its true value plus independent standard Gaussian noise. The policy may report at most L distinct visited points. Let D be the gap of its highest true reported value below the continuous maximum. With \(L=T\) all visits can count. This is the continuous benchmark in [Kim, Sanz-Alonso and Yang (2.4)](https://arxiv.org/pdf/2210.10962#page=5). The cloud benchmark in [their (2.3)](https://arxiv.org/pdf/2210.10962#page=4) has the same answer in the regime below.

Let \(X=\arg\max f,\ A=-D^2 f(X),\ a=(\nu-1)/(2\nu),\ b=T^{-a},\ h=T^{-1/(2\nu)},\ r=bL^{-1/m}\). Assume \(T^\zeta\le L\le T\) for some fixed \(\zeta>0\), \(L/T\to\lambda\) and, if applicable, \(Nb^m/L\to\infty\). Let \(C=c_{m,\nu}\) be the sharp coordinate variance constant in [the gradient theorem](../GRADIENT.md). Let \(J_m\) be the optimal limiting coefficient of the mean **squared Euclidean distance** to k points for the uniform law on a unit cube, after multiplying by \(k^{2/m}\). Write
\[
 s_m=m/(m+2),\qquad
 Z_m=J_m\left(\int_{\mathbb R^m}\phi_m^{s_m}\right)^{1/s_m}
     =2\pi J_m (1+2/m)^{(m+2)/2},
\]
where \(\phi_m\) is the standard normal density.

The proposed sharp equivalent is
\[
 \boxed{\displaystyle\lim_{T\to\infty}\inf_\pi \frac{E D_\pi}{r^2}
   =\frac{Z_m C}{2}\,
    \frac{E[(\det A)^{-1/m}]}{q_*^{2/m}(1-\lambda q_*)^{2a}},
 \qquad q_*=\min\{1,1/[\lambda(1+am)]\}.}                            \tag{1}
\]
Use \(q_*=1\) for \(\lambda=0\). For any fixed stencil accuracy and fixed positive safety fraction in §4 the policy has \(\|D\|_p=O(r^2)\) for each fixed \(1\le p<2\). The proof of (1) takes these design parameters to zero after the horizon limit. It makes no assertion of uniform computational efficiency. The anchor, backup, and Gaussian regression here use the known torus. The scope differs from the unknown-manifold exact-hit result.

## 1. Gaussian quantization and a bounded comparison

For \(Y\sim N(0,\Gamma)\), \(\Gamma\succ0\), write \(V_k(\Gamma)=\inf_{|P|\le k} E d(Y,P)^2\) using ordinary Euclidean distance. By [Zador's theorem as stated by Graf, Luschgy and Pagès](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=4),
\[
            k^{2/m}V_k(\Gamma)\longrightarrow Z_m(\det\Gamma)^{1/m}.
                                                                         \tag{2}
\]
The positive extra moment required holds for every Gaussian, and the density integral gives the displayed determinant power by a change of variables. This convergence is uniform on compact positive spectral ranges. Transport any competing list by \(\Gamma'^{1/2}\Gamma^{-1/2}\) to compare the errors up to its squared operator norm. The reverse inequality follows by transport back, so compactness suffices.

A safety list of at most k centers for standard normal coordinates covers every \(z\in\mathbb R^m\) with
\[
                 d(z,P)\le C_m k^{-1/m}(1+|z|)^2.                     \tag{3}
\]
Include zero. For \(j\ge0\) place \(\lfloor k2^{-j-2}\rfloor\) grid centers in the ball of radius \(2^j\) whenever this count is positive, using a covering of radius \(C_m 2^j\lfloor k2^{-j-2}\rfloor^{-1/m}\). Use the first ball containing z, or zero when its count vanishes. This proves (3), adjusting constants for small k. Multiplication by \(\Gamma^{1/2}\) gives the corresponding bound on the original coordinates.

For \(0\le K\le L\), \(M>0\) and fixed \(\delta>0\), uniformly in all lists P of at most K points and \(\Gamma\) in a compact positive spectral range,
\[
 E\min\{M,L^{2/m}d(Y,P)^2\}
 \ \ge\ \frac{Z_m(\det\Gamma)^{1/m}}{(K/L+\delta)^{2/m}}
             -o_L(1)-e_\delta(M),\qquad e_\delta(M)\to0.               \tag{4}
\]
Append \(\lceil\delta L\rceil\) safety centers. The full squared error of the enlarged list after scaling is bounded by the clipped old error plus the part of \(C_\delta(1+|\Gamma^{-1/2}Y|)^4\) above M. Its expectation there tends to zero uniformly. Apply (2) to the new list. This clipping step avoids assuming total variation alone controls moments.

## 2. Converse

Freeze an arbitrary original transcript and list, then augment them for analysis with at most \(\epsilon T\) observations at fixed \(\epsilon>0\) as in [the dense converse](../tolerance/DENSE.md), §§3–4. Equivalently use a sublinear consistent pilot and a stable stencil with a fixed positive fraction of the added observations. The analyst can ignore earlier data in choosing the additional visits. For continuum queries the same pilot works on a virtual fine grid or by §3 below. The deterministic [gradient precision bound](../GRADIENT.md) and the [posterior location proof](../tolerance/DENSE.md) integrate over the adaptive design. With w the posterior mean maximizer, \(B=-D^2\bar f(w)\), S the posterior gradient covariance there, the following hold:
\[
 w-X=O_p(b),\quad B-A=o_p(1),\quad
 Y=B^{1/2}(X-w)/b\ \text{ has conditional law within }o_p(1)
       \text{ in TV of } N(0,\Gamma),
 \quad \Gamma=B^{-1/2}(S/b^2)B^{-1/2}.
\]
Differences use local lifts. Spectra and inverse spectra of \(B,S/b^2\) are tight. All statements about B may be restricted to positive-definiteness with arbitrary fallbacks on the negligible complementary event.

Take the K distinct original reports within \(\sqrt{bh}\) of w. The others have gap larger than \(Mr^2\) with probability tending to one for every fixed M, by local quadratic growth and the positive pathwise gap off a neighborhood of X. All K inner reports use original readings at distance \(o(h)\). For \(q=K/L\) the precision bound gives
\[
 (\det\Gamma)^{1/m}
 \ \ge\ C(1+\epsilon-qL/T)^{-2a}(\det B)^{-1/m}-o_p(1).
\]
Transform the K locations as for Y, obtaining P. Taylor expansion at X and continuity of the Hessian give the unconditional lower bound
\[
 D/r^2\ \ge\ \tfrac12\min\{M,L^{2/m}d(Y,P)^2\}-o_p(1)
\]
for fixed M, by relative error on spectral truncations. The right side before the negligible error is bounded, so the inequality holds for lower limits of expectations. The list and the spectral truncation are measurable under the augmentation. Apply conditional TV and (4) on each such truncation. Take the minimum over \(0\le q\le1\) of
\[
                   (1+\epsilon-qL/T)^{-2a}(q+\delta)^{-2/m}.
\]
Pass to the horizon limit first, then remove M and the spectral restrictions. Tightness allows exhaustion, for instance by first keeping \(\det B\) in a compact positive interval and using bounded continuous cutoffs. Use \(B-A=o_p(1)\) and \(E(\det A)^{-1/m}\le E l^{-1}<\infty\) from [INSURANCE](INSURANCE.md), with \(l=\lambda_{\min}(A)\). Let \(\epsilon,\delta\downarrow0\). Maximizing the reciprocal to the power \(m/2\) reduces to maximizing \(q(1-\lambda q)^{am}\), with unique optimum \(q_*\). This proves the lower bound along arbitrary policy sequences. For the cloud benchmark subtract the expected discretization gap, which is \(O(N^{-2/m})=o(r^2)\) by an independent nearest-site estimate at X and finite Hessian sup moments.

## 3. A pilot with polynomially rare failures

Here and below “polynomially rare” means probability \(O(T^{-c})\) for some \(c>0\) at the fixed parameters. Use the [insurance procedure](INSURANCE.md) with its [cube count](PATCHES.md). Retain the anchor u and the insurance list, scheduling the latter observations after all decisions. On a cloud split off independent positive fractions for training and for snapping before any observations. Use only the training fraction up to placement. For an unordered set, use a uniformly random ordering and condition for snapping on the ordered training tuple alone, never the sorted ranks. The reserve tuple is independent of the training tuple, path and training noises. The two placement steps can share this reserve.

Include a sublinear global batch on a grid at scale \(g\asymp T^{-\beta}\) with \(0<\beta<\min(a,1/(2\nu+m))\). In each cube take the same stable quadratic fit as in INSURANCE, with \(\lceil g^{-2\nu}\rceil\) readings per node. This costs \(O(g^{-m-2\nu})=o(T)\). The grid is stable since \(Ng^m\) grows at least polynomially. Use the predictions of the polynomials and their derivatives in their own cubes. The estimates (2) there imply simultaneous errors, for orders \(j=0,1,2\), at most \(C(\log T)^2g^{\nu-j}\) with probability \(1-O_D(T^{-D})\) for all D. For any transcript containing this batch the posterior mean \(\bar f\) satisfies the same derivative error bounds with changed constants at the same probability. Indeed a conditionally independent posterior replica has the same joint law with the transcript. Subtract the two functions via their common grid predictor. Given the transcript the difference has the law of \(\sqrt2(f-\bar f)\) by Gaussian regression with the realized observation sites. The assertion applies to every further adaptive acquisition, including in the converse. A measurable choice of maximizer of \(\bar f\) is denoted w.

Choose \(\eta>0\) sufficiently small that [the separation estimate](INSURANCE.md) (1) at \(R=T^{-\eta}\) and tolerance \(T^{-\beta\nu/2}\) has a polynomially small right side. Take \(0<\kappa\) sufficiently small that
\[
 \kappa<\min\{(\nu-2)\eta,\ \beta(\nu-2),\ (\nu-2)/(2\nu)\},
 \qquad \eta<1/(2\nu).
\]
Except with polynomially small probability, both w and u are within R of X, \(l\ge T^{-\kappa}\), and throughout the ball of radius \(4R\) about X,
\[
        -D^2 f(z)=A+o(l),\quad -D^2\bar f(z)=A+o(l)                     \tag{5}
\]
in operator norm. Here the small terms on these events have deterministic vanishing ratios, by the global batch and Hessian modulus. Use \(E l^{-1}<\infty\) to discard smaller l. The pilot gives
\[
                      |u-X|\le b(\log T)^{O(1)}/l=o(h).
\]

Reserve \(K=\lfloor q_* L\rfloor-\lceil 2L/\log T\rceil\) main placements, with \(q_*\) computed at \(L/T\). For sufficiently large T the count is positive. Reserve deterministic caps for all sublinear operations and insurance visits with room to spare, padding as necessary. There remain \(n\sim p_0T\) observations where \(p_0=1-\lambda q_*>0\). Make these at a fixed finite gradient stencil of accuracy \(\xi>0\) from [GRADIENT](../GRADIENT.md), centered at u and scaled with n. The training cloud fill distance is \(o(h)\) outside a polynomially rare event since \(Nh^m\) grows at least polynomially. Use nearest training sites and the actual sites for regression. From here on w, B and S refer to the transcript immediately before placement.

The posterior gradient covariance at u is bounded by \(C_\xi b^2 I\) on this geometry event by the deterministic stencil bound, even though u is chosen adaptively. A conditional Gaussian tail therefore gives \(|\nabla\bar f(u)-\nabla f(u)|\le C_\xi b\log T\) except with polynomially small probability. Since \(|\nabla f(u)|\le b(\log T)^{O(1)}\), (5) and stationarity at w imply
\[
          |w-u|\le b(\log T)^{O(1)}/l=o(h).
\]
Apply the stencil covariance bound again at w using its uniformity over \(o(h)\) target shifts. The precision bound gives a uniform lower eigenvalue. Thus outside a polynomially rare event
\[
        c I\preceq S/b^2\preceq C' I,\qquad B=A+o(l),                    \tag{6}
\]
where \(c,C'\) can be taken independent of sufficiently small fixed \(\xi\) for all sufficiently large T depending on it. Moreover \(S/b^2\to C p_0^{-2a} I\) in probability in the successive limits \(T\to\infty,\ \xi\downarrow0\). Indeed for the total of \(n+o(T)\) readings the upper trace differs from its minimum by at most \(O(\xi)+o(1)\), and the upper precision trace in GRADIENT forces approximate equality of all eigenvalues.

Let \(\mathcal E\) combine the high-probability events above. Although this event need not be observed, the standardized variable
\[
             Z=S^{-1/2}\nabla f(w)
\]
is exactly standard Gaussian conditional on the fitted transcript, since w is a posterior stationary point. Use its **unrestricted** moments. On \(\mathcal E\), integrating the Hessian from X to w gives
\[
 |w-X|\le C b|Z|/l,\qquad
 |B(w-X)|\le C b |Z|,\qquad
 |\Gamma^{-1/2}Y|\le C|Z|.                                            \tag{7}
\]
The second bound uses the first and the absolute error \(o(l)\) in (5), and the last follows by taking the squared norm using \(\Gamma^{-1}=B^{1/2}(S/b^2)^{-1}B^{1/2}\). In particular \(w-X=O_p(b)\). The [continuous-location lemma](../tolerance/DENSE.md) §3 applies by (5)–(7) and global consistency. Equivalently one may use the continuous portion of [POSTERIOR_M](../POSTERIOR_M.md). We now have the conditional TV approximation of §2 before placement.

## 4. Placement and uniform integrability

Fix \(0<\delta<1/2\). Compute \(\Gamma\) from the posterior as in §2 whenever B is positive definite. Let \(k=K-\lfloor\delta K\rfloor\). Use a list of k points with Gaussian squared error at most \(V_k(\Gamma)+L^{-3}\). Such a measurable choice is available by enumeration of rational tuples and a countable infimum. This is a decision rule with no polynomial-time claim. Add \(\lfloor\delta K\rfloor\) safety points from (3) transformed by \(\Gamma^{1/2}\). Denote this combined set by P. Map each point y to \(w+b B^{-1/2}y\) modulo the torus and visit it, or snap it to the nearest reserve site. Report the distinct visits together with insurance visits, without exceeding L. Failed positive definiteness or fit checks can use arbitrary fillers alongside insurance. For continuum access the same rule needs no snapping.

Write \(W=L^{2/m}d(Y,P)^2\) on the good event and set it to zero off it for the moment bound. Equations (3), (6) and (7) imply
\[
               W\mathbf1_{\mathcal E}
                   \le C_\delta\,l^{-1}(1+|Z|)^4.
\]
This has bounded \(L^p\) norm for any fixed \(1\le p<2\), by Hölder with a slightly larger inverse curvature moment. No conditioning of Z on \(\mathcal E\) occurs. On \(\mathcal E\cap\{|Z|\le\log T\}\) the closest ideal point \(y_*\) in the transformed coordinates has a lift \(z_*\) within \(C_\delta b l^{-1}(1+\log T)^2=o(R)\) of X. This follows directly from the safety bound, \(r\le b\), \(\kappa<(\nu-2)/(2\nu)\) and \(\eta<1/(2\nu)\). The gradient at X vanishes and (5) compares the true Hessian with B on the entire segment. Thus the ideal gap divided by \(r^2\) is at most \((1+o(1))W/2\).

For a possible snapped visit use the global Hessian sup norm H. Taylor's inequality applied along the ascent direction at any z gives \(|\nabla f(z)|\le\sqrt{2H(f(X)-f(z))}\). Consequently the square root of the gap can increase by at most \(\sqrt{H/2}\) times the snapping distance. Choose the witnessing ideal point before revealing the reserve, using the training data and true path for analysis. Its snapping distance has conditional moments of every fixed order j bounded by \(C_jN^{-j/m}\). Thus the added square-root gap divided by r tends to zero in \(L^{2p}\) for every fixed p since \(N^{-1/m}=o(r)\) and H has all moments. One witness suffices.

On the excluded events, whose total probability is \(O(T^{-c})\) for some \(c>0\), use the insurance loss instead. Its normalized \(L^{p'}\) bound grows only polylogarithmically for any \(p<p'<2\). Hölder therefore makes the excluded contribution to the p-th moment tend to zero. This proves the stated log-free moment control and uniform integrability.

Finally compare the clipped variable \(\min(M,L^{2/m}d(Y,P)^2)\) to its Gaussian counterpart by conditional TV. For this step define the clipped quantity using transcript-based fallbacks everywhere and discard the complement of the good event at cost at most \(M\Pr(\mathcal E^c)\). In the Gaussian experiment the clipped expectation is at most \(\min(M,L^{2/m}(V_k(\Gamma)+L^{-3}))\). By (2), (6), tightness and \(B-A=o_p(1)\), its upper limit after \(T\to\infty,\xi\downarrow0\) is bounded by
\[
 E\min\left(M,\ Z_m[(1-\delta)q_*]^{-2/m}
                  C p_0^{-2a}(\det A)^{-1/m}\right).
\]
The above moment control for W is uniform in the successive limits for fixed \(\delta\). Let M grow, multiply by \(1/2\) from Taylor expansion, then let \(\delta\downarrow0\). This proves the matching upper bound in (1). The best visit over the whole transcript can only do better than the feasible reported list when \(L=T\), and the converse already covers that score.
