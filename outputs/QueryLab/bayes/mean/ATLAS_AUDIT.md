# Independent audit of the manifold upper bound

**Verdict.** I find no counterexample to (1) in [atlas placement](PLACEMENT.md) with [the geometric pilot](GEOMETRY.md), for each fixed smooth closed embedding, the specified Gaussian law, iid uniform sites, \(m\ge2,\ 2<\nu<3,\ L\ge T^\zeta\) with fixed \(\zeta>0\), and \(p=1,2\) separately. The infimum is over policies scoring the best of the reported visited sites. The argument uses the derivative bounds in [HEAT](../HEAT.md) and [LIMIT](../LIMIT.md), the continuous posterior location argument of [DENSE §3](../tolerance/DENSE.md), and the Gaussian quantization limit in [POWERS](POWERS.md) as inputs.

**First gap in a stronger interpretation.** The iterated limits prove an upper bound on optimal values. Merely sending the safety fraction to zero on a predetermined schedule loses the uniform moment bound supplied by (10), and qualitative conditional TV convergence alone does not pay this loss. A diagonal choice based on unknown geometry would also miss the point of a common policy. Sections 2–5 below repair this strengthening. They give one policy sequence for every fixed embedding by dropping the safety grid entirely. No common transition horizon across embeddings or efficient implementation follows.

## 1. Checks against failure

- The training fill radius \(e=d/U\) satisfies \(e=o(h)\) and \(N e^m\) is at least polynomial in \(T\). This is enough even at every potential anchor and for arbitrarily fast growth of \(N\). Independent permutation of an unordered cloud works provided the original sorted ranks and permutation are discarded. Reserve sites cannot be used to build the training nets or to decide any ideal placements.
- For each fixed embedding, compactness supplies a uniform local graph radius and prevents a distant sheet from entering a shrinking ball. The occupied displacement parallelepiped at radius \(t\) has volume at least \(ct^m\). Dividing the displacements by \(t\) gives a bounded inverse on the winning span and normal components \(O(t)\). Every inverse projection has a common derivative bound and its metric differs from identity by \(O(t^2)\) at the center. At X the gradient is zero, so the coordinate Hessian is a congruence without a first-derivative term. Snapping by projected distance uses the inverse only in the proof.
- The [patch count](PATCHES.md) applies in deterministic boxes before projections or refinement. Its conditional Gaussian shift is independent of the earlier cube indicators and of the Hessian oscillation on the selected inner ball. Keeping the global oscillation restriction under that conditioning would be a mistake. Packing transfers the simultaneous count to retained centers. The cap \(U^{4m+5}\) absorbs all fixed constants. The refinement cost divided by \(T\) is \(O(U^{4m+5-2\nu P})=o(U^{-1})\). The separation and inverse-curvature losses are polynomial, and \(U^2s^{\nu-1}T^\kappa=o(d)\). The backup only needs the superpolynomially accurate patch and fit events.
- Conditional on a training tuple the unobserved hypothetical noises may be assigned to all net points. At any fixed candidate the stencil error is Gaussian. The selected error need not be Gaussian. The risk identity in LIMIT (6) conditions on the observed hypothetical estimate, retaining a lower bound on posterior variance. The Gaussian gradient tail calculation in atlas placement (7) uses no such lower bound and can instead condition on the true gradient. The two conditionings serve different purposes. The independent posterior replica for global consistency uses the full sequential likelihood including all readings. For the law of \(X\) one can work locally after conditioning on the fitted transcript and the Gaussian regression residual, because the posterior gradient covariance at the fitted maximum is nonsingular. Clipping before the TV comparison is essential.
- For RMS, just bounding the inverse minimum eigenvalue up to order strictly below two is insufficient. In (12) the \(j\ge2\) terms use \(q/j<2\). The \(j=1\) term is bounded in \(L^q\) for some \(q>2\) by choosing \(q\downarrow2,\ t\uparrow2\) with the strict inequality in §5. The determinant estimate follows by a local change of variables for the gradient and Gaussian integration, and Hölder with slack covers partial products. This supports **polynomial** exceptional probabilities, including those below. Only the one ideal witness chosen before revealing the reserve needs an accurate snap. A uniform mesh bound at the final scale could introduce a false logarithmic restriction.

## 2. A common sequence of stencils

Use the stencil sequence of [SELECTION_AUDIT](../SELECTION_AUDIT.md), last section. Cap count, radius, total variation, inverse separation, inverse minimum fraction and inverse minor norm by \(U=\log T\), choosing increasing accuracy subject to these caps. Use the achieved flat objective divided by \(m\), denoted \(C_T\to C>0\), everywhere in the learner's rule. Keep the same \(n,K\), pilot and anisotropic backup. The proof parameter \(\zeta\) is not needed by the rule.

Here \(e/h_n\) and \(d/h_n\) vanish polynomially. The growing-radius heat-kernel comparison in that audit therefore loses only fixed powers of \(U\) multiplied by polynomially decaying errors. The minor interpolation, noise and Taylor estimates in atlas placement (3)–(5) likewise replace \(C_\xi U\) by a fixed polynomial in \(U\). Indeed normalized nodes have norm \(O(U)\), inverse minor norm \(O(U)\), and each noise average has standard deviation \(O(\sqrt U h_n^\nu)\). Use the modulus on balls of radius \(O(U h_n)\). The strict power margins on \(h_n^\alpha/\ell\) and \(d/h_n\) absorb these factors. In particular, with \(\mathcal E\) the resulting pre-reserve good event,
\[
 \Pr(\mathcal E^c)=O(T^{-c_0}),\qquad
 \widehat Z=-e_u/\sqrt{C_T}+o(1),\qquad
 e_z=(\widehat g_z-g_z)/b_n ,
\]
where the remainder is uniformly deterministic on \(\mathcal E\). The conditional TV error in atlas placement (9) tends to zero along this sequence by the same observed-estimate argument. More explicitly the covariance trace upper bound at every candidate and after an \(O_p(d)\) recentering is \(mC+o_p(1)\) in normalized units, while the precision test is fixed before passage to the limit. LIMIT (6) then has \(o(1)\) excess. The posterior Hessian interpolation standard deviation at the anchor is at most a polynomial in \(U\) times \(h_n^\alpha\). The Newton remainder still vanishes after division by \(b_n\).

For a later tail bound one needs the covariance of the **actual linear error at a fixed candidate**. Conditional on a training tuple satisfying the simultaneous geometry bounds, let \(P_z\) be the normalized posterior gradient covariance using that fixed stencil alone. Then
\[
 P_z\preceq\operatorname{Cov}(e_z),\qquad
 \operatorname{tr}P_z^{-1}\le m/C+o(1),\qquad
 \operatorname{tr}\operatorname{Cov}(e_z)\le mC+o(1).
\]
The first inequality follows by orthogonal projection. All errors are uniform over the net, by the cloud-fixed stencil estimates. The arithmetic and harmonic mean inequalities force \(P_z\to CI\) uniformly and then
\(\operatorname{Cov}(e_z)\preceq(C+o(1))I\).

## 3. A weighted tail bound at the selected anchor

For \(\tau=0,p/m\) and every fixed \(0<c<1/2\),
\[
 \sup_{T\ {\rm large}}
 E\left[\mathbf1_{\mathcal E}(\det A)^{-\tau}
               \exp\{c(|\widehat Z|+1)^2\}\right]<\infty.                 \tag{A}
\]
The determinant and error can be dependent. Use §2 and a slightly larger \(c'<1/2\) to replace the exponential by a constant times \(\exp(c'|e_u|^2/C_T)\). Condition only on a good training tuple, then sum over candidates \(z\) using \(\|X-z\|\le6d\). For each \(z\) the resulting expectation is \(O(d^m)\).

To see this, use the fixed charts of the pilot. Write \(F\) for the path in a fixed chart, \(x(v)\) for its parametrization, and \(K_\epsilon\) for normalized Lebesgue density on the gradient ball of radius \(\epsilon\). Integrate
\[
 \mathbf1_{\{\|x(v)-z\|<7d\}}
 K_\epsilon(\nabla F(v))\,|\det D^2F(v)|^{1-\tau}
                  \exp(c'|e_z|^2/C_T)\,dv
\]
over enlarged boxes and sum the integrals. At \(\tau=1\) use the determinant factor one. The local inverse function theorem at X and uniform frame comparison bound the desired marked quantity on \(\{\|X-z\|\le6d\}\) by a fixed multiple of the lower limit of these integrals as \(\epsilon\downarrow0\). The mark is constant in \(v\). Fatou suffices.

At fixed \(v,z\), conditional on a gradient in the unit ball, the Hessian and \(e_z\) are jointly Gaussian with uniformly bounded means and covariances. In particular regression can only decrease the covariance of \(e_z\), bounded in §2. Choose a Hölder exponent \(s>1\) with \(s c'<1/2\). The conditional exponential moment at \(s c'\) is uniformly bounded for large T. The other factor has all finite conditional moments because \(1-\tau\ge0\) for \(p=1,2,\ m\ge2\). The gradient density is uniformly bounded. Integration over the chart portion within \(7d\) costs \(O(d^m)\). Summing over \(O(d^{-m})\) candidates proves (A). Neither the selection event nor any path modulus event was inserted into a conditional Gaussian law.

## 4. A near-optimal Gaussian list already covers the necessary region

Take all \(k=K\asymp L\) slots for a Gaussian list with error within \(L^{-2p-2}\) of the infimum. Use distinct rational centers, which are dense among the competing tuples. There is no extra grid in the policy.

Here is the deterministic estimate. Write \(a_\Gamma=(\det\widehat\Gamma)^{1/(2m)}\) and normalize lengths by \(a_\Gamma\). In principal axes the normalized Gaussian is \(DZ\), \(Z\sim N(0,I)\), \(D=\operatorname{diag}(a_i)\), \(\prod_i a_i=1\). On \(\mathcal E\),
\[
 \min_i a_i=:a_-\gtrsim U^{-1/2} T^{-\kappa/2},\quad
 \max_i a_i\lesssim U^{1/2}T^{\kappa/2},\quad a_\Gamma\gtrsim U^{-1/2}.
\]
Use \(\kappa<\zeta/m\). Let \(P'\) be the normalized list. Its normalized additive optimization tolerance is \(o(k^{-1-2p/m})\).

Its \(2p\)-th power error is at most \(C_1 k^{-2p/m}\). For a comparison list use zero and the dyadic rectangle grids of atlas placement §4 with counts \(\lfloor k2^{-j-2}\rfloor\) up to radius \(2^j\ge U\). The shortest side permits subdivision since \(a_-(k/U)^{1/m}\to\infty\). The resulting distance is at most \(C k^{-1/m}(1+|Z|)^2\) up to \(U\). Beyond \(U\), the Gaussian tail beats the polynomial axis bound. These grids are only a proof of the error bound.

**A cheap deletion.** The rectangle \(D[-1,1]^m\) has fixed positive probability and fixed volume. For a large constant \(R_0\), a fixed positive part of its mass lies within \(R_0 k^{-1/m}\) of the list by the error bound. The Gaussian density is bounded, so at least \(c_1 k\) centers are within this distance of the rectangle. Among these, at least \(c_1 k/2\) have a neighbor at distance at most \(R_1 k^{-1/m}\) for a large constant \(R_1\). Otherwise disjoint balls of radius \(R_1 k^{-1/m}/2\) around the isolated centers violate the bounded volume of the enlarged rectangle, since \(k^{-1/m}=o(a_-)\). Removing a center with such a neighbor increases the error by at most a fixed multiple of the integral of \(d(y,P')^{2p}+k^{-2p/m}\) over its Voronoi cell. Sum over these disjoint cells and average. One deletion costs at most \(C_2 k^{-1-2p/m}\).

**Inserting a point.** For \(y=Dz\) write \(d_y=d(y,P')\). Inserting \(y\) saves at least
\[
 c_2\,d_y^{2p}\min(d_y,a_-)^m\exp[-(|z|+1)^2/2].
\]
Indeed integrate on the ball of radius \(\min(d_y/4,a_-)\) about \(y\), where the previous and new distances are at least \(3d_y/4\) and at most \(d_y/4\), respectively. Deleting first can only increase the gain from insertion. Near-optimality bounds the saving by the cheap deletion cost plus the tolerance.

Restrict to \(|z|\le R_T=\sqrt{\zeta\log T}/4\). Here \(d_y\ge a_-\) is impossible for large T since
\[
 (k^{1/m}a_-)^{m+2p}\exp[-(R_T+1)^2/2]\ \longrightarrow\ \infty .
\]
Indeed the exponent of \(T\) is at least \((\zeta/m-\kappa/2)(m+2p)-\zeta/32-o(1)>0\). The saving bound therefore gives
\[
 d(Dz,P')\le C_3 k^{-1/m}\exp[(|z|+1)^2/(2(m+2p))].                   \tag{B}
\]
All constants can be taken independent of the admissible axes. This argument only needs an approximately minimizing measurable list.

## 5. Completing the bound

Take \(\mathcal G=\mathcal E\cap\{|\widehat Z|\le R_T\}\). By (A) at \(\tau=0\), its complement has polynomially small probability. This threshold and the unknown geometric constants are for analysis only. Applying (B) in the original coordinates gives, for \(W=L^{2/m}d(\widehat Y,P)^2\),
\[
 W^p\mathbf1_{\mathcal G}\le
 C_4 \mathbf1_{\mathcal G}(\det A)^{-p/m}
       \exp\!\left[\frac{p}{m+2p}(|\widehat Z|+1)^2\right].
\]
Since \(p/(m+2p)<1/2\), (A) with a larger exponent makes the expectation on \(\{|\widehat Z|>R\}\) uniformly small as \(R\to\infty\). On the remaining set the right side is dominated by a constant depending on R times the integrable \((\det A)^{-p/m}\). This proves uniform integrability without quantitative TV convergence.

The ideal nearest center has projected displacement from \(x(X)\) at most
\[
 C_5 b_n\ell^{-1} k^{-1/m}\exp[(R_T+1)^2/(2(m+2p))]=o(h_n).
\]
This uses \(b_n/\ell=o(h_n)\) on the good event and \(k\gtrsim T^\zeta\). It survives the learner's target cutoff. The one-witness reserve argument and the square-root Taylor bound (11) now apply verbatim. The backup pays the polynomially rare exceptions by Hölder with \(q>p\).

For fixed clip level, use (9) for the full transcript-measurable list and drop the good-event indicator before the conditional comparison. Apply the compact-uniform Gaussian quantization limit with \(k=K\) and \(C_T\to C\). Send the clip to infinity using the uniform integrability just proved. This yields exactly (1), with the same allocation and a single geometry-independent schedule for each objective. The geometric backup is still required. The additional safety grid and its tuning parameter have been eliminated.

## 6. Consequence for scoring the same list at another moment

Use the anisotropic backup also for the mean-targeted list. With the same rule designed at \(p=1\) or \(2\), let \(s\ge1\) obey
\[
 s<\min(2m,p+m/2),\qquad
 2s\zeta(1/j-1/m)>\frac{\nu-2}{2\nu}(s-2j)
       \quad(1\le j<m,\ 2j<s).                                      \tag{C}
\]
Then \((D/r^2)^s\) is uniformly integrable. In particular a single sharp-mean policy has bounded normalized RMS in **every dimension \(m\ge3\)** for every \(\zeta>0\). At \(m=2,p=1\) this gives every moment strictly below two, stopping at the mismatch threshold. No optimal constant at the other moment is claimed.

For \(s\le m\) use (A) with \(\tau=s/m\) directly. For \(m<s<2m\) we need the following extra fact. Uniformly over the good training tuples, candidates and fixed chart points, the covariance between \(e_z\) and any true gradient or Hessian entry tends to zero. To check it, the normalized prior part of \(e_z\) is a bounded linear functional on the Cameron–Martin space with norm bounded by §2. Applied to any fixed smooth function it is bounded by
\[
 C_f\,\operatorname{poly}(U)h_n^{3-\nu}=o(1)
\]
by exact reproduction through degree two, Taylor's theorem, and the capped nodes and corrected weights. The derivative representers through order two on the finitely many closed chart boxes form a compact set in that Hilbert space by mean-square continuity. Approximate them by a finite net of smooth functions using density of finite spectral sums. The bounded norms and the fixed smooth test estimate give uniform convergence on this compact set. Stencil noises are independent of the derivative entries.

Thus the joint covariance of gradient, Hessian and \(e_z\) has eigenvalues uniformly above zero and below infinity, by §2 and nondegeneracy of the true jet. Given the gradient and \(e_z\), the conditional Hessian density is bounded by \(C\exp(-c\|H-M_0\|^2)\) at symmetric matrix \(H\), with an arbitrary translated mean \(M_0\). The integral of \(|\det H|^{1-\tau}\) is bounded uniformly in the translation for \(1<\tau<2\). Integrate the first diagonal entry, using a singularity of order \(\tau-1<1\) and a translated Gaussian. This costs at most a constant times the complementary principal determinant to the same negative power, independently of the root and the translation. Integrate the off-diagonal entries of that row and iterate. Null sets of zero complementary determinant do not affect the integral. This proves (A) at \(\tau=s/m\) by conditioning on \(e_z\) before integrating the Hessian.

Now (B) gives the exponential coefficient \(s/(m+2p)<1/2\) for \(W^s\), so the same truncation proves uniform integrability on \(\mathcal G\). For the geometric backup (12) in atlas placement, choose \(q>s\) sufficiently close to \(s\) to preserve (C). For each term \(j\), its \(q\)-th moment apart from logarithms is bounded by
\[
 C_t L^{-2q(1/j-1/m)}v_0^{-(q-jt)}
 \quad\text{for }0<t\le q/j,\quad t<2 .
\]
Take \(t=q/j\) if \(q<2j\), otherwise take \(t\) sufficiently close to two using strict slack. At \(s=2j,\ j<m\), the positive factor \(\zeta(1/j-1/m)\) provides the slack for nearby \(q>s\). At \(j=m\) one always has \(q/m<2\). This proves the required polylogarithmic bound in \(L^q\), using \(v_0\ge h^{\nu-2}\). On the exceptional event its contribution at order \(s\) vanishes. Snapping contributes \(o(1)\) in every fixed square-root moment as before. This proves the claim.
