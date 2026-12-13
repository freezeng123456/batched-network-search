# The mean and root-mean-square results with unknown geometry

## Scope

Use the continuous intrinsic Matérn law of [LIMIT](../LIMIT.md) with fixed \(2<\nu<3\) on a fixed smooth closed unit-volume embedded manifold of known dimension \(m\ge2\). The learner sees the iid uniform cloud of \(N\ge T\) sites, smoothness, dimension and budgets, but has no atlas. Every observation adds an independent unit normal error. At most \(L\) distinct visited sites may be reported out of T visits. The gap D is the best continuous or cloud value less the highest **true** value of the reports. Set \(L=T\) to recover the all-visit score of [Kim, Sanz-Alonso and Yang](https://arxiv.org/pdf/2210.10962#page=4). Suppose
\[
             T^\zeta\le L\le T,\quad L/T\to\lambda,\quad
             a=(\nu-1)/(2\nu),\quad b=T^{-a},\quad Nb^m/L\to\infty,
\]
for some fixed \(\zeta>0\). Let \(r=bL^{-1/m}\), \(A\) the negative intrinsic Hessian at the true maximum in an orthonormal frame, and C the gradient constant of [GRADIENT](../GRADIENT.md).

For \(p=1,2\) separately the limiting optimal \(\|D\|_p/r^2\) is
\[
       \frac C2 Z_{m,p}\,q_*^{-2/m}(1-\lambda q_*)^{-2a}
                  \|(\det A)^{-1/m}\|_p ,
 \qquad q_*=\min\{1,1/[\lambda(1+am)]\}.                              \tag{1}
\]
Take \(q_*=1\) when \(\lambda=0\). The constants \(Z_{m,p}\) are defined in [POWERS](POWERS.md). The two-dimensional [tradeoff](FRONTIER.md) and [limiting law](LAW.md) transfer with the actual prior law of A. These claims are pointwise in the fixed embedding. In particular calibration of an unconditional constraint on the mean can require knowing that law. Each prescribed weight in the tradeoff instead admits an implementation independent of this law.

## Converse

The [dense-cloud analyst](../tolerance/DENSE.md) §§3–4 already supplies a fixed augmented transcript for each \(\epsilon>0\), adding at most \(\epsilon T\) observations and guaranteeing global posterior consistency and a nonsingular location approximation. Work on that analyst's local projected chart around the anchor. The map and its domain can be chosen from observed quantities plus the manifold, which is available to the analyst. To avoid distant sheets, retain only original reports within ambient radius \(\sqrt{bh}\) of the posterior maximizer w, with \(h=T^{-1/(2\nu)}\). The chart is uniformly bi-Lipschitz on that patch. A point outside has gap more than \(Mr^2\) with probability tending to one, uniformly over reports, by quadratic growth, uniqueness and \(w-X=O_p(b)\). The within-patch gap relative to the continuous peak is
\[
      (1+o_p(1))\,\tfrac12\|B^{1/2}(x(z)-x(X))\|^2,
\]
simultaneously for the retained reports z, by Taylor expansion at X. Here B is the negative coordinate Hessian of the posterior mean at w. Since the projection frame tends to a tangent frame and both maxima are stationary, \(\det B-\det A=o_p(1)\). If there are K retained distinct reports then at least K original observations are at distance \(o(h)\) from w. The deterministic trace precision and determinant bounds in [LIMIT (2)](../LIMIT.md) hold for this exact chart and the augmented observations by [HEAT](../HEAT.md). In the conditional Gaussian with metric coordinates from the dense analysis the determinant factor therefore obeys
\[
     (\det\Gamma)^{1/m}
     \ge C(1+\epsilon-K/T)^{-2a}(\det B)^{-1/m}-o_p(1).
\]
Equations (A)–(D) of [the lower audit](LOWER_AUDIT.md) now use only Gaussian quantization, this inequality, the corresponding trace bound and convergence of B up to a change of orthonormal frame. Use a tangent frame at X from a fixed measurable atlas, and for the pathwise matrix limit rotate the fitted coordinates by the orthogonal factor in their change of frame at X. This rotation is made **after** writing the deterministic Gaussian integrals and preserves every Euclidean distance and spectrum. The posterior comparison never conditions on X. The same rotation justifies the pathwise distribution argument in LAW. The cloud comparison is valid in each finite moment by independent sampling at X and finite chart and path bounds. For \(m=2\) the clipped weighted experiment of FRONTIER §2 also depends only on the determinant in this limit. This proves the converse and the necessity statements.

## Attainment

[The geometric pilot](GEOMETRY.md) and [feasible placement](PLACEMENT.md) prove the upper bound in (1), including treatment of the moments on mislocalization. Their fixed accuracy and fixed safety fraction can be sent to zero in succession after the horizon limit. In particular no inversion of the unobserved manifold covariance occurs in the policy. [The common schedule](ATLAS_AUDIT.md) and [its additional check](SCHEDULE_AUDIT.md) give a single policy per design order for all fixed embeddings under these assumptions. There is no uniform onset of the asymptotic behavior over embeddings. In dimension at least three the proposed mean-optimal policy also keeps normalized root-mean-square loss bounded.

For the weighted planar loss use the determinant-sensitive insurance and safety lists of PLACEMENT §5. This gives bounded normalized moments at some order above two because \(p'\zeta>(\nu-2)(p'-2)/(2\nu)\) for \(p'>2\) close enough to two. In the fitted Gaussian coordinates the physical scale is \(b_n=n^{-a}\), where n is the number of stencil observations, and the fitted covariance is \(C\widehat B^{-1}\). Thus in (3) of FRONTIER use list budget \(k=K-\lfloor\delta K\rfloor\) and replace the multiplier \(L/2\) by \(L(b_n/b)^2/2\). Optimize the weighted cost for the given \(\theta\) to vanishing additive error and supplement with the safety centers. The limiting first argument of F is then \(V/(1-\delta)\). Truncate the cost before the Gaussian comparison in PLACEMENT §3 and use the strict extra moment to remove truncation. The projected ideal witness is within the chart and the nearest reserve site has the required snapping moments by PLACEMENT §4. The known-torus proof of FRONTIER §§2–4 applies from here. It defines the optimal weighted values and their derivatives as successive limits. No deterministic finite-horizon performance bound follows.
