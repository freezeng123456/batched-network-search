# Dense value audit

[Dense value](DENSE.md) survives the checks against [LIMIT §§1–4](../LIMIT.md) under the stated iid uniform model. I found no adaptive improvement. The limit optimizes a **separate list for each tolerance**. In fact a common list incurs a strict loss, proved below.

## Checks and a conditioning detail

* In the metric coordinates the location covariance has determinant \(\det(S/b^2)/\det B\). With radius \(\sqrt{2t}L^{-1/m}\), the profile budget is \((K/L)(2t)^{m/2}\sqrt{\det B/\det(S/b^2)}\). The ball volume is already in \(F\). The precision inequality applies to the entire realized design, including visits made after choosing earlier reports.
* In §3 the good event for the inverse map can be defined using only the transcript and \(R\) by bounding the \(C^1\) discrepancy of \(\Psi_R\) from its linearization and truncating the spectra. The true path verifies its probability. Conditioning the Gaussian coordinate on a true-path truncation would invalidate the argument. Extra critical points elsewhere cost at most the probability that the global maximizer lies outside the ball. TV handles the whole union once. An \(o_*(b)\) center displacement suffices even though \(be\) is smaller.
* The half-cloud size \(J\) can be below \(T\), but eventually exceeds the sublinear locator budget. Repeated stencil visits need only finitely many sites at fixed accuracy. The bound on \(\log J/J\) and the pilot net size in §3 remove dependence on any upper growth rate of \(N\). In LIMIT (6) the joint Gaussian comparison is at fixed candidate locations, and the \(O(d^m)\) probability of a small estimated gradient cancels the net count.
* If an unordered cloud is first sorted and randomly permuted, the likelihood can use all coins, but the reserve miss bound should condition only on the training tuple, its readings and independent training randomness. Revealing the permutation of sorted ranks can spoil conditional iid sampling. The randomly ordered tuple itself is iid by exchangeability. After revealing the reserve, its omission pattern is fixed and the posterior is unchanged. The loss per omitted ball is \(O(1/L)\) on spectral truncations.

## Necessary allocation

For any \(b\ll d\ll h\), every asymptotically optimal policy at fixed \(t>0\) has its counts of distinct reports and total visits within \(d\) of \(X\), divided respectively by \(L,T\), converging in probability to \((q_*,\lambda q_*)\).

Indeed count both fractions \(q,v\) around the augmented \(w\) at radius \(d/2\) or \(2d\). Dense §4 bounds success using \(q(1+\varepsilon-v)^{am}\), with \(v\ge (L/T)q\). At \(\varepsilon=0\) the unique maximizing pair is the one above. Away from it the loss is uniformly positive on compact positive truncations of \(\det A\), by continuity and strict increase of \(G_m\). This remains true for sufficiently small augmentation and tolerance slack, while their gain at the optimum vanishes by bounded convergence. Thus the probability of deviations vanishes in successive limits. Sandwich the counts at \(X\) between the two counts at \(w\) using \(w-X=O_p(b)\) at each fixed augmentation.

## Two tolerances cannot share an optimal list

Write \(P_*(t)=E G_m(x_t)\) for (1). For \(0<t_1<t_2\) set \(\gamma=(t_2/t_1)^{m/2}\) and
\[
 J_\gamma(x)=\sup_{u\ge0,\ \int u\le x}
       \int\phi_m(z)[F(u(z))+F(\gamma u(z))]\,dz .
\]
This profile is bounded, continuous and nondecreasing by the same concavity and linear bound as \(G_m\). For the same list,
\[
 \limsup_T\sup_\pi\sum_{i=1}^2\Pr(D_\pi\le t_i b^2e^2)
 \ \le\ E J_\gamma(x_{t_1})\ <\ P_*(t_1)+P_*(t_2).
\]
Use identical cubes of side \(\sqrt e\) and the same counts for both radii in §2, inflating both tolerances by a common factor tending to one. The fields after the covariance change of variables are \(u,\gamma u\). The rest of §4 is unchanged.

For strictness at each \(x>0\), take the two dual thresholds \(\tau_1=\tau(x)>\tau_2=\tau(\gamma x)\) from (3). On the positive-volume annulus \(\tau_2<k=\kappa_m\phi_m(z)<\tau_1\), the sum of the two pointwise dual deficits is at least
\[
  (\tau_1-k)u+(k-\tau_2)(2^{-m}-\gamma u)_+.
\]
The first term follows from the volume bound. The second charges the unfilled initial interval where \(F'=\kappa_m\). Their minimum over \(u\ge0\) is positive at every interior point. Integrate before taking the supremum.

Consequently \(\liminf_T\inf_\pi E[D_\pi/(b^2e^2)]>\int_0^\infty(1-P_*(t))\,dt\), assigning infinite loss to an empty list. Apply Fatou to tails along any sequence, pairing \(t\in[1,2]\) with \(t+1\) and using the single bound elsewhere. The benchmark integral is finite. Filling a ball at density \(d_c\) bounds it by a constant times \(E[(\det A)^{-1/m}]\). To see this moment is finite, in finitely many charts with compact inner boxes covering \(M\) by their interiors, integrate
\[
 \frac{\mathbf1_{\{|\partial f|\le\epsilon\}}}{\kappa_m\epsilon^m}
          |\det\partial^2 f|^{1-1/m}
\]
against coordinate volume. Their summed expectation is bounded uniformly by Gaussian gradient densities and conditional Hessian moments on compact boxes. Near \(X\) the gradient is locally invertible, so changing variables to the gradient gives a liminf at least a fixed positive multiple of \((\det A)^{-1/m}\). Apply Fatou. This proves a strict obstruction to integrating the success envelope, without an expected-gap attainment claim.

## Circle

Use [ALLOCATION §§1–2](../ALLOCATION.md) and the continuous part of [POSTERIOR §2](../POSTERIOR.md). With \(Nb/L\to\infty\), even allowing bounded \(L\), the sharp success limit at \(tb^2/L^2\) is
\[
 E\!\left[2\Phi\!\left(\sqrt{2tA/C_\nu}\,q_*(1-\lambda q_*)^a\right)-1\right],
 \qquad q_*=\min(1,1/[\lambda(1+a)]) .
\]
Use \(q_*=1\) at zero. For the known spectral prior compute the posterior \(w,\widehat A=-\bar f''(w)\) and slope standard deviation \(\sigma\) before placement. In a lift, \(K\) intervals of halfwidth \(\rho=b\sqrt{2s/\widehat A}/L\) cover at most \(2\Phi(K\rho\widehat A/\sigma)-1\) under the location Gaussian by rearrangement, attained by tiling the central interval. Wrapping costs \(o(1)\) by localization. Use \(s>t\) in the converse and \(s<t\) with reserve snapping in attainment. ALLOCATION (2) and the near-optimal stencil give the matching scale. This finite-\(K\) identity bypasses the many-ball limit, and the reserve miss bound still vanishes for fixed \(L\). The two-tolerance argument above assumes \(L\to\infty\).
