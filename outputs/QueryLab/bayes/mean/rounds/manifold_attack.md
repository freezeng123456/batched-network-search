# Independent audit and a sharp one-batch near-exhaustion law

I checked [manifold_rounds.md](manifold_rounds.md), including its linked heat estimates and catalog change of measure. I find no rate-changing gap in (1), (7) or (8). Below I give the checks, then a proposed completion of the one-batch catalog regime as \(N/T\downarrow1\).

## Checks on the existing proof

* **Unknown geometry.** The fitting scale satisfies \(s\ge m^{-\beta_{r-1}}\), so the stated cover gives \(e/s\to0\) and \(N e^d\ge m^{1/2+d(\nu-2)\beta_{r-1}}\). On the good cloud the winning displacement matrix has operator norm \(O_d(s)\) and volume at least \(c_ds^d\). Its least singular value is \(\gtrsim_d s\), making its span \(O_M(s)\) from the tangent plane. A true inverse chart is needed only in the proof. An \(O_M(s)\) frame error by itself would be too large for a gradient residual of order \(s^{\nu-1}\). Differentiating the actual interpolant and the target in the *same* projected coordinates avoids this error. Every deterministic fill or packing constant may depend on the fixed embedding. The unknown initial packing cost is handled by a deterministic cap whose failure can only occur at bounded \(W\).
* **Counts and dependence.** After fixing the cloud, all potential stencils are deterministic. The conditional regression and true-count bounds can thus be applied before any acceptance decisions. A random chain selected by \(f\) cannot be handled by conditioning on that chain. The union bound over potential children with small true gradients works because their number times \(s_j^d\) is bounded. In the all-site level of copy zero the same product is \(N s_r^d=(m/n_0)^{1+da}=O_{d,\nu}(1)\). Only the count for intrinsic gradients at iid sites is binomial given the field. For predicted acceptances the good-cloud indicator can be dropped in the higher moment of the dominating intrinsic count, while the first moment uses the Gaussian estimate conditional on the cloud. Interpolation between these two unconditional estimates is legitimate. No conditional binomial assertion about retained sites is needed.
* **Visiting the winner.** A global Lipschitz bound on the norm of the gradient on a fixed embedding follows locally by transport and away from the diagonal by boundedness. The geodesic ascent step gives \(|\nabla f(Y_*)|^2\le 2H(f(X)-f(Y_*))\), even when the maximizing site is far from the continuous maximum. This supplies the required small intrinsic gradient along its predetermined ancestors. The event \(D_{\rm cat}=0\) means a winner was **visited**. Neither its identification from noisy readings nor a zero expected gap at finite \(T<N\) follows. In fact at any fixed \(T<N\), even a fully adaptive policy misses the winner with positive probability. Conditional on a generic finite cloud the prior value vector has full support by smooth interpolation, and every finite noisy transcript has strictly positive likelihood at every such vector. The posterior therefore gives positive probability to each omitted site being the unique winner.
* **Caps and moments.** With \(b_0=1+\log_2 B_0\), \(k_i\le b_0(1+i)\), so \(W_i k_i^{2d}\le C'_d B_0 2^i(1+i)^{2d}\). The floor in \(n_i\) costs at most a factor two for retained copies. Failure at index \(i-1\) alone bounds the mass charged to first success \(i\), with a sentinel for total failure. For any \(q<2\) and any \(p\ge1\) with \(p\gamma<2\), choose \(\max(q,p\gamma,1)<u<v<w<2\). The good-fill failure estimate at \(i-1\) with exponent \(v\) follows from the cap moment \(w\), absorbing the logarithm of \(B_0\). Hölder with the finite moments of \(H(1+U)^2\) gives the stronger simultaneous consequence
  \[
   \mathbb E D_{\rm cat}^p
   \le C N^{-2p/d} B_0^{-u}
      \sum_{i\ge1}2^{(p\gamma-u)i}(1+i)^{(2d+2)p\gamma}
      +O_A(T^{-A})
   \le C_{M,d,\nu,p,q}N^{-2p/d} B_0^{-q}.
  \]
  Here \(T<N\le T^{1+da}\), \(R\ge2\). The fill failure is negligible since \(N\) and \(B_0\) grow at most polynomially in \(T\). No endpoint \(p\gamma=2\) follows. In general the second moment of the normalized exact small-gradient count diverges logarithmically on dense regular nets.
* **Crossover converse.** \(G_j\) uses cumulative visits and is known before reading batch \(j\). The count exit argument therefore uses the preceding posterior. In the tilted proof the event that the shifted peak has no nearby catalog site must be bounded *before* intersection with the count event. The shift selection uses only the original field and the external tilt. The prior density ratio for mapping \(f\) to \(f+v\) has exponent \(-Z_v-\|v\|^2/2\), and the likelihood ratio at the unchanged readings has exponent \(S-V/2\). The sign of the martingale used to bound negative \(S\) is correct. Shifted peak density controls the selected prior score without paying the number of cubes, while overlap is bounded since \(\Lambda t/h\) is small. The decrease of \(\Lambda\)'s admissible range below \(N\asymp T^{1+d\beta_j}\) is real. Neither exponential sharpness below crossover nor a matching order there is shown by (7)–(8). For exact visitation the converse in fact gives \(\Pr(D_{\rm cat}>0)\ge c_\lambda\) whenever \(N\ge\lambda T^{1+da}\), so the test for vanishing failure probability and for \(o(T^{-\gamma})\) mean is the same.

## A new proposed law when there is only one batch

Write \(m=N-T>0\), \(K=d(d+1)\), \(\theta=1+(d+2)/K\). Under the same assumptions as the audited statement, I obtain
\[
  \boxed{\displaystyle
  \inf_\pi \mathbb E D_{\rm cat}
      \asymp_{M,d,\nu} T^{-2/d}(m/N)^\theta,\qquad 1\le T<N,\quad R=1 .}
  \tag{A}
\]
As previously \(T\ge N\) gives zero. It suffices to prove (A) for \(1\le m\le N/2\), where \(N\asymp T\). For \(T<N/2\) use (7) for one batch with fixed \(\delta=1\) and the random-subset upper bound. Constants are pointwise in the embedding. The construction needs only ambient distances, \(N,T,d\). It also preserves the one-batch continuous-loss moment bounds. In dimension two the additional factor is \((m/N)^{5/3}\). Omitting one of \(N\) sites thus costs order \(N^{-8/3}\) in expected catalog gap in that dimension.

### Upper bound by surrounding simplexes

Set \(R_0=N^{-1/d}\). A star is a center site \(z\) and \(d+1\) other sites with displacements \(v_i\). Let \(\rho=\max_i|v_i|\le R_0\). Require all entries of their Gram matrix after division of the displacements by \(\rho\) to be within fixed \(\epsilon_d>0\) of those of a unit regular simplex centered at zero (diagonal 1 and off-diagonal \(-1/d\)). The tolerance is chosen small as a function only of \(d\). Sort all stars by increasing \(\rho\) and greedily accept disjoint ones. When \(m\) have been accepted omit their centers and visit every other site. If insufficient, use a fresh uniform random \(T\)-subset. The entire procedure is fixed without readings.

For large \(N\), the projections of these normalized vectors to the tangent plane at \(z\) have a convex hull containing a ball of radius \(c_d>0\) around the origin. Indeed the normal components are \(O_M(\rho)\), and in dimension \(d\) this property persists near the regular simplex Gram matrix by compactness. For any field, put \(H=C_M(1+\|f\|_{C^2})\). If this center beats all its star neighbors then Taylor expansion in a tangent projection chart gives
\[
  |g(z)|\le C H\rho,\qquad
  f(z)-\max_i f(z+v_i)\le C H\rho^2,\qquad g=\nabla_M f .
\]
For a fixed cloud the expected positive part of this gap is at most \(C\rho^{d+2}\). To see this, regress the field on \(g(z)\). There is a random \(H_0\) independent of \(g(z)\) with uniformly bounded moments and \(H\le H_0+C|g(z)|\). The regression functions have uniformly bounded \(C^2\) norms by the jet covariance estimates and uniform nonsingularity. For sufficiently small \(\rho\), the event displayed above implies \(|g(z)|\le C'H_0\rho\) and \(H\le C'H_0\). Integrating the bounded gradient density costs at most \(C\rho^d \mathbb E H_0^{d+1}\). Sum over omitted centers, whose neighbors are all visited. Deterministically the catalog gap on this branch is at most \(CH R_0^2\), which also suffices for all finite continuous-loss moments after adding the nearest-site loss.

For \(0<u\le1\) put \(r=R_0u\). A deterministic packing in a fixed smooth coordinate patch gives \(\gtrsim_M r^{-d}\) disjoint regions, each containing \(d+2\) disjoint balls of radius \(c_d r\) in tangent projection coordinates arranged about the center and vertices of a regular simplex of radius \(r/2\). Shrink the fixed ball fraction so that any choice of one site per ball gives an admissible star of radius at most \(r\), for large \(N\). Each ball has uniform probability mass \(\gtrsim_M r^d\). With a Poisson number of sites of mean \(N/2\) these occupancy events are independent across regions and have probability at least \(c_M(Nr^d)^{d+2}\) since \(Nr^d\le1\). Consequently the expected number of disjoint witnesses is at least \(c_M N u^K\). A lower Chernoff bound and coupling to the first \(N\) iid sites give, whenever \(m\le c'_M N u^K\),
\[
   \Pr(\text{fewer than }m\text{ greedy stars by radius }r)
    \le C\exp(-c_M N u^K).
  \tag{B}
\]
Indeed each accepted star intersects at most \(d+2\) disjoint witnesses, and the ordering makes the greedy family maximal among stars of radius at most \(r\) unless already stopped. The monotone occupancy event is used for the Poisson coupling, so no monotonicity of the greedy count under adding sites is required.

Use (B) first for \(m\le c'_M N\). Let \(U\) be the largest selected radius divided by \(R_0\), set to 1 on fallback. Integrating (B) above \(u=(m/(c'_M N))^{1/K}\), and using \(m\ge1\), gives \(\mathbb E U^{d+2}\le C_M (m/N)^{(d+2)/K}\). The fallback has probability \(O(e^{-c_M N})\), and its contribution is at most this times \(2\mathbb E\|f\|_\infty\) by cloud independence. The star bound now gives \(C mR_0^{d+2}(m/N)^{(d+2)/K}\), as claimed. For \(c'_M N<m\le N/2\), the deterministic star bound and the unconditional random-subset loss on the fallback branch suffice. One can draw the random subset independently in advance and upper bound its loss times the fallback indicator by its full nonnegative loss. The same reasoning covers all finite continuous-loss moments. No policy parameter uses \(c'_M\).

### Lower bound from the volume of admissible linear tilts

Fix an arbitrary potential omitted site \(z\) and work conditionally on the whole cloud. Use one of a finite set of fixed charts covering the possible centers by small inner patches. For this chart the linear-tilt construction in the one-batch proof of (7) gives a uniform lower density \(c>0\) in the slope variable \(p=\partial_y f(z)\) on a fixed ball about zero, restricted to fields satisfying
\[
  f(z)-f(x)\ \ge\ \kappa |v|^2-p\cdot v,\qquad v=y(x)-y(z),
  \tag{C}
\]
on a larger convex coordinate ball, with \(f(z)-f(x)\ge c>0\) off that ball. To justify uniformity, choose a strictly quadratic peak template, let the \(d\) smooth tilt directions equal the coordinate functions on the larger ball and decompose by Cameron–Martin projection. Restrict the independent remainder to a small \(C^2\) ball about the projected remainder of the template. This has positive probability. For each such remainder and every \(z\) in the small inner patch, the Gaussian coefficients realizing all sufficiently small \(p\) stay in a fixed small ball about the template coefficients. The coefficient-to-slope map is translation and the density there is bounded below. Strict concavity and the exterior gap are stable by shrinking all three neighborhoods. The finite cover supplies common constants. This argument provides a subprobability measure on slopes, with no independence assumed between the events for different \(z\).

In this chart form the list of the \(d+1\) nearest other sites within coordinate distance \(R_0\) of \(z\). Write their sorted displacements as \(R_0 r_i u_i\), with \(0<r_1\le\cdots\le r_{d+1}\le1\), \(|u_i|=1\). Pad missing entries by \(r_i=1\) and unit directions chosen orthogonal to preceding ones for \(i\le d\). The last direction of the list will not be used. For \(\ell=1,\dots,d\) let \(\sigma_\ell\) be the smallest of the \(\ell\) singular values of the matrix with rows \(u_1,\dots,u_\ell\), and define
\[
    L=\max_{1\le\ell\le d} r_{\ell+1}\sigma_\ell,\qquad
    Q_z=L\prod_{i=1}^{d+1}r_i .
\]
Almost surely the first \(d\) directions are independent. I claim
\[
 \mathbb E_f\!\left[\left(f(z)-\max_{x\ne z\,\text{in cloud}}f(x)\right)_+
                       \,\middle|\,\text{cloud}\right]\ge c R_0^{d+2}Q_z .
 \tag{D}
\]

Write \(p=\kappa R_0 w\), \(|w|\le1/4\). For a site with normalized displacement \(r u\) in the chart, (C) gives a gap at least \(\kappa R_0^2 r(r-w\cdot u)\). Consider the oriented Gram–Schmidt orthonormal basis \(e_1,\ldots,e_d\) from the first \(d\) directions with \(e_i\cdot u_i\le0\). In the box
\[
     w=\frac{1}{4d}\sum_{i=1}^d t_i r_{i+1}e_i,\qquad 0\le t_i\le1 ,
\]
we have \(w\cdot u_i\le r_i/4\) for \(i\le d\), since later terms vanish and earlier ones involve radii at most \(r_i\). Also \(|w|\le r_{d+1}/4\) handles the remaining sites. Its volume is \(c_d\prod_{i=2}^{d+1}r_i\).

Choose \(\ell\) attaining \(L\). There is \(w_0\) with \(|w_0|\le r_{\ell+1}/4\) satisfying \(w_0\cdot u_i=-L/(4\sqrt d)\) for \(i\le\ell\), by the minimum-norm solution and the singular value bound. For later sites \(r\ge r_{\ell+1}\) and \(r-w_0\cdot u\ge3r_{\ell+1}/4\). Since \(\sigma_\ell\le1\), every site has margin \(r-w_0\cdot u\ge c_d L\). Take the midpoint of \(w_0\) with each point of the box. The resulting set still has at least a fixed fraction of the box volume and every site has margin at least \(c_d L/2\). The uniform exterior gap handles sites outside the chart. Integrating (C) over the corresponding slopes costs \(R_0^d\) in volume and yields gap at least \(cR_0^2 r_1 L\). This proves (D).

### The lower tail and nearly dependent directions

Uniformly conditional on \(z\),
\[
  \Pr(Q_z\le y\mid z)\le C_M y^{\,p_*},\qquad
  0<y\le1,\qquad p_*=\frac{d(d+1)}{d+2}.
  \tag{E}
\]
This is the step needed to exclude nearly collinear or otherwise flattened clusters as a cheaper omission strategy.

For \(2\le i\le d\) set \(\omega_i=\operatorname{dist}(u_i,\operatorname{span}(u_1,\ldots,u_{i-1}))\). The product of singular values of the first \(\ell\) rows is \(\prod_{i=2}^{\ell}\omega_i\) by Gram–Schmidt, while each singular value is at most \(\sqrt d\). Thus \(\sigma_\ell\ge c_d\prod_{i=2}^\ell\omega_i\). Put \(r_i\) in dyadic bins \((2^{-x_i-1},2^{-x_i}]\) and \(\omega_i\) in \((2^{-z_i-1},2^{-z_i}]\), for nonnegative integer indices. Write
\[
   A=\sum_{i=1}^{d+1} x_i,\quad
   Z_\ell=\sum_{i=2}^{\ell} z_i,\quad Z_1=0,\qquad
   U=\sum_{\ell=2}^d Z_\ell=\sum_{i=2}^d(d-i+1)z_i .
\]
Each such full array of bins has conditional probability at most \(C_M2^{-dA-U}\). Indeed for any given number of actual neighbors, upper bound by the union over ordered choices of these sites, dropping the nearest-neighbor exclusions. The factors \(N\) per site cancel \(R_0^d\) from coordinate volumes. The angular fraction within distance \(\eta\) of an \((i-1)\)-plane is at most \(C_d\eta^{d-i+1}\) by spherical coordinates. Uniform upper bounds on the chart density suffice. Missing neighbors contribute indices zero, and there are only \(d+2\) choices for their number.

If \(Q_z\le y\), take \(n=\lfloor\log_2(1/y)\rfloor-C_d\) for a sufficiently large integer \(C_d\). The lower estimates on \(r_i,\sigma_\ell\) imply
\[
       x_{\ell+1}+Z_\ell\ge b:=n-A
       \quad(1\le\ell\le d).
\]
In particular \(x_1\ge x_2\ge b\). Define \(B=\sum_i(b-x_i)_+\) and \(C=\sum_i(x_i-b)_+\). Then \(U\ge B\) and \(A=(d+1)b+C-B\). The exact identity
\[
    dA+U-p_* n
      =\frac{d}{d+2}C+\frac{2}{d+2}B+(U-B)
\]
leaves strict geometric summability in every imbalance. For fixed \(x_i\) the number of angular bins with \(U=B+j\) is bounded by \((1+B+j)^d\), absorbed on summing \(2^{-j}\) and the exponential in \(B\). For fixed \(n\) the vector of integers \((x_i-b)_i\) determines \(b\) and all \(x_i\) since \(n=(d+2)b+\sum_i(x_i-b)\). Summing the remaining exponential in the absolute values of this vector is finite uniformly in \(n\). This gives (E), with no logarithmic loss.

Finally choose \(y=c(m/N)^{1/p_*}\) so small that the expected number of sites with \(Q_z\le y\) is at most \(m/2\). Every one-batch policy omits at least \(m\) sites, even with repeats and randomization. Conditional on its decisions and the cloud the field has unchanged prior. The positive losses in (D) for distinct omitted sites have disjoint supports because each requires a unique catalog winner. Their sum is bounded by the realized gap. Summing (D) and taking expectations therefore gives at least \(cR_0^{d+2}m y\), exactly the lower order in (A).

This proposed extension only concerns one predetermined batch. In later batches the conditional prior changes, so (D) cannot be used unchanged to infer a multibatch sparse-catalog rate.
