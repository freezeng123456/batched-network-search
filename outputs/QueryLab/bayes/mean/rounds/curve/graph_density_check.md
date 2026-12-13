# Independent check of the two-batch graph coefficient

## Working brief

Does [DESIGN](DESIGN.md) hold for arbitrary first lists, including clustered or repeated sites? I accept (1)–(3) under the continuous full Kirchhoff prior of [GRAPH](GRAPH.md), for a fixed finite graph, \(2<\nu<3\), unit independent Gaussian errors and the best true visit. My checks below give two stronger conclusions. All incident ends have the same leading junction coefficient. Every sharp first list has a prescribed density even at bandwidth \(h\) in an averaged sense. A coarse repeated grid obeys the prescribed weak limit and still fails this test.

The fragile step in the upper bound is removing clipping. It needs a separate moment bound, available from the shared grid construction. A simpler alternative for just the optimal value reserves a small fixed fraction of both batches for an independent copy of the graph rate rule on the same path. Unmodified lists can have rare holes, even if they pass the bandwidth test. No assertion about optimality at a fixed number of sites follows.

## 1. Local precision and the graph spectrum

Use the notation of DESIGN. Set \(\ell=|\Gamma|\), \(s=\nu+1/2\), \(h=T^{-1/(2s)}\), \(b=h^{\nu-1}\), and \(S_T(x)=\operatorname{Var}(f'(x)\mid\text{first data})\). The deterministic design gives \(P_T=b^2/S_T\) and \(U_T=1/P_T\) on the open edges. Let
\[
 M_{T,x}=(Th)^{-1}\sum_{x_i\text{ in the same open edge}}\delta_{(x_i-x)/h}.
\]
For any real smooth compact test g with \(g'(0)=1\), the derivative of \(g_{x,h}(z)=g((z-x)/h)\) at x is \(1/h\). Pair the error of any linear predictor with coefficients c against the Cameron–Martin direction \(g_{x,h}\) and noise direction \((-g_{x,h}(x_i))_i\). Their inner product is \(1/h\), since the predicted observations vanish on this joint direction. Cauchy–Schwarz and minimizing the variance over c give
\[
 P_T(x)\le h^{2\nu}\|g_{x,h}\|_{\mathcal H}^2+\int g^2\,dM_{T,x}.
 \tag{A}
\]
Here \(h^2b^2=h^{2\nu}=1/(Th)\). Repetitions contribute separately. No pointwise replacement of the observation term by the weak limiting design density is valid.

The following version also permits **non-odd tests**, useful below. For x on a compact trim, put
\[
 \sigma_{h,x}= h^{-1}\sum_j|\langle\phi_j,g_{x,h}\rangle|^2\delta_{hk_j}.
\]
For even Schwartz q with compact Fourier support, its integral against this measure equals \(\int_\mathbb R q(t)|\widehat g(t)|^2\,dt/(2\pi)\) for all small h. Indeed the wave propagator on the support of the rescaled test agrees with the line solution for times up to h times the fixed Fourier support radius. The characteristic cones avoid the endpoints. Parseval gives mass \(\|g\|_2^2\) and eighth moment \(\|g^{(4)}\|_2^2\) exactly, the latter by applying \((h^2\Delta_\Gamma)^2\). Smooth Fourier cutoff and this tail control therefore give, uniformly on the trim,
\[
 h^{2\nu}\|g_{x,h}\|_{\mathcal H}^2
 =\int (h^2+t^2)^s\,d\sigma_{h,x}
 \ \longrightarrow\ E(g)=\int_\mathbb R |t|^{2s}|\widehat g(t)|^2\,dt/(2\pi).
\]
The derivative spectral measure in DESIGN gives the same limit for odd g. In its wave identity the derivatives on the diagonal supply \(k_j^2\), so multiplying by \(h^3\) leaves \(dt/\pi\) on positive frequencies after dividing by \(t^2\). Near zero its cumulative bound \(Ct\) suffices because \(6-2s>-1\). At infinity \(2-2s<-1\) suffices. These checks use interior trims only.

For intensity \(l>0\), define \(C(l)=\int t^2/(l+|t|^{2s})\,dt/(2\pi)=C_\nu l^{-2a}\). Fourier Cauchy–Schwarz gives \(\inf_{g'(0)=1} (E(g)+l\|g\|_2^2)=1/C(l)\), with optimizer \(\widehat g_l(t)=-it/[C(l)(l+|t|^{2s})]\). It belongs to \(H^s\) and smooth compact approximants can have derivative corrected to one. The infimum at \(l=0\) is zero by dilation. The use of absolutely continuous parts in DESIGN is valid. After adding a fixed analyst grid, bounded \(U_T\) has a weak-star limit U along subsequences and locally bounded \(P_T\,dx\) has vague limits P. Testing \(U_T\ge 2t-t^2P_T\) for countably many rational t first and then taking absolutely continuous parts gives \(U\ge1/(dP_{\rm ac}/dx)\) almost everywhere. A singular part cannot improve that bound.

## 2. Prior, clipping and attainment

The identity for w uses the **inverse** curvature. On a compact trim split off an independent scalar Gaussian coefficient of a smooth direction with unit slope there. The scalar change of variables has derivative \(-f''(x)\) at every strictly concave critical point on the trim. This cancels \(A^{-1}\). Keeping the global winner gives exactly \(w(x)\,dx\), excluding leaf atoms. The analogous formula without the inverse factor gives a locally bounded density for X by the conditional Gaussian first absolute moment. Joint measurability and ties cause no extra factor. At fixed x under \(f'(x)=0\), the curvature is nondegenerate. An equal remote maximum has probability zero, by testing the remote height difference and remote slope on a mesh of step d away from x and all vertices. Two bounded-density tests cost \(O(d^2)\) per mesh point on bounded norm events. A remote vertex only requires a height test. Disjoint smooth directions verify the required ranks. Exhaust the separated compact sets. Coupling the conditional paths by subtracting Gaussian regressions as x varies now proves w is continuous on open edges. Strict local concavity and the exterior gap preserve a unique constrained winner, and a strict competitor also persists. Interior peak directions give \(w>0\). The inverse curvature integrability from [graph_jets](graph_jets.md) suffices. For just \(\int w\), its leaf comparison bound directly gives \(w(x)=O(x^{-1+\beta})\) at leaf distance x.

With a fixed positive analyst grid, the conditional residual has pointwise derivative standard deviations \(O(h^{\nu-j})\) for orders \(0\le j\le 2\), by local quadratic fits. Its increments have variances at most those of the prior. This gives edgewise \(C^2\) consistency by nets and Gaussian continuity bounds. At a leaf both mean and sample have zero derivative, and strict concavity and separation force the same leaf winner with probability tending to one on that event. On trimmed interiors \(u-X=O_P(b)\) by integrating curvature and using the conditional derivative at u. Thus \(U_T(u)-U_T(X)=o_P(1)\), using the residual Hessian bound. The compact precision mass bound and the locally bounded X density allow restriction to bounded positive ranges of \(B,U_T(u)\).

On these transcript restrictions write \(f=\bar f+R+kZ_0\) with independent conditional residual R and standard normal \(Z_0\), \(R'(u)=0\), \(k'(u)=b\sqrt{U_T(u)}\). The bound \(\|k''\|_\infty=O(h^{\nu-2})\) makes \(k'(u+bt)/b\) close in \(C^1\) to \(\sqrt{U_T(u)}\) on fixed bounded t ranges. Solving the critical equation for \(Z_0\) gives \(Bt/\sqrt{U_T(u)}+o_P(1)\) in \(C^1\) there. Change of variables and exhaustion of the tight ranges give total variation for the conditional law of \(Y=\sqrt B(X-u)/b\) against \(N(0,U_T(u)/B)\). If the critical point in range loses to a remote winner, the discrepancy is bounded by the posterior probability of a winner outside the range. This goes to zero in averaged probability in the successive limits. No conditioning on the unobserved winning location is used.

A fraction \(o_P(1)\) of first visits can fall within \(\sqrt b\) of u on these trims by independence of X and the original first list. All farther visits lose after fixed clipping with probability tending to one, by the uniqueness gap and local curvature. In Y coordinates the loss factor is \(1/2\), and scalar normal quantization gives \(Z=(\int\phi^{1/3})^3/12=\pi\sqrt3/2\). The clipped lower comparison is sound. Append \(\lceil\eta T\rceil\) safety centers, covering standardized z to distance \(O((\eta T)^{-1}(1+|z|)^2)\) by geometrically decreasing counts on dyadic intervals. For bounded positive variance ranges the additional cost over the clipped old error is bounded by the upper tail above the clipping level of \(C_\eta(1+|z|)^4\). Take T large with fixed clipping, remove clipping and exhaust the restrictions, then send \(\eta\) and the analyst grid fraction to zero. In particular each fixed grid fraction \(\epsilon\) gives the lower comparison
\[
 \liminf T^{2+2a}ED\ \ge\
 \frac{Z}{2(1-p+\eta)^2}\liminf\int w U_T^\epsilon\,dx.
 \tag{B}
\]
The design grid in (B) is unscored and supplies no feedback to the policy.

For regular piecewise positive intensities, the matching upper bound on \(U_T\) uses the sine multiplier \(Q(t)=l t/(l+|t|^{2s})\) on each interior piece. The signal snapping error is \(O((Th)^{-1})=o(b)\), and the noise costs \(\|q\|_2^2/l\) at variance scale \(b^2\). Truncation with corrected first moment preserves the integrability at zero checked above. The posterior normal quantizer and Taylor give the matching clipped upper comparison. To remove clipping for a fixed regular design, [circle_attack](circle_attack.md) supplies the shared first grid backup. Its shell exponent is \(\eta'(1-z/p')-(\nu-2)(z-1)>0\) for \(1<z<p'<2\) close enough to one and some fixed \(\eta'>0\). Its moment is needed only for fixed backup fractions. Alternatively reserve \(\delta T\) slots **in each batch**, run the GRAPH two-batch rate policy with budget \(\lfloor\delta T\rfloor\) using those slots, and pad unused slots. It gives a uniform moment above one at fixed \(\delta\). The main design fractions \(p-\delta,1-p-\delta\) recover the claimed limit as \(\delta\downarrow0\). This also proves the infimum without needing the shared-grid transfer.

Consequently the sharp limit is \((Z C_\nu/2)p^{-2a}(1-p)^{-2}L^{1+2a}\), minimized at \(p=a/(1+a)\). Strict convexity of the inverse-power integrand and positivity of w force the first intensity \(\lambda=p\rho_*\), with no singular mass. Zero first or second limiting fraction gives divergence in (B) by sending the grid or safety fraction to zero. A diagonal of fixed positive mixed designs suffices for attainment. None of this gives uniform finite-T error estimates as the positive lower intensity vanishes.

## 3. Exact leading coefficient at a junction

Let v have degree \(D\ge3\) and write \(m=D-2\). Use outgoing slopes \(d_i\) and label the target end 1. Put \(H_v=f''(v)\), the common curvature. Then
\[
 \boxed{\displaystyle
 \lim_{x\downarrow0}\frac{w(x)}{x^m}
  = p_{d_1,\ldots,d_{D-1}}(0)\frac{D^m}{m!}\,
    E\!\left[(-H_v)_+^m\,{\bf1}_{\{v\text{ globally maximizes }f\}}
                     \mid d_1=\cdots=d_{D-1}=0\right].}
 \tag{C}
\]
The coefficient is finite, positive and **the same on every incident end**, since replacing the omitted slope by any other is a coordinate change of absolute determinant one by Kirchhoff. Thus the optimal density also has an asymptotic equivalent, obtained by raising (C) to \(1/(1+2a)\) and dividing by L. This is a limit of the spatial design law, with no assertion of joint convergence at shrinking distances and growing T.

For a proof put \(V_x=(f'_1(x),d_2,\dots,d_{D-1})\). Its limiting covariance is nonsingular by the linear end tests, so the joint densities near \(x=0\) are uniformly bounded. Disintegrating the definition of w gives
\[
 x^{-m} w(x)=\int_{\mathbb R^m} p_{V_x}(0,xu)\,
    \Pr\{x\text{ wins}\mid V_x=(0,xu)\}\,du .
\]
Couple the conditional samples by subtracting the finite Gaussian regression from one common draw and adding the conditional mean. They converge for each u almost surely in edgewise \(C^2\) to the field pinned at all slopes zero at v. The regression matrices converge and the covariance representers converge through two derivatives by the mean-square jet estimates. The norm of the conditional mean is at most \(C x|u|\). If x wins, comparison at distance x on all other ends and the zero sum give \(|u|\le C\|f''\|_\infty\). Absorb the conditional mean term for small x. The centered residual has a uniformly bounded supremum moment of every fixed order by the common regression representation, so \(C_N(1+|u|)^{-N}\), \(N>m\), dominates the integrand.

Under the limiting pinned law the common curvature is nondegenerate by a common quadratic test. There are almost surely no ties of v with any remote maximizing point. Use the same separated mesh proof as in §2 with the remote jet tests supported away from v. The event that v is a unique strict global maximum with \(A_v=-H_v>0\) has positive conditional probability by a smooth common quadratic peak and plateau in the constrained Cameron–Martin space. If v loses strictly, x eventually loses. On the event of a strict global maximum all ends are strictly concave near v and the exterior has a positive gap. The derivative constraint and the zero sum imply
\[
 d_1/x\to A_v,\qquad d_i/x=u_i\ (2\le i<D),\qquad
 d_D/x\to -A_v-\sum_{i=2}^{D-1}u_i .
\]
For an end of limiting scaled slope r the maximum height above v on its fixed small collar, divided by \(x^2\), tends to \((r_+)^2/(2A_v)\). Indeed strict concavity bounds the optimizing distance by \(O(x)\) for fixed u, and Taylor at distance \(xt\) gives \(rt-A_vt^2/2\) uniformly for bounded t. The target end attains height \(A_v/2\) in these units at x. Except on bounding hyperplanes, it wins exactly in the limit region
\[
 u_i<A_v\ \ (2\le i<D),\qquad -A_v-\sum_i u_i<A_v.
\]
Writing \(z_i=A_v-u_i\) gives \(z_i>0,\ \sum z_i<D A_v\), of volume \((DA_v)^m/m!\). Dominated convergence and Fubini prove (C). This permits competing slopes of either sign. Requiring every other slope to be negative proves only a lower bound on the coefficient.

## 4. Necessity at bandwidth h

For every sharp deterministic first design, at the fixed split or the optimal split, and every continuous compactly supported real test \(\varphi\),
\[
 \boxed{\displaystyle\int_{\Gamma^\circ}
 \left|\int\varphi\,dM_{T,x}-\lambda(x)\int_\mathbb R\varphi(t)\,dt\right|dx
 \longrightarrow 0,\qquad \lambda=p\rho_* .}
 \tag{D}
\]
Here \(\Gamma^\circ\) is the union of the open edges. For sharp randomized designs the same holds in expectation over the seed by the deterministic subsequence gap argument and the deterministic bound \(2\|\varphi\|_1\) for the discrepancy.

Choose an independent length-uniform location J. Along any subsequence extract a joint weak limit \((J,M)\) of \((J,M_{T,J})\) with local vague topology on positive Radon measures. Tightness follows from bounded first moments on every compact by integrating in J. For \(\mu_T=T^{-1}\sum_i\delta_{x_i}\) with weak limit \(\mu\), set \(l=d\mu_{\rm ac}/dx\). Two properties hold at almost every x.

* \(E[M\mid J=x]\le l(x)\,dt\). Test with nonnegative continuous compactly supported \(\varphi\) and a nonnegative spatial weight compactly supported on the open edges. The finite-T integrated expectation tends to the integral of the weight against \(\mu/\ell\) times \(\int\varphi\). Fatou followed by taking the absolutely continuous part yields the assertion, using countably many tests.
* The conditional law of M is invariant under translations. Translating the observation coordinates by c corresponds to moving the target by \(-hc\) on its edge. For bounded continuous functions of M and continuous spatial weights this changes joint integrals by \(o(1)\), including the boundary intervals of length \(O(h|c|)\). Rational c suffice by countability.

Define
\[
 F(N)=\inf_{g\in C_c^\infty(\mathbb R),\,g'(0)=1}
       \left(E(g)+\int g^2\,dN\right).
\]
A countable dense family with supports in bounded intervals suffices, so F is measurable. In the joint limit above, (A) and (B) yield
\[
 \liminf T^{2+2a} ED\ \ge\ \frac{Z}{2(1-p)^2}
           \ell\, E\!\left[\frac{w(J)}{F(M)}\right].
 \tag{E}
\]
More precisely take the lower limit on the subsequence realizing the joint limit. At fixed \(\epsilon>0\) one can couple the pairs to converge almost surely since the vague space is Polish. The limit location is interior almost surely, where the analyst grid adds \((\epsilon/\ell)\,dt\) vaguely and w is continuous. For each test (A) bounds the upper limit of precision by its limiting energy. Equivalently use directly the supremum of the reciprocal right sides of (A) over the countable tests supported within the rescaled edge, a lower bound on \(U_T^\epsilon\) determined by the pair and the grid. Fatou thus gives (E) first with \(F(M+(\epsilon/\ell)\,dt)\) and \(1-p+\eta\). The infima decrease to \(F(M)\) by testing each fixed g, giving (E) by monotone convergence.

Conditional Jensen and the intensity bound imply
\[
 E[1/F(M)\mid J=x]\ge \frac{1}{E[F(M)\mid J=x]}
                       \ge C(l(x)).
\]
This recovers the original sharp lower bound even without passing through a weak-star limit. At equality \(l=\lambda\) with no singular mass, and \(F(M)=1/C(l(x))\) almost surely conditionally at almost every x by strict Jensen. Fix such x with \(0<l=l(x)<\infty\). The continuum optimizer \(g_l\) can be used under the conditional law. Compact derivative-corrected approximants converge in \(H^s\) and in mean squared \(L^2(M)\) by the intensity domination. A subsequence therefore gives
\[
 E(g_l)+\int g_l^2\,dM\ge F(M) \quad\text{almost surely}.
\]
The expectation of the left side is at most \(1/C(l)\), forcing equality. Repeating the approximation for \(g_l+t v\), \(v\in C_c^\infty\) supported off zero and t rational, and subtracting the continuum first variation gives
\[
 \int g_l v\,(dM-l\,dt)=0 .
\]
Countably many v and continuity suffice. Since \(g_l'(0)=1\), \(g_l\) is nonzero on some open interval away from zero. Hence \(M=l\,dt\) there almost surely. Translation invariance of the conditional law now extends this identity over all rational translates, covering the real line. This last step excludes an undetected atom at the origin.

Every joint limit is therefore \(M=\lambda(J)\,dt\) almost surely. By continuity of \(\lambda\) on the open edges, the discrepancy in (D) goes to zero in probability at J. For nonnegative tests the upper bound on the integrated mean is \((n/T)\int\varphi\), tending to the mean of the limit under unnormalized length. This forces \(L^1\) convergence by truncation, and positive and negative parts handle signed tests.

For a concrete failure of weak sufficiency, partition each edge into equal cells of width asymptotic to h and put the intended \(n\rho_*\,dx\) cell masses at midpoints, rounding to integers with bounded per-cell error and total n. The empirical probability converges weakly to \(\rho_*\,dx\) because there are \(O(h^{-1})=o(T)\) cells. Yet for a positive-integral test supported in \((-1/8,1/8)\), a fixed fraction of any compact interior subinterval sees no site. There \(\lambda\) is bounded below. The discrepancy stays strictly positive, so even a subsequence approaching the optimal risk is impossible.

## 5. Sufficiency after changing \(o(T)\) first visits, and the obstruction without changes

Suppose (D) holds and \(n/T\to p\in(0,1)\). For fixed \(0<\delta<\min(p,1-p)\), remove a uniformly random subset of \(\lfloor\delta T\rfloor\) first visits and replace it by a grid of constant intensity \(\delta/\ell\) on all edges, including the vertices at bounded cost. The resulting local measures converge vaguely in probability at J to
\[
 l_\delta(J)\,dt,\qquad l_\delta(x)=(1-\delta/p)\lambda(x)+\delta/\ell.
\]
Indeed every compact test has integrated thinning variance at most
\((Th)^{-2}\int\sum_i\varphi((x_i-x)/h)^2\,dx=O(1/(Th))\), with the sum restricted to the same edge. Countably many tests and tightness suffice. Use all first readings for the posterior and the regular portion for the shared-grid backup with \(\lfloor\delta T\rfloor\) second placements.

Here is the local estimator argument needed beyond piecewise grids. Along any convergent realization at an interior target x, let \(l=l_\delta(x)\). Take a smooth compact odd kernel q with \(\int t q(t)\,dt=1\). Write \(t_i=(x_i-x)/h\) and apply weights \(q_T(t_i)/(l T h^2)\) to the readings on the target edge. Set \(q_T=q+o(1)\) in a fixed finite family of smooth corrections so that
\[
 \theta_T=q_T M_{T,x}/l,\qquad
 \int(1,t,t^2)\,d\theta_T=(0,1,0).
\]
For example use \(1,t,t^2\) times a common positive smooth compact bump. The limiting moment matrix is invertible. The signed measures have bounded total variation on a common compact and converge weakly to \(q\,dt\). Noise variance divided by \(b^2\) tends to \(\|q\|_2^2/l\). Write \(D_T(z)=\int\cos(zt)d\theta_T\), \(S_T^*(z)=\int\sin(zt)d\theta_T\) and \(Q(z)=\int q(t)\sin(zt)dt\). The normalized squared signal error is exactly
\[
 h\sum_{k_j>0}(h^2+z_j^2)^{-s}
 \left|-\phi_j(x)D_T(z_j)+\frac{\phi_j'(x)}{k_j}(z_j-S_T^*(z_j))\right|^2,
 \qquad z_j=hk_j .
\]
The zero mode vanishes. The two scalar errors \(D_T(z),z-S_T^*(z)\) are \(O(|z|^3)\) near zero by the corrected moments and \(O(1+|z|)\) at infinity. The bounded eigenfunction amplitudes, linear counting and spectral gap give tails \(O(r^{7-2s})\) below r and \(O(R^{3-2s})\) above R. On compact annuli the transforms converge uniformly to \(0,Q(z)\), respectively for \(D_T,S_T^*\), by bounded support and variation. The derivative spectral limit in DESIGN therefore gives the limiting signal error \(\int_0^\infty z^{-2s}|z-Q(z)|^2\,dz/\pi\). Minimizing as in §2 and using (A) proves \(U_T(J)\to C(l_\delta(J))\) in probability over J and the thinning coins. This argument can be applied on almost surely convergent subsequences at the same random J. The estimator only upper bounds the variance, so no unknown target is needed for a policy.

The uniform grid bounds \(U_T\) for this fixed \(\delta\). Integrability of w then gives convergence of the weighted risks entering the clipped analysis, also averaged over thinning. Use the posterior quantizer for the other second slots and remove clipping with the shared-grid backup. The resulting upper limit is
\[
 \frac{Z}{2(1-p-\delta)^2}\int w(x) C(l_\delta(x))\,dx.
\]
Since \(l_\delta\ge(1-\delta/p)\lambda\), this tends to the sharp value. Fix a thinning seed by averaging at each T and take a slow diagonal in \(\delta\). This proves sufficiency with \(o(T)\) modifications. The proof does not require that \(\lambda\) itself be bounded above or away from zero at the vertices.

For an unmodified counterexample start with a sharp deterministic sequence. Fix a small interval inside one open edge and move every first site in that interval to one other fixed site outside it. The new limiting intensity is zero on that interval, so (B) and the analyst grid limit force the normalized optimal risk for this list to diverge. Choose successively smaller fixed intervals about the same interior point. Use the j-th interval only after the risk for that modification exceeds j at every subsequent horizon and the fraction moved is bounded by twice its limiting mass. The resulting diagonal changes \(o(T)\) sites, preserving (D) by integration of the absolute test, while the normalized optimal risk diverges. Thus a limiting local design test alone cannot control the mean on rare neglected regions.
