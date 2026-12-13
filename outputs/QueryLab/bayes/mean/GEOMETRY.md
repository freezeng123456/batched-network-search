# Pilot and backup visits on an unknown manifold

Use the fixed embedded manifold, Matérn law, site observations and notation of LIMIT, with \(2<\nu<3\), \(m\ge2\), in the dense regime \(Nb^m/L\to\infty\) of mean/SHARP. Here
\[
 \alpha=\nu-2,\quad h=T^{-1/(2\nu)},\quad b=h^{1+\alpha}=T^{-a},
 \quad r=bL^{-1/m},\quad U=\log T .
\]
Assume \(T^\zeta\le L\le T\) for fixed \(\zeta>0\). In fact \(L\ge U^{4m+9}\) suffices for this note. Distances without a chart are ambient. Constants in proofs may depend on the fixed embedding. The learner uses only the site coordinates, budgets, dimension, smoothness and noisy observations.

**Outputs.** Fix \(1/(\nu-1)<\beta<1\), \(d=b^\beta\), and \(0<\gamma<1/(m+2\nu)\). A pilot and backup list together cost \(o(T/U)\) observations, with \(o(L/U)\) distinct reports. The list is visited and its continuous gap \(D_{\rm back}\) satisfies
\[
              \|D_{\rm back}/r^2\|_{L^p}\le C_p U^B,\qquad 1\le p<2. \tag{1}
\]
The pilot returns a site u in a precomputed d-net with \(O(d^{-m})\) members. Below X is the continuous maximizer, \(A=-\nabla^2 f(X)\) in an orthonormal tangent frame, and \(\ell=\lambda_{\min}(A)\). Outside probability \(O(T^{-c})\) for some \(c>0\),
\[
 \|u-X\|\le 6d,\qquad |\nabla f(u)|\le C H d,\qquad
 H=1+\|f\|_{C^2(M)},\qquad H\le C U,\qquad \ell\ge T^{-\kappa}.           \tag{2}
\]
Thus the normalized gradient is tight, with all fixed moments on this event. The function norm here uses any fixed finite atlas with inner margins and has all finite moments. The pilot also gives a uniform posterior approximation for analysis and a local quadratic fit. Their precise bounds are below. The reserve can be kept hidden until all placements.

## 1. Probability estimates on fixed charts

Call an exception negligible if its probability is \(O_J(T^{-J})\) for every fixed J. Use deterministic inner boxes of finitely many charts spanning M with larger chart margins for the proofs. By HEAT, each coordinate Hessian increment has standard deviation at most \(C t^\alpha\) over distance t. Gaussian tails and chaining as in mean/PATCHES give, outside a negligible event,
\[
 H\le C U,\qquad \operatorname{osc}_{O(t)} D^2 f\le C U t^\alpha
                   \qquad(T^{-1}\le t\le 1).                         \tag{3}
\]
Indeed one can use \(U+j\) in the dyadic increments at refinement depth j, summing Gaussian tails over polynomially many starting edges and \(O(2^{jm})\) refinements. A finite initial grid and the same chaining also give all moments of H. Smooth transformations having uniformly bounded derivatives through order three preserve (3), by the chain rule, shrinking the chart domains as needed.

The hypotheses of mean/PATCHES hold on these fixed boxes. In particular, uniformly over inner centers, a cutoff coordinate affine bump of slope \(t^{1+\alpha}\) supported on a ball of radius comparable to t has bounded Cameron–Martin norm by local Sobolev scaling at order \(m/2+\nu\). This uses the intrinsic spectral Sobolev norm equivalence of MANIFOLD, or HEAT (1) in normal coordinates followed by smooth chart changes. Therefore, outside a negligible event, at each dyadic \(T^{-1}\le t\le t_0\) at most \(C U^{4m+4}\) chart cubes of side t contain a point with coordinate gradient at most \(C_0 U^2t^{\nu-1}\), for any fixed \(C_0\). Apply the count in the fixed boxes before any adaptive selection. Its proof drops the global modulus event in favor of the local Hessian restriction in each expectation. No conditional Gaussian shift after the pilot is being asserted.

The inverse-curvature bound of mean/INSURANCE applies with \(\mathbb E\ell^{-p}<\infty\) for \(p<2\). At a critical point, the coordinate Hessian is the intrinsic one pulled back by a uniformly nonsingular change of frame. On each enlarged chart integrate the absolute Hessian determinant times its least singular value to power \(-p\) against the normalized indicator that the coordinate gradient is in a ball of radius tending to zero. Local change of variables near X in an inner box and Fatou suffice. The gradient and distinct Hessian entries have a uniformly nonsingular Gaussian law by cutoff linear and quadratic test functions. Conditional on a bounded gradient the Hessian density is bounded by \(C\exp(-c\|H_0\|^2)\) at matrix \(H_0\). The determinant removes one inverse singular power. Splitting off the scalar identity coordinate leaves at most m singularities of order \(p-1<1\) along that line, uniformly integrable with Gaussian weight. This proves the bound.

For polynomial \(\tau\downarrow0\) and \(R\gg\sqrt{\tau}\) the probability of a point y with \(\|y-X\|\ge R\) and \(f(y)\ge f(X)-\tau\) is at most
\[
       C U^{2m} R^{-\nu(2m+1)}\tau+\text{negligible}.                  \tag{4}
\]
On (3) the gradient there is at most \(C\sqrt{U\tau}\), by Taylor ascent. Two chart grids of step comparable to \(\sqrt{\tau/U}\) give a pair at ambient separation at least \(R/2\), both gradients bounded by \(C\sqrt{U\tau}\), with value difference \(O(\tau)\). The \(2m+1\) jet coordinates have covariance at least \(c R^{2\nu}I\). Indeed each unit vector of these jets can be prescribed by two disjointly supported cutoff constant and linear polynomials of norm at most \(C R^{-\nu}\), using chart radii a sufficiently small fixed multiple of R. Pair this test with the corresponding linear functional. Density times the allowed volume times the \(O((U/\tau)^m)\) pairs gives (4).

## 2. Nets, projection charts and fits

Independently randomize the order of the sites, splitting into two fixed positive fractions for training and reserve. Even given an unordered cloud as input, an independent uniform permutation of any deterministic enumeration produces an iid tuple unconditionally. Use only the resulting training tuple until placement. Discard ranks and any information about the unused tuple. The reserve remains independent of training, path, training noises and any further independent coins.

The training fill distance on all of M is at most \(e=d/U\) outside a negligible event. A deterministic mesh of \(O(e^{-m})\) points and small-ball volumes bounded below by \(c e^m\) give a failure bound \(C e^{-m}\exp(-c N e^m)\). Here \(N d^m=(Nb^m)b^{-m(1-\beta)}\) grows at least polynomially. This avoids any restriction on the growth of N. In particular \(e=o(h)\). Precompute maximal t-separated nets of training sites at the required scales, including d. Use greedy selection in tuple order. Each has at most \(C t^{-m}\) points by disjoint small balls, and every point of M lies within \(t+e\) of a net point on the fill event. Each ambient ball of radius \(C' t\) contains \(O_{C'}(1)\) net points by packing.

At center z and scale \(h\lesssim t\le 1/U\), choose m displacement vectors from training sites within t of z of largest m-volume, and take an orthonormal frame E of their span. Use projected coordinates \(P_z(x)=E^\top(x-z)\). Simultaneously at all such centers on the fill event, the maximizing volume is at least \(c t^m\). Indeed the cloud approximates points with tangent displacements half t along orthogonal directions, while all displacements have normal component \(O(t^2)\) by compact smooth embedding. Inverting the normalized winning matrix on its span gives plane error \(O(t)\). Compactness and the inverse function theorem give a common positive chart radius for these projections, inverse Lipschitz constant at most 2 on a smaller radius, and uniformly bounded derivatives of all fixed required orders. To see the uniformity, use graph neighborhoods about each point and tangent plane, allow a small neighborhood of frames, and take a finite subcover of the compact orthonormal tangent frame bundle. Shrink the ambient radius to keep every nearby point in the same graph. Thus all ambient \(8t\) balls and coordinate \(3t\) balls used below fit eventually. The learner never computes their inverse maps, denoted \(F_z\) in the proof.

Fix a quadratically unisolvent pattern inside the open unit ball, for example zero, \(\pm e_i/3\) and \((e_i+e_j)/3\) for \(i<j\) using coordinate vectors. For each pattern point v choose the site minimizing \(|P_z(x)-tv|\) among training sites within \(8t\) of z. Its coordinate error is at most e by applying coverage at \(F_z(tv)\). Fit a quadratic Q through the means of \(\lceil t^{-2\nu}\rceil\) fresh readings at each actual node, using coordinates divided by t for interpolation. Reject a normalized inverse norm above twice that of the fixed pattern. The test passes eventually on the fill event. All ties use measurable deterministic choices. Empty searches, failed rank checks, cap overflow or an empty final family can use one prebudgeted observed singleton at the first d-net point, also returned as the dummy anchor.

In physical coordinates on \(|v|\le3t\), simultaneously over all attempted fits,
\[
       \|D^j(Q-f\circ F_z)\|_\infty\le C U t^{\nu-j},
                                      \qquad j=0,1,2,                 \tag{5}
\]
outside a negligible event. Taylor at zero, (3) and bounded normalized interpolation give this bound. Each fresh averaged noise is bounded by \(U t^\nu\) except with probability \(2\exp(-U^2/2)\) conditional on its past and path, and at most T batches can be used. All constants in (5) are deterministic. Use \(U^2\) in the learner's thresholds to absorb them.

## 3. Refinement and the posterior comparison

Use dyadic scales t from the largest power of two at most \(1/U\) down to the smallest dyadic scale \(s\ge h U^P\), where \(2\nu P>4m+10\). Start with all coarsest net points. Retain a center if its fitted feasible set
\[
           S_z=\{v: |v|\le2t,\ |\nabla Q(v)|\le U^2 t^{\nu-1}\}
\]
is nonempty. At half scale try all net points within \(4t\) of any retained center, once each. Cap the number tried per level by \(\lfloor U^{4m+5}\rfloor\).

A closest net point to X is tried and retained at each level, since its distance is at most \(t+e\), successive such centers are within \(4t\), and its feasible set contains the projection of X by (5). Conversely, every retained center has a witness \(F_z(v)\) within \(4t\) with gradient in any valid fixed inner chart at most \(C U^2 t^{\nu-1}\). Assign this witness to one fixed chart cube of side t. A single cube can receive only boundedly many centers by packing. The count in §1 bounds retained centers by \(C U^{4m+4}\), and each has a bounded number of half-scale neighbors. The initial net has \(O(U^m)\) members. Hence the cap never binds outside the negligible exceptions. The deterministic cost is \(O(U^{4m+5}s^{-2\nu})=o(T/U)\).

Add the same fits at every point of a training net of scale \(g=T^{-\gamma}\), with a separate cap \(\lceil U g^{-m}\rceil\) on the number of centers. This costs \(O(U g^{-m-2\nu})=o(T/U)\). Every x has a fit at distance at most \(g+e\). Under any specified adaptive continuation, let \(\bar f\) be the posterior mean for an analyst given M, training tuple, resulting reading transcript including this batch, and independent learner coins. Under the joint law, in all fixed charts and hence in any of the locally valid frames,
\[
        \|D^j(\bar f-f)\|_\infty\le C U g^{\nu-j},
                  \qquad j=0,1,2                                      \tag{6}
\]
outside a negligible event. Take a conditionally independent posterior replica. Its joint law with the transcript is the original joint law. Bound both paths against the same fits by (5), taking derivatives locally in each covering chart with bounded transition maps. Conditionally the difference of the two paths has the law of \(\sqrt2(f-\bar f)\) by ordinary Gaussian regression at the realized sites. The adaptive likelihood is a product of Gaussian reading densities, with the design rule fixed at the realized past. If a batch is missing on a failure flag, use the comparison only on the transcript-measurable success event, charging failure separately. No selected location is assigned an unconditional fixed-design risk. The bounds hold with the same error probabilities for any specified further adaptive acquisition.

## 4. Pilot output

Over the union of final feasible sets choose a pair \((z,v)\) maximizing the corresponding Q. Compact polynomial optimization with deterministic lexicographic ties suffices. Its unknown lift \(y=F_z(v)\) satisfies
\[
     f(X)-f(y)\le C U s^\nu,\qquad |\nabla f(y)|\le C U^2 s^{\nu-1}.
\]
The learner chooses u minimizing \(|P_z(u)-v|\) among the d-net points within \(8s\) of z. A d-net point within \(d+e\) of y is eligible, so \(\|u-y\|\le 2(d+e)\). The selected quadratic remains valid at u by (5), since \(|P_z(u)|\le2s+d+e<3s\).

Take
\[
 0<\eta<\min\{1/(2\nu),\gamma/[2(2m+1)]\},\quad
 R=T^{-\eta},\qquad 0<\kappa<\min\{\alpha\eta,a(1-\beta)\}.
\]
By (4) with \(\tau=T^{-\gamma\nu/2}\), the value bound and (6), both y and every maximizer w of \(\bar f\) are within R of X except with polynomially small probability. Also \(\ell\ge T^{-\kappa}\) except with probability \(O(T^{-\kappa})\) by the inverse moment. For any fixed enlargement of this R-neighborhood and a valid uniform projection chart F there, let \(J=DF(F^{-1}(X))\) expressed in an orthonormal tangent frame at X. Then
\[
 -D^2(f\circ F)=J^\top A J+O(U R^\alpha),\qquad
 -D^2(\bar f\circ F)=J^\top A J+O(U R^\alpha+U g^\alpha).               \tag{7}
\]
At X there is no first derivative term in the Hessian transformation. Equations (3) and (6) give the rest. Both errors are deterministically \(o(\ell)\) on these events. In particular this holds in a chart centered at u chosen by the volume rule with scale comparable to h, for which \(J^\top J=I+o(1)\). Integrating along the coordinate segment from X to y gives
\[
               \|y-X\|\le C U^2 s^{\nu-1}/\ell=o(d).
\]
Hence (2) holds by uniform local metric comparison and the Hessian bound. Only this localization step spends polynomial failure probability. The backup below does not require (2), a lower cutoff on \(\ell\), or separation of near-maxima.

## 5. Visiting all feasible regions

At every final retained center put \(H_z=D^2 Q\), \(v_0=U^2s^\alpha\) and \(M_z=|H_z|+v_0 I\) in its projection coordinates. Absolute value acts on eigenvalues. In the eigenbasis the width of \(S_z\) in direction i is at most \(C s\min(1,v_0/|\lambda_i(H_z)|)\), since its gradient test is affine. Consequently \(M_z^{1/2} S_z\) lies in a ball of radius
\[
                   C s v_0/\sqrt{v_0+\sigma_{\min}(H_z)}.
\]
Use \(k=\lfloor L/U^{4m+9}\rfloor\) representatives per set. Grid its enclosing coordinate box into \(\lfloor k^{1/m}\rfloor\) subdivisions on each axis, taking one point from the transformed set in each occupied closed subbox. Transform back. This covers at radius at most \(C_m k^{-1/m}\) times the displayed bound in the transformed metric. At most \(L/U^4\) visits are needed.

In a final patch containing X and with \(P_z(X)\in S_z\), (5) gives
\[
 v_0+\sigma_{\min}(H_z)\ge c\ell,\qquad
 -D^2(f\circ F_z)\preceq C M_z\quad (|v|\le3s).
\]
The first inequality uses the congruence at X and the second follows from operator norm error. A representative \(v_*\) witnessing the covering guarantee for X therefore has ideal gap at most \(C (s v_0)^2 k^{-2/m}/\ell\), by Taylor on the segment from \(P_z(X)\).

For each representative choose the nearest reserve site in projected distance among those within ambient \(8s\) of z. Empty searches may use any reserve site. Deduplicate, visit and report. For analysis choose the witnessing patch and \(v_*\) using the path, training tuple, pilot observations and independent coins alone. On their good event the lift \(F_z(v_*)\) is within \(4s\) of z. For \(0<t\le s\) any reserve site within ambient t of this lift qualifies with projected error at most t. Thus conditional on those variables the chance of no qualifying site with that accuracy is at most \(\exp(-c N t^m)\). Failure at s is negligible. For selected projected error \(\Delta\le s\), the segment to the snapped coordinate stays in the \(3s\) ball. The metric bound and squared triangle inequality give actual gap at most
\[
          C (s v_0)^2 k^{-2/m}/\ell + C U^2\Delta^2 .
\]
Here \(\|M_z\|\le C U^2\) by (3) and (5). The conditional \(L^p\) norm of \(\Delta^2\mathbf1_{\{\Delta\le s\}}\) is at most \(C_p N^{-2/m}\) by tail integration. No union over placements is needed. Use \(N^{-2/m}=o(r^2)\), the unrestricted inverse moment and \(k\ge L/(2U^{4m+9})\). They give (1) with \(B=4+2P(\nu-1)+2(4m+9)/m\). On negligible exceptions use \(2\|f\|_\infty\) and Hölder, since \(r^{-2}\) grows at most polynomially. All caps include room for an observed fallback singleton. This proves (1) regardless of the chosen anchor's success.
