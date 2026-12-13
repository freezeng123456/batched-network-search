# Insurance for missed or very flat peaks

Work on the known flat torus of the [problem](problem.md). Allow either continuum access or N iid uniform sites independent of the path, with \(N b^m/L\to\infty,\ b=T^{-a}\), and \(T\ge L\ge T^\zeta\) for some fixed \(\zeta>0\). In the cloud setting one may use any independent fixed positive fraction of the cloud for design and another for snapping the list. We handle loss against the continuous maximum. As in [the count lemma](PATCHES.md), put \(\alpha=\nu-2,\ A_0=(\log T)^2,\ h=T^{-1/(2\nu)}\). In this note \(A=-D^2 f(X)\) and \(l=\lambda_{\min}(A)>0\) at the random maximizer X. All powers of logarithms below have finite exponents. Risk includes every visit and failure.

**Claim.** With at most \(T/\log T\) observations and \(L/\log T\) reported visits one can guarantee
\[
          \left\|D/(b^2 L^{-2/m})\right\|_{p}
                 \le C_p(\log T)^B,\qquad 1\le p<2.
\]
The list is visited. A pilot from this construction will also return an anchor useful for the more efficient design on typical paths.

## Curvature and separation

For every \(p<2\) we have \(E l^{-p}<\infty\). Integrate over the torus
\[
 \frac{1_{\{|\nabla f(z)|<u\}}}{\kappa_m u^m}
             |\det D^2 f(z)|\,\sigma_{\min}(D^2 f(z))^{-p}
\]
where \(\sigma_{\min}\) denotes smallest singular value. Local change of variables by the gradient near the nondegenerate X and Fatou bound the desired moment by the liminf of expected integrals. The jet has a nonsingular centered Gaussian density by smooth local jet tests in the Cameron–Martin space. Uniformly for \(|\nabla f|\le1\), the conditional Hessian density is bounded by \(C e^{-c\|H\|^2}\). Use \(|\det H|\le\sigma_{\min}(H)\|H\|^{m-1}\) and split H into its trace-free part and a multiple of identity. At fixed trace-free part the smallest singular value is the distance of that multiple to a set of at most m points. The singularity of order \(p-1<1\) is integrable uniformly with Gaussian decay. This proves the assertion. The same proof works in finitely many smooth charts for a fixed manifold.

A useful polynomial bound on spurious high values follows. Given small \(u\) and \(R\), the probability of a pair at distance at least R, with one the global maximum and the other within u of that value, is at most
\[
 C(\log T)^C R^{-C_m'}u+O_D(T^{-D})                                      \tag{1}
\]
for polynomially small u and \(R\gg\sqrt u\). On the Hessian sup bound \(C A_0\), a point within u of the optimum has gradient at most \(C\sqrt{A_0 u}\), by stepping along the gradient and Taylor's inequality. A grid of spacing \(\sqrt{u/A_0}\) therefore supplies two separated points with these gradient bounds and value difference \(O(u)\). The joint density of the two gradients and the value difference is at most a power of \(1/R\) by prescribing each coordinate with cutoff linear or constant functions supported in disjoint radius \(R/4\) balls, of norm \(O(R^{-\nu})\). Equivalently, for any coefficient vector pair the corresponding functional with a test prescribing its own jet vector. The Gaussian covariance dominates \(cR^{2\nu}I\). Grid cardinality squared cancels the gradient volume up to logs. The norm tails follow from the Gaussian increment estimate in PATCHES. This proves (1).

## Multiscale pilot

Partition recursively into dyadic cubes from fixed sufficiently small side to side \(s\asymp h(\log T)^P\), where P is a sufficiently large fixed constant. At each cube examined, side d, fit a polynomial of degree two in normalized coordinates from a fixed unisolvent pattern on the cube, with \(\lceil d^{-2\nu}\rceil\) independent readings per node. For a cloud, use the nearest training sites, fitting at the actual positions. Except with probability smaller than every power of \(T^{-1}\), each normalized position error is \(o(1)\), because \(Ns^m\) grows at least polynomially and a union bound over a fine grid controls the fill distance. Reject ill-conditioned fits with a fixed conservative threshold. Cap the number of cubes per level by \(C_m(1+\log T)^{4m+5}\), falling back to an arbitrary legal list if exceeded.

Simultaneously for every attempted cube the value, gradient and Hessian errors throughout it are bounded by
\[
            C A_0 d^\nu,\quad C A_0 d^{1+\alpha},\quad C A_0 d^\alpha,
                                                                     \tag{2}
\]
outside an event of probability \(O_D(T^{-D})\) for every D. Indeed Taylor expansion with the Hessian modulus from PATCHES gives the errors before interpolation, including the small enlargement for snapped nodes. The bounded inverse fit in normalized coordinates preserves these orders. Average noise satisfies the same value bound by a union over potential batches or conditional tails given each past. Use deterministic constants in the cutoffs, or one extra logarithm in all thresholds and correspondingly in the count proof. Retain a cube iff the fitted gradient has norm at most \(C A_0 d^{1+\alpha}\) somewhere in it. This can be tested by convex quadratic minimization. Examine every child of each retained cube.

On these events the cube of X survives at every level, and every retained cube is counted by PATCHES with a fixed enlarged constant. Thus overflow has the same negligible probability, including the factor \(2^m\) for children. Choose P so that \(2\nu P>4m+10\). The capped total number of readings is \(O(T(\log T)^{4m+5-2\nu P})=o(T/\log T)\) by a geometric sum.

At the last level retain in each retained cube the closed subset satisfying its fitted gradient test, called its feasible set. Let u be a point maximizing the fitted value over these sets, with deterministic measurable ties. The set containing X includes X. Thus \(f(X)-f(u)\le C A_0s^\nu\) and \(|\nabla f(u)|\le C A_0 s^{1+\alpha}\). By (1), for any sufficiently small fixed \(\eta>0\), except with polynomially small probability u lies within \(T^{-\eta}\) of X. On the event \(l\ge T^{-\kappa}\) for \(\kappa<\alpha\eta\), throughout a fixed multiple of this ball the negative Hessian is comparable to A, with relative error \(o(1)\), by the modulus bound. Thus
\[
                    |u-X|\le C A_0 s^{1+\alpha}/l.                      \tag{3}
\]
Taking \(\kappa\) small ensures this is \(o(h)\). This anchor property is separate from the moment guarantee, which remains valid on mislocalization.

## Cover all feasible sets

For a final cube let H be its fitted Hessian, \(v=A_0 s^\alpha\) and \(M=|H|+v I\), where the absolute value acts on eigenvalues. In eigen-direction i the feasible set has width at most \(C s\min(1,v/|\lambda_i(H)|)\) since the fitted gradient is affine. After applying \(M^{1/2}\) it lies in a ball of radius
\[
         C s v/\sqrt{v+\sigma_{\min}(H)}.
\]
Cover the transformed set with k centers at radius at most a fixed dimensional constant times that bound times \(k^{-1/m}\), with centers in the set. This follows by a regular grid of at most k boxes and selecting one point of the set in each occupied box. Use \(k=\lfloor L/(\log T)^{4m+9}\rfloor\) per cube. This takes \(o(L/\log T)\) reports and visits, eventually fitting both caps, and all fallback rules can be imposed in advance. The construction uses no knowledge of the winning cube.

In the cube containing X, \(v+\sigma_{\min}(H)\ge c l\) by (2). Along the segment to a chosen center the true negative Hessian is dominated as a quadratic form by \(C M\). Since X is stationary, some ideal visit has loss at most \(C(sv)^2 k^{-2/m}/l\). If sites are required, snap each ideal visit to the nearest reserved site and visit it. For the one ideal center certified by X, choose the witness using the path, training data and coins alone. The squared snapping distance has \(L^p\) norm \(O_p(N^{-2/m})\) here with deterministic constant depending on p, by the independent reserve and the uniform ball-volume bound. Taylor on the enlarged segment gives an additional cost bounded by \(C A_0\) times the squared displacement, with a constant factor on the original cost. Indeed when displacement is at most s the same metric domination holds on the enlarged cube by the Hessian modulus. For larger displacement the global Hessian bound and the cube diameter suffice. These snapping costs are absorbed by the claimed log bound.

On the negligible exceptions loss is bounded by \(2\|f\|_\infty\), with all finite moments by Gaussian continuity. Apply Hölder, then use the inverse curvature moment on the good event. This gives the asserted result, with no lower bound on the distance or value gap to the second best local maximum.

**Budget convention.** Reserve one reading and one list slot for an observed singleton on any overflow, empty final family, or rejected fit. Use its location as the dummy anchor in that case. Count all readings against T. The cap L concerns the distinct reported visits. In the original best-visit question take \(L=T\). The [independent check](INSURANCE_AUDIT.md) gives explicit exponent choices.
