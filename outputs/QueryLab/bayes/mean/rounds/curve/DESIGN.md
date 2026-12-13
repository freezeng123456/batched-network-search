# The optimal first sampling density on a network

Take the [full graph model](GRAPH.md), with exactly two batches allowed. The prior and the graph are known. Write \(X=\arg\max f,\ A=-f''(X)\), with the derivative taken along the incident edge at a leaf. Use arclength \(dx\), without normalizing the total length. Let
\[
 a=\frac{\nu-1}{2\nu+1},\quad C_\nu=\frac{1}{(2\nu+1)\sin(3\pi/(2\nu+1))},\quad
 Z=\frac{\pi\sqrt3}{2},\qquad
 w(x)=p_{f'(x)}(0)\Pr\{x\text{ globally maximizes }f\mid f'(x)=0\}
\]
on each open edge, using Gaussian regression. Define \(L=\int w^{1/(1+2a)}\,dx\).

**Proposed sharp formula.** When the first count \(n/T\to p\) is prescribed, \(0<p<1\), the best expected gap satisfies
\[
 \lim T^{2+2a}\inf E D=
 \frac{Z C_\nu}{2}\,p^{-2a}(1-p)^{-2}L^{1+2a}.
 \tag{1}
\]
At the endpoints the scaled limit diverges. With free counts the optimum first fraction is \(p_*=a/(1+a)\). The first empirical measure, normalized by its count, must converge weakly to the arclength density
\[
 \rho_*(x)= w(x)^{1/(1+2a)}/L .
 \tag{2}
\]
One attaining sequence approximates this density by increasingly fine piecewise constant regular grids. Weak convergence on its own need not suffice for optimality.

A vertex of degree \(D_v\ge3\) has a concrete effect. On any incident edge at distance x from it,
\[
 w(x)\asymp x^{D_v-2},\qquad
 \rho_*(x)\asymp x^{(D_v-2)/(1+2a)} .
 \tag{3}
\]
Therefore uniform arclength is strictly suboptimal on every such graph. For example a five-arm star at \(\nu=5/2\) uses one fifth of the budget to measure, and the limiting first density along each arm vanishes quadratically at the hub. This is a statement about the limiting density followed by the spatial limit, without an assertion at distances shrinking with T. Including all vertices costs only a bounded number of visits. Leaf winners do not enter w.

## 1. The inverse-curvature measure and the junction

The [graph jet estimates](graph_jets.md) show that almost surely all interior critical points are simple, each leaf has nonzero second derivative and no nonleaf vertex maximizes. Distinct possible maximizers almost surely have different heights. For separated interior candidates on compact edge subintervals use a mesh of step h. On a bounded edgewise \(C^2\) event, two tied candidates force two gradients and a height difference of order h at mesh points. Their joint density is uniformly bounded by compactness and disjoint smooth tests prescribing jets. The union bound costs \(O(h)\). For one leaf drop one gradient and one mesh index, using also a smooth function constant near that leaf. Two leaf heights have nondegenerate difference. Exhaust the compacts, separation and norm bounds. This verifies uniqueness. Also \(E A^{-1}<\infty\) by the graph estimates.

On open edges there is an exact identity
\[
 E[A^{-1}{\bf1}_{X\in dx}] = w(x)\,dx.                         \tag{4}
\]
To see this locally, take a smooth compactly supported function with slope one on the subinterval and split \(f=F+Z_0\psi\) by Gaussian projection onto this Cameron–Martin direction, \(Z_0\) independent of F with nonzero variance. For fixed F, criticality at x requires \(Z_0=-F'(x)\). Integrate over \(Z_0\) by change of variables on the countably many monotonic pieces where \(F''<0\). The Jacobian \(|F''|\) cancels the inverse curvature. Retain exactly the x maximizing \(F-F'(x)\psi\) globally. The density of \(Z_0\) at \(-F'(x)\) times this indicator averaged over F is the conditional expression w, by independence and the unit slope. Degenerate criticality has conditional probability zero at fixed interior x. This proves (4) by a countable cover. In particular w is integrable, bounded on compacts in open edges and strictly positive there. For positivity, conditional on vanishing slope a smooth Cameron–Martin bump with unique, strictly concave peak at x is in the support of the conditional field. Projection onto the kernel of the slope functional gives its conditional Cameron–Martin space. The small-ball statement follows by a finite-dimensional Gaussian shift of the centered residual or the Cameron–Martin theorem.

At a junction label outgoing slopes \(d_i\), with x on end 1. They sum to zero. Set \(H=\sup|f''|\). If x wins and \(f'(x)=0\) then \(|d_1|\le x H\), and \(f(x)-f(0)\le H x^2/2\). Comparing the point at distance x along each other end gives \(d_i\le x H\). The zero sum gives \(|d_i|\le (D_v-1)x H\) for each i. Conditional on \(f'(x)=0\), the \(D_v-2\) slopes \(d_2,\ldots,d_{D_v-1}\) have a uniformly nonsingular covariance as \(x\to0\). Indeed all but one vertex slopes can be prescribed arbitrarily by linear functions cut off on the incident ends with the remaining slope forced by Kirchhoff. Regress H's underlying Hessian field on these slopes. The residual supremum \(H_0\) has uniformly bounded moments, and \(H\le H_0+C|(d_2,\ldots,d_{D_v-1})|\). Absorb the second term for small x and integrate the bounded Gaussian density independently of \(H_0\). This yields the upper power in (3).

For the lower power condition on \(f'(x)=0\) and each of these free slopes lying in a small interval centered at \(-x/(D_v-1)\) of width \(c x\). Their probability costs only a constant times \(x^{D_v-2}\). Uniformly over these values, there is fixed positive conditional probability of being close in edgewise \(C^2\) to a smooth peak template equal to \(-y^2/2\) at distance y on all incident ends near the vertex, strictly lower away from it. Choose a common negative plateau away from the vertex, with smooth connections. To justify the uniformity, couple conditional residuals by subtracting the finite regression from the same field. The covariance matrices converge to the nonsingular ones for all but one vertex slopes and regression functions converge in \(C^2\) by the jet bounds. The conditional means tend to zero. The template is in the limiting conditional Hilbert space because it has zero first slopes and common quadratic jets. Hence the stated open ball retains positive probability. On that event \(d_1=(1+O(\epsilon))x\) by integration from x, and the forced final slope is strictly negative for small fixed neighborhood size \(\epsilon\) and c. All other ends decrease locally, while x is the unique peak along end 1 by strict concavity. The fixed exterior separation guarantees global maximality. Since the slope density at zero stays between positive constants, (3) follows. Loops are treated as two separate ends.

## 2. Interior information on an edge

Put \(s=\nu+1/2,\ h=T^{-1/(2s)},\ b=h^{\nu-1}=T^{-a}\). For a deterministic observed list let \(U_T(x)=\operatorname{Var}(f'(x)\mid\text{readings})/b^2\), \(P_T=1/U_T\), and let \(\mu_T=T^{-1}\sum_i\delta_{x_i}\).

The needed local spectral limit has a short proof. On a compact subinterval of an open edge, with the notation \(k_j,\phi_j\) of [the graph estimates](graph_jets.md), put
\[
 \Lambda_{x,h}=h\sum_{k_j>0}\frac{\phi'_j(x)^2}{k_j^2}\,\delta_{hk_j}.
\]
It tends vaguely on \((0,\infty)\), uniformly there in x, to \(dt/\pi\). Indeed for even Schwartz q with compactly supported Fourier transform, the wave representation of \(q(h\sqrt{\Delta_\Gamma})\) agrees on the subinterval with the line kernel for small h, also in both spatial derivatives. The reason is the one-dimensional wave equation. With smooth data supported in the edge the graph solution from the eigenfunction series agrees by d'Alembert's formula in the characteristic cone up to either endpoint. Integrating against the time Fourier kernel gives equality on compact subintervals as distributions, hence pointwise with derivatives by rapid decay. Differentiating once in each variable at the diagonal gives
\[
 \int t^2 q(t)\,d\Lambda_{x,h}(t)=\int_0^\infty t^2 q(t)\,dt/\pi.
\]
The graph estimates bound \(\Lambda_{x,h}([0,t])\le Ct\) using the fixed positive spectral gap and linear counting. Fourier cutoff approximates any even Schwartz test in Schwartz seminorms, giving the asserted convergence by division away from zero. The mass bound also controls integrable power tails at both ends.

For any odd real compact smooth g with \(g'(0)=1\) set \(g_{x,h}(y)=g((y-x)/h)\) on the edge and zero elsewhere. Then
\[
 h^{2\nu}\|g_{x,h}\|_{\mathcal H}^2
 =\int (h^2+t^2)^s |\widehat g(t)|^2\,d\Lambda_{x,h}
 \longrightarrow E(g):=\int_{\mathbb R}|t|^{2s}|\widehat g(t)|^2\,dt/(2\pi)
\]
uniformly on such compacts. Here \(\widehat g(t)=\int e^{-itu}g(u)du\). This follows from the sine part of each eigenfunction expanded at x. Constant modes give zero. The same precision inequality as [for the circle](../twobatch_constant.md) now gives
\[
 P_T(x)\le E(g)+o(1)+\frac{1}{Th}\sum_i g((x_i-x)/h)^2.
 \tag{5}
\]
Terms on other edges vanish. If \(\mu_T\to\mu\) weakly, integration against compactly supported nonnegative continuous tests shows that any vague subsequential limit P of \(P_T dx\) on open edges satisfies
\(P\le E(g)dx+\|g\|_2^2\mu\). Local mass is bounded by (5). Writing \(\lambda=d\mu_{\rm ac}/dx\), the density of the absolutely continuous part of P is bounded above by
\[
 \inf_g\{E(g)+\lambda\|g\|_2^2\}=1/(C_\nu\lambda^{-2a}).
 \tag{6}
\]
A countable family of tests optimized at positive rational intensities suffices. The equality is Cauchy–Schwarz in Fourier variables with minimizer proportional to \(-it/(|t|^{2s}+\lambda)\), approximated by compact smooth odd tests with slope corrected to one, and a limit at zero intensity.

If the list includes a uniform grid at a fixed positive intensity times T on each edge then \(U_T\) is uniformly bounded, and order-j posterior standard deviations are \(O(h^{\nu-j})\), \(0\le j\le2\), on closed edges. Apply local quadratic least squares on one-sided length h intervals wherever necessary, using the increment bound and \(\asymp T h\) points. Projection can only improve this estimate. Along a subsequence take a weak-star limit U of \(U_T\) in \(L^\infty\). The scalar inequality \(U_T\ge2t-t^2P_T\) for rational t, tested on nonnegative continuous functions and followed by passage to absolutely continuous parts, gives \(U\ge C_\nu\lambda^{-2a}\) almost everywhere. Consequently
\[
 \liminf\int w U_T\,dx\ge C_\nu\int w\lambda^{-2a}\,dx.
 \tag{7}
\]
This proof allows singular design components and needs only integrability of w.

For a piecewise constant positive density \(\lambda\) and regular grids of that local intensity times T there is equality. To check the upper bound at fixed x interior to a piece, take an odd compact smooth kernel q with \(\int u q(u)\,du=1\). Estimate by \(h^{-1}\int q(u) f(x+hu)\,du\), replacing function values by the observations at nearest grid points. Snapping the signal introduces rms \(O(1/(T h))=o(b)\). The noise variance divided by \(b^2\) tends to \(\|q\|_2^2/\lambda\) by the cell widths and \(T h^{2\nu+1}=1\). For \(Q(t)=\int q(u)\sin(tu)\,du\) the unsnapped squared error divided by \(b^2\) equals
\[
 \int (h^2+t^2)^{-s}|t-Q(t)|^2\,d\Lambda_{x,h}
 \longrightarrow\int_0^\infty t^{-2s}|t-Q(t)|^2\,dt/\pi .
\]
At zero \(t-Q(t)=O(t^3)\) and \(6-2s>-1\). At infinity \(2-2s<-1\). By Plancherel the minimizing sine transform is \(Q(t)=\lambda t/(\lambda+|t|^{2s})\), yielding \(C_\nu\lambda^{-2a}\). Approximate it by smooth odd transforms equal to t near zero and zero at infinity with convergence in the two displayed squared errors. Their inverse transforms are Schwartz. Cut these off smoothly in physical space and correct the first moment by a fixed odd test. The change in Q is bounded near zero by \(o(1)t^3\) by the corrected first moment and the third absolute moment of the error, and converges in \(L^2\) elsewhere. This justifies the compact test infimum. The uniform grid bound and dominated convergence for the upper limit prove equality in (7).


## 3. Converting information to the best true visit

Here are the changes needed in the [posterior and quantization proof](../twobatch_constant.md), sections 3–5. Start with any deterministic first list with \(n/T\to p\). Grant the analyst an additional \(\epsilon T\) observations on a uniform grid over all edges. These do not score and do not change the policy's actions. Denote the posterior mean maximizer by u and its negative second derivative by B when interior. The standard deviation bounds after (6) and the prior increment bound imply edgewise \(C^2\) consistency in probability. Indeed the centered Gaussian residual has increments dominated in variance by those of the prior, hence tight edgewise derivatives through order two, with pointwise variances tending to zero. Finite graph size suffices.

When X is a leaf, with probability tending to one on that event u is the same leaf. The posterior mean satisfies the exact endpoint condition, has strictly negative second derivative nearby with high probability after an exhaustion by fixed curvature and neighborhood bounds, and the exterior has a strict gap. If X is interior, u is on the same edge in probability. Work first on interiors in compact trims away from vertices. Their boundaries have zero winner probability by (4). On this part of the law \(B-A=o_P(1)\), \(u-X=O_P(b)\) by the centered posterior derivative at u and integration of the Hessian. The residual Hessian standard deviation bound gives
\[
 |U_T(u)-U_T(X)|\lesssim h^{\nu-2}|u-X|/b=o_P(1).
\]
On a compact trim \(P_T(X)\) is tight by (5), the bounded winner density there (the same slope change of variables as (4) with weight A), and independence of the first design. Thus both the local variance and curvature can be restricted to compact positive ranges with arbitrarily small probability cost.

On transcript-measurable such restrictions about u, the conditional distribution of
\[
 Y=B^{1/2}(X-u)/b
\]
is within \(o_P(1)\) in total variation of \(N(0,U_T(u)/B)\), with an arbitrary cemetery value on other edges. More precisely the distance times the restriction indicator tends to zero. To see this, decompose the posterior into mean, an independent residual with derivative zero at u, and the regression on a standard normal giving the remaining derivative \(b U_T(u)^{1/2}Z_0\). The regression coefficient has edgewise \(C^2\) norm tending uniformly to zero by the pointwise variance bounds. On fixed compact t ranges the equation for a critical point at \(u+bt\) then gives \(Z_0=B t/U_T(u)^{1/2}+o_P(1)\) in \(C^1\). Change variables on these ranges, integrating out the independent residual as in the linked proof. The difference between counting this critical point and counting the maximizer costs at most the mass of maxima outside the range and a vanishing probability of failed invertibility. This mass tends to zero as the ranges grow by tightness. Consistency and the leaf observation above ensure the switch of edge and interior indicators costs \(o(1)\).

Count original visits within \(\sqrt b\) of u. Only \(o_P(T)\) first visits can be there on compact trims, by the bounded density of X there and independence of its first design. Thus at most \((1-p+o_P(1))T\) sites matter. Outer sites cannot compete at clipped loss \(M b^2/T^2\), for fixed M, by separation and Taylor at X. Transform inner sites by the same affine map as Y. The scaled gap \(T^2 D/b^2\) is bounded below, up to a vanishing error after clipping, by half the scaled squared distance of Y to these sites. For a normal of variance V the optimal squared error of k centers is \((Z+o(1))V/k^2\), uniformly on compact variance ranges, by scalar Gaussian quantization. The [clipping argument](../../SHARP.md) appends \(\eta T\) centers with an integrable polynomial error envelope, so the clipped lower bound costs at most a vanishing tail as \(M\to\infty\) for fixed \(\eta>0\). Consequently the lower limit is at least
\[
 \frac{Z}{2(1-p+\eta)^2}
 \liminf E[{\bf1}_{X\text{ interior}} A^{-1}U_T(X)]
 =\frac{Z}{2(1-p+\eta)^2}\liminf\int w U_T\,dx .
\]
We used (4) after exhausting the compact restrictions. The tails are uniformly integrable by the analyst grid and \(E A^{-1}<\infty\). Only interior mass was charged.

Pass to any weak limit of the original first measure with absolutely continuous density \(\lambda_0\). Apply (7) at intensity \(\lambda=\lambda_0+\epsilon/|\Gamma|\), then let \(\epsilon,\eta\downarrow0\). The result is
\[
 \liminf T^{2+2a} ED\ \ge\
 \frac{Z C_\nu}{2(1-p)^2}\int w\lambda_0^{-2a}\,dx.
 \tag{8}
\]
The formula is interpreted by monotone limits for a zero density or an endpoint fraction. Hölder and \(\int\lambda_0\le p\) give the lower bound in (1), with equality only when the entire mass is absolutely continuous and \(\lambda_0=p\rho_*\). Randomization cannot improve the infimum. Necessity in probability for sharp randomized first designs follows by conditioning on the seed. Any closed subset excluding the optimal measure has a strictly higher asymptotic lower bound by compactness and (8), applied to a sequence approaching its infimum.

## 4. Attainment

For a fixed positive bounded piecewise constant design with integral p, use regular grids on its finitely many pieces, rounding each count within a bounded amount, scaling the intensities by \(n/(pT)\) if needed. Include all vertices as visits. One may equivalently reserve a small positive uniform first fraction and superpose the remaining regular grids. For the latter option pool the linear estimates on each grid in proportion to their intensities, using the same kernel and adding independent noise variances. The sum has exactly the limiting noise factor for the combined intensity. Thus (7) is sharp. One uniform first grid of fixed positive intensity suffices for the [backup from the leaf audit](circle_attack.md) with \(\rho T\) second visits for any fixed \(0<\rho<1-p\). For the single piecewise regular design the same conclusion holds. The mesh is bounded above and below by constant multiples of \(1/T\) within pieces. Local least-squares Gram matrices have uniform upper and lower bounds by integration over any fixed fraction of a normalized cell and the positive intensity bounds. Duplicates at finitely many joins may be discarded. Both implementations give uniform integrability of the scaled gap.

For the other second visits use a nearly optimal normal quantizer in the Y coordinate conditional on the first readings, mapping back to the edge at u. Project out-of-edge centers to its endpoints. Fall back on an arbitrary list on unusable transcripts. The vertices already cover leaf winners. The previous total variation argument on compact restrictions applies to the upper clipped error as well, since any center within the clipping distance of Y gives a valid Taylor upper bound. Let T grow, remove restrictions and clipping using the backup, then send \(\rho\downarrow0\). This matches (8) for a piecewise regular design. Finally average \(p\rho_*\) on successively finer nested edge partitions. These averages tend almost everywhere to \(p\rho_*\). For clarity one can first mix a small positive uniform component into that density. Then the inverse power is bounded by a fixed constant, so dominated convergence against w applies. Removing the mixture costs a factor tending to one by domination by a constant times \(w\rho_*^{-2a}\), which is integrable. A diagonal sequence of feasible policies attains (1). Minimizing its strictly log-convex factor in p gives the claimed fraction.

The calculation describes the Bayes optimum under unrestricted computation, including knowledge of the prior weight w. It does not supply a finite-sample efficiency guarantee for estimating that weight.

