# Optimal batch rates on a metric graph, including leaves

**Rate after independent review.** Let \(\Gamma\) be a fixed known finite compact metric graph with edges of positive length, at least one edge and no isolated vertices. Use the continuous version of the Gaussian field with zero mean and arclength covariance operator \((I+\Delta_\Gamma)^{-\nu-1/2}\), where the nonnegative Laplacian has standard continuity and Kirchhoff conditions, \(2<\nu<3\). A visit anywhere on the graph gives the value plus fresh independent standard Gaussian noise. A whole batch must be chosen before reading any of its results. The loss D is the global maximum minus the best true value visited. With T visits and at most R batches,
\[
 \inf_\pi E D_\pi \asymp T^{-\gamma_R},\quad
 \gamma_R=2+2a_{R-1},\quad
 a_0=0,\quad a_j=\min\left\{\frac{\nu-1}{2\nu},
 \frac{\nu-1}{2\nu+1}(1+a_{j-1})\right\}.
 \tag{1}
\]
The upper rule has the same order in some \(L^{1+\delta}\) for fixed graph and smoothness. Constants in the mean can be uniform in the number of rounds because the recursion reaches its cap. No sharp coefficient is claimed for a graph with vertices.

[Li, Sanz-Alonso and Yang, §§2.3–2.4](https://arxiv.org/pdf/2510.27643#page=6) use the Kirchhoff operator and score the best true query in (13). Their [regret theorem](https://arxiv.org/pdf/2510.27643#page=7) treats a bounded RKHS objective with a sequential algorithm. Here the objective is a draw from the full prior. Their SPDE exponent for this covariance is \((\nu+1/2)/2\), with unit scale and range parameter. The arms may meet in arbitrary finite networks. The constants below need not be uniform over graphs. The same proof permits fixed positive range and scale.

## Lower bound and ordinary edge pieces

Choose a closed subinterval inside an open edge. A smooth compactly supported bump with an isolated quadratic peak in that interval belongs to the covariance Hilbert space. A sufficiently small ball about it in the edgewise \(C^2\) norm has positive Gaussian probability. Indeed finite spectral sums approximate this smooth bump in that norm by iterated application of the Laplacian, and a centered continuous Gaussian remainder has positive small-ball probability. On the event the maximizer X is in the interval with uniform global quadratic separation (use a bounded distance if disconnected). Apply [the posterior lower proof](../compact_lower.md) there with \(d=1\). All gradient test bumps can be supported inside the edge, with RKHS cost at most \(C h^{1-\nu}\) at scale h by [the graph field estimates](graph_jets.md). The integral of each visit's local count over the target interval is at most \(2h\). No assumption on visits outside this interval is required. This proves the lower bound even at the capped rate under unlimited feedback.

For the upper bound include all vertices and the finitely many fixed cut points of the following decomposition. Costs at bounded T can be covered by enlarging the constant. Remove a small fixed open collar of length \(r_0\) from each leaf end. Work separately on the remaining half-edges, using fixed positive fractions of T and running their batches in parallel. Use a grid alone if \(R=1\).

Here is the local version of [the circle rule](CIRCLE.md) that will also be used in the collars. Write \(\alpha=\nu-2,\ b=\nu-1,\ a=a_{R-1}\). On a fixed unit interval let F be centered Gaussian, \(G=F', H=F''\), with

1. uniformly bounded rms jets G,H and a uniform positive lower bound on their joint covariance,
2. \(\|H(y)-H(z)\|_2\le C|y-z|^\alpha\),
3. a lower bound \(c d^b\) on conditional standard deviation of G at a point given its values at other points of nearest distance d.

No bound on the random additive constant is needed. For noise standard deviation \(\sigma\ge1\) use M visits and \(n_0=M/\sigma^2\) effective readings. Let E denote the event that an interval maximum is stationary, and D' the loss from the local maximum. For \(1<p<2/(1+2a)\),
\[
 E[{\bf1}_{E}(D')^p]\ \lesssim\
  \left[M^{-2}\max(1,n_0)^{-2a}\right]^p.
 \tag{2}
\]
Here and below the expectation symbol is distinguished by its argument from the event E. With bounded \(n_0\), use the regular grid. Otherwise use the circle rule with fitting size \(\lfloor c n_0/(W k^6)\rfloor\), averaging \(\lceil\sigma^2 s_j^{-2\nu}\rceil\) observations per node. Use the original placement size based on M and its reserved M-grid. This preserves the cost bounds and the rms errors. The count proof for [near-critical intervals](curve_count.md) orders from the left and uses the first derivative density at the initial point. For the [small-gradient estimate](../UPPER.md), short divided differences have conditional variance bounded below by a positive constant by assumptions 1 and 2, and longer distances use 3. The scalar conditional small-Hessian probability is \(O(u)\) on an interval of width u. Uniform Gaussian supremum tails follow from the increment bound by the dyadic chaining in the circle proof. That proof on E needs only the bound for the inverse curvature at a stationary winner, which follows by counting all stationary points. On total failure of copies \(n_0\lesssim W_* k_*^6\) still holds, and the grid is paid for from M. These arguments prove (2) with constants uniform under the three assumptions. A fixed finite change in interval length is absorbed by rescaling. The graph jet and bump bounds verify the assumptions on each remaining half-edge. An interior global winner on such a piece is stationary, and fixed endpoints are visited.

## Leaves require a separate design

Along a leaf edge with distance x from the endpoint, \(f'(0)=0\) deterministically. Its marginal derivative density at zero grows like \(1/x\). Summing a uniform bound over all near-endpoint critical points would lose the desired estimate.

Use shells \([r,2r]\), \(r=r_0 2^{-j}\), \(j\ge1\), and normalize the local field to
\[
 F_r(y)=r^{-\nu}(f(ry)-f(0)),\qquad 1\le y\le2.
\]
Take \(r_0\le1\). The noise standard deviation is \(r^{-\nu}\) in these units. The rule uses derivatives of quadratic fits and placement grids. Simply rescale the observations by \(r^{-\nu}\). Their unknown common offset has no effect.

**A change of one Gaussian coordinate.** Put \(B=f''(0)\), with variance \(v_B>0\), and
\[
 U=r^{-\alpha}B,\qquad G_r=F_r'=Z_r+U c_r,\qquad
 c_r(y)=r^{-1}\operatorname{Cov}(f'(ry),B)/v_B .
\]
Here \(Z_r\) is independent of U. By the increment estimate \(c_r(y)=y+O(r^\alpha)\), uniformly bounded away from zero for small collars, and \(c'_r(y)=1+O(r^\alpha)\). By projection, \(Z_r,Z'_r\) have uniformly bounded rms, using \(f'(x)-xB=O_{L^2}(x^{1+\alpha})\). The increments of \(Z'_r\) have rms \(O(|y-z|^\alpha)\), as do the increments of \(c'_r\) in absolute value. Replace U under an auxiliary law Q by an independent \(N(0,S^2)\) for a large fixed S. All constants in (2) are then uniform in the shell. For the lower jet and prediction bounds even the residual alone suffices. Its law is that of the derivatives conditional on \(B=0\). Test with bumps of the form \(r^\nu\psi((x-ry)/r)\) supported away from zero, prescribing either of the two normalized jets and having bounded norm. For prediction shrink the support radius to \(rd/3\) and the amplitude to \(r^\nu d\) for a unit normalized slope, at cost \(O(d^{1-\nu})\). All such bumps annihilate B.

Let \(E_r\) denote that the shell maximum is stationary. On \(E_r\), \(|U|\le C\sup|Z_r|\). On the joint space of U, the residual and independent noises the density ratio satisfies
\[
 \frac{dP}{dQ}\le C_S r^\alpha \exp(U^2/(2S^2)).
\]
On \(E_r\) the exponential is bounded in any preselected fixed \(L^l(Q)\) uniformly in r by choosing S sufficiently large. Indeed \(\sup|Z_r|\) has uniform sub-Gaussian tails independently of S. Fix \(1<p<p'<2/(1+2a)\) and take \(l=p'/(p'-p)\). Use Hölder and (2) under Q. Writing \(D'_r\) for the normalized shell loss under the physical rule using M visits, we obtain
\[
 E_P[{\bf1}_{E_r}(D'_r)^p]\le
 C r^\alpha \left[M^{-2}\max(1,M r^{2\nu})^{-2a}\right]^p .
 \tag{3}
\]
The auxiliary law does not enter the algorithm.

**Beating the rest of the graph.** There exists \(\eta>0\) such that
\[
 P(X\in[r,2r])\le C r^{\alpha+\eta}.
 \tag{4}
\]
Here X is a measurable graph maximizer. To see this use the [leaf persistence estimate](leaf_persistence.md) with the [graph spectral argument](graph_jets.md). Given \(f'(x)=0\), beating a geometric sequence of more distant sites costs a factor \(O(x^\beta)\) for some \(\beta>0\). At that critical point the conditional rms of \(f''(x)\) is \(O(x^\alpha)\). Use the height-marked Rice bound of section 3 there with weight \(|f''(x)|\) inside the integral, thereby counting winners with unit weight. Cauchy–Schwarz, the derivative density \(O(1/x)\) and integration over the shell give (4) with \(\eta=\beta/2\). Endpoints of shells are almost surely not stationary. Only comparisons along the same edge are used.

**Allocation and summation.** Give this shell \(M=\lfloor cT/(1+j)^2\rfloor\) visits. Run all active shells in parallel with separate noise. If \(M=0\) use the already visited leaf as the fallback witness. For active shells set \(L_j=1+j\), and choose \(1\le z<p\). On \(\{X\in[r,2r]\}\) the true loss D is at most \(r^\nu D'_r\). By (3), (4) and Hölder,
\[
 E[D^z{\bf1}_{X\in[r,2r]}]
 \le C T^{-(2+2a)z} L_j^{(4+4a)z}
 r^{\,\alpha+\eta(1-z/p)+z(\nu-4\nu a)} .
 \tag{5}
\]
The replacement of the max by \(M r^{2\nu}\) only enlarges the bound. Since \(4\nu a\le2(\nu-1)\), the exponent of r is at least
\(\eta(1-z/p)-\alpha(z-1)\), strictly positive for z sufficiently close to one. This is the point at which the global comparison is needed. The series over shells converges even at saturation. For the inactive tail \(j\gtrsim\sqrt T\), Taylor at the leaf gives a uniform bound \(C\|f''\|_\infty 2^{-2j}\) if X lies there. Its contribution is exponentially small in \(\sqrt T\). All costs sum to at most T for a fixed small c and the assigned fractions on regular pieces. This proves the asserted upper bound, including a moment strictly above one.

This theorem concerns the best true visit. A procedure asked to identify a single final recommendation from noisy data would need a different last step.

