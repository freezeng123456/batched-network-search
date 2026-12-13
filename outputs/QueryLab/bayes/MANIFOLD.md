# Visiting a short list on an unknown manifold

## Claim

Let \(M\subset\mathbb R^D\) be any fixed smooth compact embedded manifold without boundary of dimension \(m\ge1\). Assume a real centered Gaussian process with Cameron–Martin space equal to \(H^{\nu+m/2}(M)\) with equivalent norms, for fixed **finite** \(\nu>2\). Use the full intrinsic Matérn spectrum, including constants. The inverse weights in [Kim, Sanz-Alonso and Yang, Eq. (2.13)](https://arxiv.org/pdf/2210.10962#page=7) are comparable to \((1+\lambda_i)^{\nu+m/2}\). The restricted extrinsic Matérn law has the stated norm by [Rosa et al., Proposition 27](https://arxiv.org/pdf/2309.10918#page=24). Length parameters are fixed and positive. Use the continuous version. Only the cloud, m and \(\nu\) are required for the policy in the cloud setting. The manifold, coordinates in an atlas, covariance matrix, length parameters and density are unnecessary. N iid points independent of the objective have density bounded above and below by positive constants uniform in N relative to volume, with \(N\ge T\). Each query returns the value plus a fresh independent standard Gaussian. A fixed strictly positive noise standard deviation changes only constants.

After T evaluations, score the best true value in a reported list of at most \(1\le L\le T\) **visited** sites. Against the best site on the cloud, allow arbitrary sequences \(N,T,L\) as above, with \(T\to\infty\). Use
\[
 h=T^{-1/(2\nu)},\quad b=h^{\nu-1},\quad
 r=b L^{-1/m},\quad N_*(L)=r^{-m}=L T^{m(\nu-1)/(2\nu)} .
\]
Then

1. When \(N/N_*(L)\to0\), one policy includes a best cloud site in the list with probability tending to one. This includes bounded L when the regime is nonempty.
2. When \(N/N_*(L)\to\infty\), every policy's probability of including a best site tends to zero. The optimal fixed quantile of the gap has order \(r^2\).
3. With queries confined to the cloud and comparison to the continuum, the optimal fixed quantile is of order \(r^2+N^{-2/m}\) for **all** N. With continuum access on a given manifold it is of order \(r^2\).

A fixed quantile means a fixed success probability strictly between zero and one, with constants allowed to depend on this probability. The converse even permits listing unvisited sites in the action space. Probability includes the random function, cloud, observation noise and private randomization. This proof does not transfer a quantile into an expectation. The \(L=T\) case gives the score of [Kim, Sanz-Alonso and Yang, Eq. (2.3)](https://arxiv.org/pdf/2210.10962#page=4). Their spectral parameter is \(s=\nu+m/2\). This policy differs from their graph-UCB algorithm. This is an extension created after the matched torus study (archived path `README.md`).

## 1. Path properties from the stated hypothesis

In a fixed family of smooth charts with compact inner boxes covering M, evaluation and derivatives through order two are bounded linear functionals on the Cameron–Martin space. Hessian evaluations a distance t apart differ in dual norm by \(O(t^\alpha)\) for any \(0<\alpha<\min(1,\nu-2)\), by local Sobolev embedding. A linear functional obtained by differentiating evaluations has Gaussian variance equal to its squared dual norm. Indeed the corresponding difference quotients converge in dual norm, hence in Gaussian mean square. Gaussian moments of arbitrarily high order and the continuity theorem for random fields give continuous versions of these derivatives. Integrate the continuous versions along coordinate segments, using the fundamental theorem in mean square first on countably many rational segments and then continuity. Thus there is a \(C^2\) version. These arguments use the RKHS to compute variance, without placing a sample path in its ball.

The maximizer \(x_*\) is almost surely unique with negative definite Hessian. Here are direct checks to avoid extra conditions on a theorem about random fields. At a fixed point the joint Gaussian of gradient and distinct Hessian entries has nonsingular covariance by prescribing the jets with smooth cutoff polynomials in the RKHS. The joint density is uniformly bounded on compact chart boxes. Likewise for two points separated by a fixed positive distance, the two gradients and the difference of values have uniformly bounded joint density, by disjoint supported smooth functions and compactness. Restrict temporarily to paths with all \(C^2\) norms bounded by A. A critical point with singular Hessian forces a point of a deterministic t-grid to have gradient \(O_A(t)\) and bounded Hessian within \(\epsilon\) of the singular set, except on an event of vanishing probability by continuity of the Hessian. A union over \(O(t^{-m})\) grid points costs \(O_A(1)\) times the volume of this bounded \(\epsilon\)-neighborhood, tending to zero since the determinant polynomial has a null zero set. Two separated critical points of equal value would cost \(O_A(t^{2m+2})\) per grid pair, using \(O_A(t)\) gradients and \(O_A(t^2)\) value difference. Take \(t\downarrow0\), then \(\epsilon\downarrow0\), exhaust the separation distances and the bounds A. On a compact boundaryless manifold a global maximizer is critical. These facts imply finite random \(C\) and positive random c such that
\[
 c\|y-x_*\|^2\le f(x_*)-f(y)\le C\|y-x_*\|^2,\qquad y\in M.             \tag{1}
\]
Use Taylor expansion locally and compactness elsewhere. Ambient distances are used throughout. On the cloud set \(R=N^{-1/m}\). The closest site to \(x_*\) is \(O_p(R)\) away by independence and small ball volume. Every best cloud site \(x_N\) is also \(O_p(R)\) away by (1). For continuum access set \(R=0\).

## 2. A converse after all observations

Condition on the entire transcript, the independent design and all learner coins, including coins used for listing. The sequential Gaussian likelihood at a realized history is the product for its realized query points. Hence the posterior is the ordinary regression posterior for those locations. At any x in a compact inner chart and any unit coordinate direction v, write \(D_v\) for the directional derivative. Its posterior variance satisfies
\[
 \mathrm{Var}(D_v f(x)\mid\mathrm{data})\ \ge\
 \frac{|D_v g(x)|^2}{\|g\|_{\mathcal H}^2+\sum_{i\le T} g(X_i)^2}
 \quad(g\in\mathcal H,\ g\ne0).
\]
Indeed the prediction error variance is the minimum over a of the squared dual norm of \(D_v-\sum_i a_i\delta_{X_i}\) plus \(\|a\|^2\). Pair with \((g,(g(X_i))_i)\) and use Cauchy–Schwarz. This deterministic inequality applies simultaneously at all locations including the reported ones. Evaluating the posterior at random transcript-measurable locations is justified by its continuous derivative version or approximation by countable dense locations.

Take a smooth local bump linear with slope \(h^{\nu-1}v\) near x, cut off at distance h and height \(O(h^\nu)\). Its Sobolev norm is \(O(1)\) by rescaling, uniformly over the inner charts. Also \(T h^{2\nu}=1\). The gradient covariance dominates \(c_0 b^2 I\), irrespective of repeat visits. Its density is at most \(C_0 b^{-m}\). On the event of bounded \(C^2\) norm A, a reported site within \(\epsilon r\) of \(x_*\) must have gradient at most \(C_A\epsilon r\) in an appropriate chart. Use this as an implication before taking probabilities. We do not condition the Gaussian law on this path event. A union over L gives
\[
 \Pr\{\text{some listed site within }\epsilon r\text{ of }x_*\}
 \le \Pr(\|f\|_{C^2}>A)+C'_A L(\epsilon r/b)^m
 =\Pr(\|f\|_{C^2}>A)+C'_A\epsilon^m .                               \tag{2}
\]
Together with (1), truncating c away from zero, this proves the continuum lower quantile bound. A cloud adds the independent obstruction that the probability of *any* site within \(\epsilon R\) of \(x_*\) is \(O(\epsilon^m)\). For the dense cloud \(R=o(r)\), replacing the continuum benchmark costs \(O_p(R^2)=o_p(r^2)\). In this regime every best cloud site is \(o_p(r)\) from \(x_*\), so (2) also forces exact recovery probability to vanish.

## 3. A local polynomial error estimate at the random maximum

Let \(p=\lfloor\nu\rfloor\), including when \(\nu\) is an integer. In any of finitely many fixed charts take deterministic boxes of side comparable to \(a\downarrow0\), with bounded enlargements inside the chart. Use normalized coordinates u on such an enlarged box. For a deterministic box let I interpolate on a fixed unisolvent stencil for degree p on that box. Then for each \(j=0,1,2\),
\[
 \sup_{\|g\|_{\mathcal H}\le1}
 \|D_u^j(g-Ig)\|_\infty\lesssim a^\nu .                               \tag{3}
\]
To see this, cut off in an enlarged original chart, extend to Euclidean space, and use the \(H^{m/2+\nu}\) Fourier norm. Above \(1/a\), order j derivatives in normalized coordinates are bounded by a constant times \(a^j(\int_{1/a}^\infty t^{2j-2\nu-1}dt)^{1/2}=O(a^\nu)\) because \(j<\nu\). Below \(1/a\), the normalized derivative of order \(p+1>\nu\) has the same bound by integrating the corresponding power up to \(1/a\), treating frequencies below one separately. Taylor expansion through degree p controls the low-frequency error through order two. Interpolation reproduces that polynomial and is bounded from the stencil values to normalized \(C^2\). The strict inequalities remove endpoint logarithms even at integer smoothness.

Apply (3) as a **variance** bound. The normalized Gaussian residual \(a^{-\nu}(f-If)\) and its first derivatives have uniformly bounded variance and Lipschitz canonical metric. For increments integrate the next derivative in (3). These estimates remain valid for the centered conditional process given the gradient at the deterministic center z of the box, since conditioning reduces the variance of every linear functional. Its conditional mean and the first derivatives of that mean are bounded by \(C\|\nabla f(z)\|\), by regression and uniform nonsingularity. The conditional expected normalized \(C^1\) norm is bounded by \(C(1+\|\nabla f(z)\|)\). For example, on dyadic grids the expected largest centered parent-to-child increment at depth j is \(O(2^{-j}\sqrt{1+j})\) by Gaussian tails and the \(O(2^{mj})\) edges. Sum and use continuity.

Cover each compact inner chart by \(O(a^{-m})\) deterministic boxes, enlarged by any fixed sufficient factor. If \(x_*\) is in the box and the path norm is at most A, then \(\|\nabla f(z)\|\le C_A a\). The latter has probability \(O_A(a^m)\) by bounded density. Conditioning on this gradient, Markov's inequality bounds the probability of normalized \(C^1\) error greater than K together with that small gradient by \(C_A a^m/K\). Sum over all boxes and then let A and K grow. Thus **on the fixed-factor neighborhood of the random maximizer**, in any valid chart from the finite collection, some polynomial of degree p approximates f with normalized \(C^1\) error \(O_p(a^\nu)\). The proof charges only boxes that could contain the maximizer. A global maximum of all interpolation errors would introduce unnecessary logarithms.

## 4. Locating the maximum with no supplied chart

The following policy uses only a bounded number of local polynomial pivots in its expensive stage. For inequalities below all fixed multiplicative constants may depend on geometry. No such constants enter the queries.

**Coarse location.** Set
\[
 a=\max(h,T^\eta R),\quad
 \eta=\frac{\nu-2}{2m(\nu-1)},\qquad u=a/\log T .
\]
Then \(a\to0,\ R/u\to0,\ T^{-1/2}\le a^\nu\) and
\[
 a^{\nu-1}\le b+o(R)
\]
where for continuum access \(a=h\). For the latter inequality divide \((T^\eta R)^{\nu-1}\) by R and use \(N\ge T\).

On the cloud take a maximal separated net of mesh q at each dyadic scale from 1 down to the first scale at most u, starting at all sites and refining inside the previous surviving subset. Specifically, at each round form a maximal q-separated subset of the active sites, giving a cover of that active set by q-balls. Use \(\lceil q^{-4}(\log T)^2\rceil\) fresh readings per representative and retain all previously active points covered by any representative whose average is within \(q^2\log T\) of the largest average at this scale. At the final scale take the highest-scoring representative as \(x_0\). Cap the pilot at \(T/8\) queries and fall back to arbitrary choices if this would be exceeded. The analogous continuum procedure uses the active compact set and finite covers, or a predetermined arbitrarily fine initial net as detailed below.

Before the cap at most T empirical averages can be made. A conditional Gaussian tail bound makes every error at most \(q^2\) with probability tending to one. On any event of arbitrarily high probability where the constants in (1) and their reciprocals are bounded, and \(\|x_N-x_*\|\le C_1 R\), a representative covering \(x_N\) loses \(O(q^2)\) against \(f(x_*)\), since \(R=o(u)\). It survives at each step for large T. Every active site after the step lies within \(O(q\sqrt{\log T})\) of \(x_*\) by (1). The next mesh is q/2, so ambient packing bounds its representative count by \(O((1+\log T)^{D/2})\). The first mesh has a fixed bound by compactness. Even if the last pilot stage is interrupted, its number of required representatives obeys this bound by the previous stage. The total cost is \(O(h^{-4}(\log T)^{7+D/2})=o(T)\) because \(\nu>2\). Thus the cap is reached with probability tending to zero. The final highest-scoring representative satisfies \(\|x_0-x_*\|=O_p(u)=o_p(a)\).

**Selecting coordinates.** Take all sites within distance a of \(x_0\). For each projection onto m ambient coordinates compute the largest absolute determinant of m projected displacement vectors from \(x_0\), normalized by a, over choices of sites from this neighborhood. Use the projection with largest determinant, breaking ties deterministically. Failed rank checks can trigger arbitrary fallback. No cost in queries is needed for this selection.

With probability tending to one these sites fill, to mesh \(o(a)\), a manifold ball of radius \(a/2\) about \(x_*\). Indeed conditional on \(x_*\), for each fixed small \(\zeta>0\) cover that ball with \(O(\zeta^{-m})\) balls of radii comparable to \(\zeta a\), using only an inner enlargement of radius \(3a/4\). The chance any ball is empty is bounded by \(C\zeta^{-m}\exp(-c N(\zeta a)^m)\to0\) since \(Na^m\ge T^{m\eta}\). The entire enlargement lies in the selected neighborhood with probability tending to one. This argument never conditions on \(x_0\) to obtain an iid cloud.

In the limit of vanishing a, the normalized displacement vectors are within \(O(a)\) of the tangent plane at \(x_*\) on \(\|x_0-x_*\|\le a/4\). By Cauchy–Binet some coordinate minor of an orthonormal tangent frame has absolute determinant at least \({D\choose m}^{-1/2}\). Points near fixed small multiples of the frame directions are available in the cloud. Thus the winning determinant is bounded below by a fixed positive constant with probability tending to one. Conversely every normalized vector has bounded norm, so the winning coordinate projection restricted to the tangent plane has smallest singular value bounded below by a positive constant. Compactness of the set of such point/projection pairs and the inverse function theorem give a **finite** family of graph boxes with uniform derivative bounds, positive inner margins and fixed projected neighborhoods covering all such pairs. In particular for the winning projection the entire a-neighborhood lies in one of these charts for large T, and the projected sites fill a normalized ball of fixed positive radius about the projected \(x_*\). Use §3 for this fixed collection, with enlarged boxes containing that neighborhood.

**Fresh fit.** In the chosen projection use normalized coordinates about \(x_0\), dividing by a. Choose a largest absolute determinant square row submatrix of the monomial evaluations through degree p and let \(P={m+p\choose m}\) be its size. This matrix has bounded inverse with probability tending to one. A small ball of fixed normalized radius contains a translated and scaled unisolvent stencil of fixed degree, and the local coverage above approximates each stencil point. Determinant continuity bounds a candidate determinant below. All entries are bounded, giving the inverse bound for the maximizing matrix. Take \(\lfloor T/(4P)\rfloor\) fresh independent readings at each selected site. Fit the polynomial \(\widehat f\) through their averages. The conditional noise vector has norm \(O_p(T^{-1/2})\) and the polynomial of §3 incurs \(O_p(a^\nu)\) error at these sites. Bounded interpolation inverse and the normalized derivative estimate give on the enlarged local projected box
\[
 \sup\|\nabla (\widehat f-f)\|=O_p(a^{\nu-1})                         \tag{4}
\]
in **unscaled** chart coordinates. This bound uses a fixed-factor box, and all chart and degree constants are independent of T. The pilot data were used to select the fit, then discarded.

Take y to be a maximizer of \(\widehat f\) on the sites in the a-neighborhood. With probability tending to one \(x_N\) lies there. By comparing fitted values, applying (4) along the projected segment and using (1),
\[
 c\|y-x_*\|^2\le O_p(R^2)+O_p(a^{\nu-1})(\|y-x_*\|+\|x_N-x_*\|).
\]
Consequently \(\|y-x_*\|=O_p(b+R)\). When \(b=o(R)\) this same comparison gives \(f(x_N)-f(y)=o_p(R^2)\). No knowledge of the chart map is used by the policy.

## 5. Turning the location estimate into a list

Always query and include y. Spend at most \(\lfloor L/4\rfloor\) further visits on its nearest other cloud sites, and use at most \(\lfloor L/4\rfloor\) on the following covering rule. For \(L\ge4\) the list fits, and for \(L<4\) use y alone. For sufficiently large T the pilot cap \(T/8\), fit cost \(T/4\), and all visits fit the query budget. Replace duplicate visits by repeats, extra sites or unused slots as appropriate. A list can contain fewer than L distinct points.

For \(j=0,1,\ldots\) allocate \(\lfloor (L/4)2^{-j-1}\rfloor\) positions to the sites within \(2^j(b+R)\) of y. Skip zero allocations. Use farthest-first traversal in ambient distance on this finite set, stopping at exhaustion. For a fixed j, on \(\|y-x_*\|\le 2^{j-1}(b+R)\), the local manifold is a uniformly Lipschitz graph for large T. A maximal packing at spacing e in that ball has at most \(C(1+2^j(b+R)/e)^m\) points by the graph property. The greedy covering radius after k choices is thus at most \(C 2^j (b+R)k^{-1/m}\), by including a farthest extra point in the packing, with the radius bound trivial for bounded k. For any desired fixed probability, choose a fixed j large enough that the ball contains \(x_N\) as well. If L is large relative to this fixed j, the corresponding allocation is a fixed positive fraction of L and some visit is within \(O_p((b+R)L^{-1/m}+R)\) of \(x_*\). For L below that fixed cutoff y alone suffices with a changed constant. Equivalently the closest distance is \(O_p(r+R)\) uniformly along all sequences. Apply (1) to obtain the stated upper quantiles.

For exact sparse recovery suppose \(N b^m/L\to0\). If \(L\to\infty\), then \(N(b+R)^m/L\to0\). All sites as close to y as a best site lie in a ball of \(O_p(b+R)\) about \(x_*\). For each fixed radius multiplier its count is \(o_p(L)\) by independence of \(x_*\) and the cloud, the upper density bound, and Markov. The nearest-site allocation therefore includes \(x_N\) with probability tending to one.

For bounded L the same assumption implies \(b=o(R)\). The pilot and fit then give \(f(x_N)-f(y)=o_p(R^2)\). To turn this into exact recovery, condition on any fixed regular path with the properties of §1. With arbitrarily high probability two or more cloud points lie within \(A R\) of \(x_*\) for a large fixed A. By (1) the best two sites must then be within \(A'R\) for a finite path-dependent \(A'\). In a chart there, the radial derivative of the drop along each unit direction is bounded below by a positive path-dependent multiple of the radial coordinate, by the negative definite Hessian. Any interval of values of width \(\epsilon R^2\) intersects a ray in radii of total length \(O_f(\sqrt{\epsilon} R)\) since the difference of squared radii controls the change. Integrating in polar coordinates bounds its mass inside this ball by \(O_{f,A'}(\sqrt\epsilon R^m)\). For a given ordered pair require the first to be in the ball and the second to be in the ball with value within \(\epsilon R^2\) of the first. The probability is \(O_{f,A'}(\sqrt\epsilon R^{2m})\). A union over \(N(N-1)\) pairs, then \(\epsilon\downarrow0\) and exhaustion of the path events, shows the top-two gap divided by \(R^2\) stays away from zero in probability. Hence y itself wins with probability tending to one. Subsequence extraction combines the bounded and growing L cases.

**Continuum implementation.** With the manifold supplied use a deterministic finite net of mesh \(T^{-A}\) with \(A>2+1/m\), as a virtual cloud. This mesh is \(o(r)\) and \(o(u)\). Every use of cloud coverage in the upper quantile argument then holds deterministically with R replaced by the mesh. No random sampling or enumeration of the full continuum is needed. The continuum theorem concerns query cost alone.

## Boundaries of the argument

The strict \(\nu>2\) gives both a sublinear pilot and a bounded second derivative for the path. At two neither follows this way. Smoothness, dimension and all geometry are fixed as the horizon grows. The argument uses iid sites with a density bounded below in addition to the upper density bound, and fresh Gaussian readings. It gives no uniform guarantee over arbitrary clouds. In particular the power gain over the deterministic RKHS model relies on a typical nondegenerate maximum. The fixed-probability results do not provide integrability bounds for inverse random curvature.
