# Independent check of the metric graph rate

## Working brief

**Question.** Does the [batch rate](GRAPH.md) survive at a leaf when the recursion saturates?

**Scope.** Use a continuous centered Gaussian draw on a fixed finite graph with at least one edge, all vertices incident to edges, positive edge lengths, the stated Kirchhoff covariance, \(2<\nu<3\), independent unit Gaussian errors, and best true visit as score.

**Verdict.** I found no rate counterexample. The change of law works on the latent field and potential observations, and a comparison on larger scales supplies the strictly positive power missing at saturation. The marginal critical point count alone would give zero power there. The mean and a moment above one survive uniformly in the number of batches for fixed graph and smoothness. The two-batch rule can achieve every moment below two. A prescribed regular first grid on every edge still allows a moment above one.

**Limit.** These are orders. An exact graph coefficient would require optimizing a spatially varying design and accounting for endpoint atoms. The shared regular first grid is an insurance rule for such a comparison.

## 1. Lower bound and scope of the model

Write
\[
 \alpha=\nu-2,\quad b=\nu-1,\quad \theta=b/(2\nu+1),\quad
 a_*=b/(2\nu),\quad a=a_{R-1},\quad \gamma=2+2a .
\]
The uncapped recursion sums to \(b(1-\theta^j)/(\nu+2)\), so the first capped fitting index is
\[
 j_*=\left\lceil\log((\nu-2)/(2\nu))/\log\theta\right\rceil .
\]
Equality counts as capped. The limit exponent is \(3-1/\nu\). No uniform bound as \(\nu\downarrow2\) follows.

Use a strict quadratic peak supported on the interior of one edge and a compact target interval strictly inside that edge. Such a smooth bump belongs to all integer Laplacian domains. The [graph estimates](graph_jets.md) give uniform convergence of its spectral projections through two derivatives, by Cauchy–Schwarz and the summable derivative variance tails. A small ball around this bump has positive mass. It forces an interior maximizer and fixed quadratic loss separation. Fix the maximum test radius below the distance from the target to either endpoint. Then the intersection of a ball about any visit with the target has length at most twice the radius, even on a loop.

Conditional on the seed and the complete past transcript, the realized likelihood is the product of the Gaussian observation densities at those realized locations. The [posterior argument](../compact_lower.md) applies with an interior slope bump of height \(O(h)\) and Hilbert norm \(O(h^{-b})\). It gives posterior slope variance at least \(c h^{2b}/(1+n_j(x,h)h^{2\nu})\). The high-count set for batch \(j\) is measurable before any reading in batch \(j\). Until saturation its length is at most \(C A_j^{-1} T^{-a_{j-1}}\) for count threshold \(A_jT^{2\nu a_j/b}\). The previous posterior density bound \(C_{j-1}T^{a_{j-1}}\) for the maximizer **restricted to the peak event** pays for that set. At saturation take \(h=cT^{-1/(2\nu)}\) after the entire transcript and use \(n\le T\), even with sequential feedback. The union of visit neighborhoods of radius \(c'T^{-1-a}\) has target length at most \(2c'T^{-a}\). These bounds give fixed positive probability of loss at least \(c''T^{-\gamma}\). Thus every upper moment order proved below has a matching lower order. Uniformity in rounds follows by taking the minimum over the finite uncapped indices and the single capped argument.

**Version caveat.** If the field is specified only by its finite-dimensional laws, draw an independent arclength-uniform site \(U\) and replace just \(f(U)\) by \(1+\sup f\). The jointly measurable modified field has the same Gaussian finite-dimensional laws and covariance operator. Couple any finite adaptive policy to the original field using the same errors and seed. Its original list misses \(U\) almost surely, so both transcripts agree and the modified loss is at least one. The continuous version used in graph_jets rules this out. An arclength covariance operator also leaves arbitrary isolated vertex values unspecified.

[Bolin, Simas and Wallin, Proposition 11](https://arxiv.org/pdf/2205.06163#page=22) give the vertex derivative conditions. [Li, Sanz-Alonso and Yang, §2.4](https://arxiv.org/pdf/2510.27643#page=7) use the best true visit but assume a norm-bounded RKHS objective. For the present draw the squared RKHS norm would be the sum of infinitely many independent squared standard normals, infinite almost surely. That theorem does not supply this lower or upper rate.

## 2. Interval rule with variable noise

Let \(M\) be the visit budget, \(\sigma\ge1\) the noise standard deviation, \(n_0=M/\sigma^2\) and \(E\) the event of a stationary interval winner. For the three local assumptions of GRAPH, the [circle construction](CIRCLE.md) extends with
\[
 \|\mathbf1_E D'\|_p\le C_p M^{-2}(1\vee n_0)^{-2a},
 \qquad 1\le p<p_c:=2/(1+2a).
 \tag{A}
\]
One can choose a stationary winner on \(E\) by taking the first point in that closed set. An endpoint with a nondegenerate slope is stationary with probability zero. Use a regular grid alone when \(n_0\) is bounded. In the other case the following checks are important.

* For copy \(W=2^{k-1}\), use \(A=k^2\), \(n=\lfloor c n_0/(Wk^6)\rfloor\), \(K=\lfloor c M/k^8\rfloor\). With \(s_j\asymp n^{-a_j/b}\), later fits cost at most \(C\sigma^2 WA(1+s_{j-1}^b/s_j)s_j^{-2\nu}\le C'\sigma^2 WA n\). The two terms are exactly the cap and the recursion. The first fit costs \(O(\sigma^2 n)\). Ceilings change only constants. Copies above a fixed large minimum \(n\) have \(K\asymp c M/k^8\) because \(W/k^2\) is bounded below. Summing fitting and placement costs uses \(\sum k^{-4}\) and \(\sum k^{-3}\), respectively.
* Preassign noise for each deterministic potential fit. Stable quadratic interpolation removes the common offset and gives root mean square slope and curvature errors \(O(s^b),O(s^\alpha)\). For the [small-gradient count](../UPPER.md), the conditional standard deviation of a slope given one other at distance \(d\) is at least \(cd\). At short distance divide the difference by \(d\) and use its \(O(d^\alpha)\) approximation to the curvature in root mean square, then project off the other slope. At longer distance use the prediction assumption. The conditional curvature density is bounded. The annulus bound and regression transfer to estimated slopes therefore give fitting overflow \(O_q(W^{-q})\), \(q<2\). Bounding the union over near-stationary deterministic centers costs \(O(A e^{-cA^2})\) for ancestry and final fit error. This argument does not condition on retention or on winning.
* The [interval count](curve_count.md) uses sites separated by at least \(s\) within one color. Order from the left. Consecutive gaps \(d_i\) give joint-density cost proportional to \(\prod d_i^{-b}\). Conditional secant errors give back \((\min d_i)^\alpha\prod d_i^\alpha\) as an upper bound for the product of gap factors. The integral of \((\min d)^\alpha\prod dd_i/d_i\) is \((l-1)!/\alpha^{l-1}\) at order \(l\). With sorting, determinant comparison and Gaussian moments this gives \(\|N\|_l\le C A l^3\). The cap \(Bk^5\) thus fails with probability at most \(2^{-4k}\).
* On success the stationary winner has curvature magnitude \(L\) and the local loss is \(O(A^2 s_m^{2b}/(K^2 L))\), \(m=R-1\). Counting all stationary points via a slope mollifier and Jacobian \(|H|\) gives \(E[\mathbf1_E L^{-u}]\le C_u\) for \(u<2\), uniformly by the jet bounds. For the first successful copy \(W_0\) or first unused value on total failure, \(P(W_0>W)\le C_q W^{-q}\). The regular grid covers total failure because then \(n_0\lesssim W_0(1+\log W_0)^6\). The only polynomial random weight besides the curvature is \(W_0^{2a}\). Hölder with slack for logarithms requires \(p(1/2+2a/2)<1\), exactly (A). This applies without independence of any of the success events.

## 3. Shell tilt and adaptivity

For \(x=ry\), \(1\le y\le2\), let \(B=f''(0)\), \(U=r^{-\alpha}B\) and \(G_r=r^{1-\nu}f'(ry)\). Project off \(B\) to obtain \(G_r=Z_r+c_r U\), \(c_r(y)=y+O(r^\alpha)\), \(c'_r(y)=1+O(r^\alpha)\). The projection residual and its derivative have bounded variances because \(f'(x)-xB\) and \(f''(x)-B\) have root mean square sizes \(O(x^{1+\alpha})\) and \(O(x^\alpha)\). Their derivative increments meet the local bound after normalization. For the residual jet use smooth interior bumps of height \(r^\nu\) and width proportional to \(r\), prescribing either derivative in normalized units. They annihilate \(B\) and have bounded norm. At nearest separation \(d\) use height \(r^\nu d\) and width \(rd/3\) to prescribe a unit normalized slope with norm \(O(d^{-b})\). Consequently all three interval assumptions hold after replacing \(U\) by an independent \(N(0,S^2)\) for fixed \(S\).

Make that replacement on the product space of the scalar, **the entire field residual after projection**, policy seed and independent potential errors. The projected remainder is independent of the scalar. The adaptive transcript is a measurable function on this space, so the likelihood ratio has no factors from the choice of queries. For the shell-only rule even the unknown offset \(r^{-\nu}f(0)\) cancels. With \(v=\operatorname{Var}B\),
\[
 \frac{dP}{dQ}=\frac{S r^\alpha}{\sqrt v}
 \exp\!\left[\tfrac12 U^2(S^{-2}-r^{2\alpha}/v)\right].
\]
On \(E_r\), \(|U|\le C\sup|Z_r|\). The latter has uniform sub-Gaussian tails independent of \(S\), by the derivative bound and Gaussian chaining. Choose \(p<p'<p_c\) and then \(S\) large enough for the exponential on \(E_r\) to have bounded \(L^{p'/(p'-p)}(Q)\) norm. The constants of (A) can now depend on that fixed \(S\). This order of choices avoids circularity. Applying (A) under \(Q\) gives
\[
 E_P[\mathbf1_{E_r}(D'_r)^p]\le
 C r^\alpha [M^{-2}(1\vee Mr^{2\nu})^{-2a}]^p .
 \tag{B}
\]
Using a different auxiliary law in each shell is legitimate because the sum will be taken under \(P\).

## 4. Persistence and the endpoint of the recursion

Let \(D_x=f'(x)/x\) and \(V_t=t^{-\nu}(f(t)-f(0)-t^2B/2)\). At a leaf every eigenfunction restricts to \(c_i\cos(k_i t)\), with bounded \(c_i\). For \(w_i=k_i^4(1+k_i^2)^{-\nu-1/2}\), Neumann bracketing and dyadic summation give \(\sum w_i\min((k_i u)^2,1)\lesssim u^{2\alpha}\). The coefficient of \(V_t\) against \(\sqrt{w_i}c_i Z_i\) is \(t^{-\alpha}[1/2-(1-\cos(k_i t))/(k_i t)^2]\). Keeping the smaller-scale factor and bounding the other one gives
\[
 |\operatorname{Cov}(V_u,V_t)|\lesssim(u/t)^\alpha\quad(u\le t),\qquad
 |\operatorname{Cov}(V_t,D_x)|\lesssim t^\alpha.
\]
An interior height bump of size \(t^\nu\) gives \(\|V_t\|_2\gtrsim1\). A cutoff quadratic at zero gives \(\|B\|_2>0\), so \(\|D_x\|_2\asymp1\). Both \(D_x-B\) and \(f''(x)-D_x\) have root mean square size \(O(x^\alpha)\). These checks require no lower bound on the frequency weights of one edge.

Given \(D_x=0\), the normalized contrasts \(t^{-\nu}(f(t)-f(x))\) have the joint law of
\[
 P_{D_x}^{\perp}\left[V_t-(x/t)^\nu V_x+
              (t^2-x^2)(B-D_x)/(2t^\nu)\right].
\]
Their distance in root mean square from \(V_t\) in this coupling is \(O(t^\alpha+(x/t)^\alpha)=O(x^{\alpha/4})\) for \(x^{3/4}\le t\le x^{1/4}\). Choose geometric spacing \(A>1\) on this range with \(N=1+\lfloor\log(1/x)/(2\log A)\rfloor\) sites. After standardization the off-diagonal absolute row sums are at most \(2C/(A^\alpha-1)+CNx^{\alpha/4}\). Fix \(A\) large then \(x\) small. Making the sum at most \(1/4\) bounds the joint density by \((5/3)^{N/2}\) times the independent variance-\(5/4\) Gaussian density. Hence all contrasts are nonpositive with probability at most \(q^N\le x^\beta\), where \(q=\sqrt{5/3}/2\) and \(\beta=\log(1/q)/(2\log A)>0\). This checks the [persistence argument](leaf_persistence.md) on an arbitrary graph.

The [height-marked integral](graph_jets.md) with weight \(|f''(x)|\) counts each stationary global winner once. At fixed \(r>0\) one can first take the mollifier limit on \([r,2r]\). The density and conditional moments are bounded there and the finite Gaussian comparison event has null boundary. Simplicity of the zeros follows by a mesh argument with the curvature modulus of continuity. Given \(D_x=0\), the conditional \(L^u\) norm of \(f''(x)\) is \(O_u(x^\alpha)\) for every finite \(u>1\), by subtracting \(D_x\). Hölder against the comparison event and the derivative density \(O(1/x)\) yield
\[
 P(X\in[r,2r])\le C_u\int_r^{2r}x^{\alpha-1+\beta(1-1/u)}\,dx
 \le C_\eta r^{\alpha+\eta},\qquad 0<\eta<\beta .
 \tag{C}
\]
The original \(\eta=\beta/2\) suffices. This uses comparisons only along the same edge.

For \(M=\lfloor cT/(1+j)^2\rfloor\ge1\), the floor loses at most a factor of two. Combine (B) on the stationary event with (C) on the winning event, remembering the physical factor \(r^\nu\). For \(1\le z<p<p_c\),
\[
 E[D^z\mathbf1_{X\in[r,2r]}]\le
 C T^{-\gamma z}(1+j)^{2\gamma z}
 r^{\alpha+z(\nu-4\nu a)+\eta(1-z/p)} .
 \tag{D}
\]
Without (C), the exponent at \(z=1\) is \(2b-4\nu a\), strictly positive before saturation and zero at saturation. At the cap the full exponent is \(\eta(1-z/p)-\alpha(z-1)\). Thus a sufficient range at every batch count, with \(p_*=2/(1+2a_*)\), is
\[
 1\le z<\frac{\alpha+\beta}{\alpha+\beta/p_*}.
\]
Choose \(p\) close to \(p_*\) and \(\eta\) close to \(\beta\) within their open ranges. This yields constants uniform in the number of rounds by truncation at \(j_*+1\). At each earlier count the larger range given by positivity in (D) also works. On graphs without leaves the entire interval range \(z<p_c\) works. Inactive shells have \(j\gtrsim\sqrt T\), so a visit at the leaf and the Taylor bound \(C\|f''\|_\infty 2^{-2j}\) make the sum there negligible. The fixed cut points and vertices cost finitely many visits. One batch alone allows all finite moments by a full grid and including those points.

## 5. Two stronger two-batch conclusions

For one fitting batch let \(n\) denote the effective number of first readings and \(M\) the second budget. Suppose \(n\le C M\), and for \(n\) above a fixed minimum there is one deterministic fit on each cell of width \(s\asymp n^{-1/(2\nu+1)}\) with the same two root mean square error bounds. These hypotheses give
\[
 \|\mathbf1_E D'\|_p\le C_p M^{-2}(1\vee n)^{-2\theta},
 \qquad 1\le p<2 .
 \tag{E}
\]
Indeed share the fits for all \(k\) and vary only the placement threshold \(Ck^2s^b\), count cap \(Bk^5\), and per-interval placement count \(K_k=\lfloor c M/k^8\rfloor\). Reserve a fixed fraction of \(M\) for a grid. The placement expenditure is at most \(BcM\sum k^{-3}\). There is no fitting overflow. The first successful index has tail \(O(e^{-c'k})\) up to the first unused index by the interval count and winner-fit bounds. On success use
\[
 D'\le C M^{-2} n^{-2\theta} k^{20}L^{-1}.
\]
On total failure the first unused index \(k_0\) satisfies \(M\lesssim k_0^8\), so the reserved grid's loss in these units is at most \(C k_0^{16\theta}\|H\|_\infty\). Hölder now needs only the curvature inverse moment below two. If \(n\) is bounded the grid alone proves (E). The same change of law as in (B) applies with any \(p<p'<2\).

**Freely allocated first visits.** Give each shell two comparable budgets \(M\asymp T/(1+j)^2\) up to floors, so \(n\asymp M r^{2\nu}\). Repeated-node fits or regular within-shell least squares suffice. Applying the tilt directly with (E), the shell exponent for a moment \(z<2\) is \(\alpha+z(\nu-4\nu\theta)\). At \(z=2\) this equals
\[
 \frac{-2\nu^2+7\nu-2}{2\nu+1}>0 \qquad (2<\nu<3).
\]
At \(z=0\) it equals \(\alpha>0\). Consequently the mean rate holds in **every fixed moment below two** without invoking persistence. The endpoint moment two is not established.

**Prescribed regular first visits.** Take a regular grid on every edge at spacing comparable to \(T^{-1}\) using a fixed fraction of \(T\). A fixed positive second fraction, however small, suffices for coverage and placement. Define \(n=T r^{2\nu+1}\) and \(M=\lfloor c T/(1+j)^2\rfloor\). Then \(n\le C M\) on active shells. If \(n\) is large, each normalized fitting cell contains \(\asymp Trs\asymp r^{-2\nu}s^{-2\nu}\) first grid points. The normalized polynomial Gram matrices are uniformly positive by a Riemann sum bound, including partial grid spacings at cell ends. Ordinary least squares thus gives root mean square noise \(O(s^\nu)\) in normalized coefficients and the same order Taylor remainder by bounded weights of total absolute size \(O(1)\). Derivatives cost \(s^{-1}\) and \(s^{-2}\), proving the fit hypotheses in (E). If \(n\) is small, even zero first sites pose no difficulty because the second grid alone suffices.

With this first design, (E), the tilt and (C) give the physical shell exponent
\[
 \alpha+z\{\nu-2(2\nu+1)\theta\}+\eta(1-z/p)
 =-\alpha(z-1)+\eta(1-z/p).
\]
This is positive for some \(z>1\), even with a prescribed first grid. Regular pieces use the same least squares argument. The second placements can therefore insure a primary policy that uses all the same first readings, without altering its first design. The proof requires neither independent streams of first readings nor extra feedback.

