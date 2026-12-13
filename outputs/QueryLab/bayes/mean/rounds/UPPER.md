# A fixed number of batches without logarithmic losses

Use the [compact model](compact_lower.md) with \(d\ge2,\ 2<\nu<3\). In R batches make T visits to a known unit flat torus. The covariance operator of f is \((I+\Delta)^{-\nu-d/2}\), the errors are independent standard Gaussian, and the score is the best true value visited. Write
\[
 a_0=0,\qquad \beta_j=\min\left\{\frac1{2\nu},\frac{1+d a_{j-1}}{2\nu+d}\right\},
 \quad a_j=(\nu-1)\beta_j,\quad \gamma=\frac2d+2a_{R-1}.
\]
Let \(D_T\) be the loss relative to the continuous maximum. We construct a single rule with
\[
 E D_T^{1+\delta}\le C T^{-(1+\delta)\gamma}
\]
for some \(\delta>0\) depending only on d and \(\nu\). In fact every fixed \(1\le p<2/\gamma\) admits a rule with \(\|D_T\|_p=O(T^{-\gamma})\). No optimal leading constant is asserted. It suffices to use rounds up to the first saturation since the recursion is then constant. Thus all constants can be made uniform in R for the mean.

**Idea.** A coarse quadratic fit predicts where the gradient can vanish. On a finer grid, check only the cells whose centers have a sufficiently small predicted gradient. The number retained has bounded moments below order two after normalization. Run several copies at geometrically decreasing resolutions in parallel. Give less work to the looser copies because a large error or overflow in the finer copies is correspondingly less likely. The copies do not require extra feedback rounds.

## 1. Counting small gradients at a fixed scale

Set \(g=\nabla f,\ H=D^2 f\). On a regular lattice of spacing h with \(\tau\ge h\), write \(N_\tau=\#\{z:|g(z)|\le\tau\}\). For each fixed \(1\le p<2\),
\[
 E N_\tau^p\le C_p(\tau/h)^{dp}. \tag{1}
\]
Lattices of centers of dyadic cubes are sufficient. Constants are unchanged by translation. The case of \(\tau\) bounded away from zero follows from the total number of sites. For small \(\tau\), the first moment follows from the bounded density at a single point.

Here are details for \(p>1\). The first two derivatives at one point have nonsingular joint Gaussian law on vector and symmetric matrix coordinates, by prescribing the jet with smooth test functions in the Cameron–Martin space. The gradients at two distinct sites have nonsingular joint law for the same reason. For sites distance r apart the conditional covariance of the second gradient given the first dominates \(c r^2 I\). Indeed the difference divided by r converges in mean square to H times a unit direction, uniformly in direction by the Hessian modulus. The conditional covariance of that limit given g has a strictly positive least eigenvalue uniformly over the unit sphere, using the jet law. Compactness covers the remaining distances. The Fourier series gives \(E\|H(x)-H(y)\|^2\le C r^{2(\nu-2)}\) by splitting at frequency \(1/r\), bounding each squared phase difference by \(C\min(1,|k|^2r^2)\). For any \(0<\alpha<\nu-2\) the \(C^\alpha\) norm of H has all finite moments by Gaussian increment bounds and dyadic chaining. These moments remain bounded conditional on \(g(z)=v,\ |v|\le1\) by Gaussian regression with a deterministic uniformly Hölder mean term.

Condition on \(|g(z)|\le\tau\). Count other acceptable sites in each annulus of distances r to \(2r\), \(r=\tau,2\tau,\ldots\), up to the diameter. In units of \((\tau/h)^d\) each count Y has conditional expectation at most a constant, by the two-gradient estimate and lattice counting. The inner ball needs only deterministic counting. A nonempty annulus at small r requires
\[
 \sigma_{\min}(H(z))\le 2\tau/r+C\|H\|_{C^\alpha}r^\alpha .
\]
The conditional probability of least absolute eigenvalue at most u is \(O(u)\). Condition on the trace-free part and on g. The remaining scalar shift has a Gaussian density of uniformly bounded height and must fall in d intervals of length \(2u\). Discard \(\|H\|_{C^\alpha}> r^{-\alpha/2}\) by Markov. Hence
\[
 E[Y^{p-1}\mid |g(z)|\le\tau]\le C_p(\tau/r+r^{\alpha/2})^{2-p}.
\]
Summing both geometric terms is uniform for \(p<2\). Subadditivity of the power \(p-1\) bounds the conditional normalized total to that power. Sum over z using \(N_\tau^p=\sum_z\mathbf1_{\{|g(z)|\le\tau\}}N_\tau^{p-1}\) to obtain (1).

**Estimated gradients.** The same bound holds for centered jointly Gaussian estimates \(\hat g(z)\) with \(E|\hat g(z)-g(z)|^2\le C\tau^2\) at each deterministic z. Count acceptances \(|\hat g|\le\tau\) separately according to \(|g|\le 2\tau\) or \(2^i\tau<|g|\le 2^{i+1}\tau\) for \(i\ge1\). The first class is covered by (1). In class i the conditional error given g has standard deviations at most \(C'\tau\), and its conditional mean is at most \(C'\tau |g|\) by regression. Taking \(\tau\) sufficiently small, the one-site conditional probability of acceptance there is at most \(C e^{-c4^i}\). Thus this class count has first moment at most \(C(2^i\tau/h)^d e^{-c4^i}\). Its \(L^q\) norm for \(p<q<2\) is at most \(C_q(2^i\tau/h)^d\) by domination by the true count. Interpolate the two bounds for the \(L^p\) norm and sum the convergent series. This argument uses no independence between sites.

## 2. A deterministic resource schedule

Assume \(R\ge2\). For \(R=1\) a regular T-point cover gives the claim directly by Taylor expansion. Take a small positive \(\epsilon\), an inflation parameter \(W=2^i,\ i\ge0\), and an effective size \(n\ge1\) for this copy. Work with a hierarchy of nested dyadic partitions. The fitting scales \(s_j\asymp n^{-\beta_j},\ 1\le j<R\), are followed by a final visiting scale \(s_R\asymp n^{-1/d-a_{R-1}}\). Round consistently to the next smaller dyadic side, allowing equal scales. An initial fixed rescaling keeps the cubes small. Use every level-j cube as a potential location for a quadratic fit. The final level has no fit.

* In batch 1 fit all cubes of side \(s_1\). A fit averages \(\lceil s_1^{-2\nu}\rceil\) independent readings per node of a fixed unisolvent pattern for all quadratics, in rescaled cube coordinates. Use the same type of fit with \(s_j\) in each later fitting batch. The number of nodes depends only on d.
* For \(2\le j\le R\), consider children of the previous fitted cubes at scale \(s_j\), including all intervening subdivisions at once. At a child center z use the previous cube's fitted gradient. Retain the child exactly when its norm is at most
\[
 \tau_j=C_0 W^\epsilon \max\{s_{j-1}^{\nu-1},s_j\}.
\]
If more than \(\lceil W(\tau_j/s_j)^d\rceil\) children pass, abandon this copy. Otherwise fit the retained cubes in batch j if \(j<R\), or visit their centers in batch R. The constants can include dimension-dependent factors. Schedules are chosen before the first observation.

The readings per fitting stage are bounded by a constant times
\[
 W^{1+d\epsilon}\{1+(s_{j-1}^{\nu-1}/s_j)^d\}s_j^{-2\nu}
 \le C W^{1+d\epsilon} n.
\]
The two terms correspond to the two constraints defining \(\beta_j\). At the first stage \(s_1^{-2\nu-d}=O(n)\). At the final stage \((s_{R-1}^{\nu-1}/s_R)^d=O(n)\) and each retained center costs one visit. These are deterministic caps. Computation of the many possible child scores is allowed. No claim of optimal arithmetic complexity is made.

## 3. A successful copy and its probability

Imagine preassigning readings to all potential fits on all deterministic partitions, including unvisited cubes. Only request the indicated readings in the actual policy. For each child center z the unused or used predictor from its potential parent is jointly Gaussian with f and satisfies
\[
 E|\hat g(z)-g(z)|^2\le C s_{j-1}^{2(\nu-1)}.
\]
Indeed Taylor expansion about the parent center and the mean-square Hessian increment give rms remainder \(O(s^\nu)\) in values and \(O(s^{\nu-1})\) in gradients at side s. The averaged node noise has standard deviation \(O(s^\nu)\). Fixed unisolvent interpolation is bounded in normalized coordinates, and a first derivative costs \(s^{-1}\). No uniform supremum over the interpolation errors is taken.

The count over actual tested children is bounded by the corresponding count over all deterministic centers with these potential predictors. By (1) and Markov, the probability of overflow at any stage is at most \(C_q W^{-q}\) for every \(1<q<2\). In particular, conditioning on an earlier retention decision is unnecessary.

Take any maximizer X, choosing a deterministic cube on boundaries. On \(\sup\|H\|\le W^\epsilon\) the center z of its scale-\(s_j\) cube satisfies \(|g(z)|\le C_d W^\epsilon s_j\). Choose \(C_0>2C_d\). At a fixed center with this true gradient bound the conditional mean of the prediction error has norm at most \(C s_{j-1}^{\nu-1} W^\epsilon s_j\), and the conditional standard deviations are at most \(C s_{j-1}^{\nu-1}\). By the small fixed initial scales or by enlarging \(C_0\), the conditional probability of rejecting such a center is bounded by \(C e^{-c W^{2\epsilon}}\). The unconditional probability of the true gradient bound at each center is at most \(C W^{d\epsilon}s_j^d\). Summing over centers yields at most \(C W^{d\epsilon} e^{-c W^{2\epsilon}}\) even though X is random. The Hessian supremum has moments of all orders, so the event that any copy at parameter W loses this chain or overflows has probability at most \(C_{q,\epsilon} W^{-q}\), uniform in n. Here the statement is about this one copy across its bounded number of stages.

On success its final batch contains a point within \(C s_R\) of X. Taylor expansion at a stationary maximum gives \(D_T\le C\sup\|H\| n^{-\gamma}\). Near ties or small Hessian eigenvalues do not inflate this bound.

## 4. Combine copies without extra rounds

Fix \(1\le p<2/\gamma\). Choose \(u>1+d\epsilon\) close enough to one that \(p u\gamma<q<2\) for some q, taking \(\epsilon\) small first. This is possible for the mean since \(2/d+2a_{R-1}\le 1+(\nu-1)/\nu<2\). For successive \(W=1,2,4,\ldots\) use \(n=\lfloor c T W^{-u}\rfloor\) whenever it exceeds a fixed minimum, with c small. The budget follows by summing \(C W^{1+d\epsilon}n\). Combine the corresponding stages of all copies in parallel. Any unused slots can be filled arbitrarily.

For analysis only, charge the loss to the first successful copy. Let \(W_*\) be its parameter, or the next power after the last copy if none succeeds. The tail \(\Pr(W_*>W)\le C W^{-q}\) follows from failure of the copy at W alone. Independence between copies is unnecessary. Thus
\[
 D_T\le C(1+\|f\|_{C^2})T^{-\gamma} W_*^{u\gamma},
\]
also on total failure since then \(W_*^u\gtrsim T\). Hölder with a slightly larger power than p on the weight and all finite field moments proves the claim. The learner never has to know which copy succeeded. The score takes the best true visit across all copies.

## 5. Independent uniform catalogs

For N independent uniform sites, repeats allowed, the expected gap against the continuous maximum is of order
\[
 \boxed{T^{-\gamma}+N^{-2/d}} .
\]
For the upper bound split an independent random ordering of sites into training and snapping halves. Replace T in the construction by \(T_0=\min(T,\lfloor N^{1/(1+d a_{R-1})}\rfloor)\). On the training half snap the fitting patterns to nearby sites, fitting at the actual locations. All fitting scales are at least \(c T_0^{-\beta_{R-1}}\). The product \(N T_0^{-d\beta_{R-1}}\) grows at least as a positive power of \(T_0\) since \(a_{R-1}=(\nu-1)\beta_{R-1}\). By a lattice cover and the empty-ball bound the training sites are dense enough for uniformly stable interpolation on all cubes except with superpolynomially small probability. Use an arbitrary fallback on that event. Conditional on any good training catalog the preceding arguments apply verbatim with fixed bounded interpolation constants. For the final lists use the nearest snapping site to each desired location. Choose a witnessing successful center using the field and training data alone. The displacement of that center has conditional moments of order \(N^{-1/d}\) in norm by the ball-volume bound. Taylor expansion at X now gives the upper rate. For one batch a prespecified grid snapped to the independent catalog suffices.

The lower bound against the continuous maximum follows from the continuous policy class and, separately, the positive-probability quadratic event in [the converse](compact_lower.md). Given X the closest catalog site is farther than \(cN^{-1/d}\) with fixed positive probability. For loss against the best **catalog** value, subtract the expected discretization gap \(O(N^{-2/d})\). Thus when \(N/T^{1+d a_{R-1}}\to\infty\), both benchmarks have order \(T^{-\gamma}\). No corresponding lower bound for the catalog benchmark on a sparse cloud follows by subtraction.
