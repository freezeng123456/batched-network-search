# Independent audit of the compact limited-batch exponent

I read only the two proposed proofs, [compact_lower.md](compact_lower.md) and [UPPER.md](UPPER.md). I found no counterexample or missing estimate that changes the stated exponent. The argument requires best **true visited** value, a known compact search space, and fresh independent errors even on repeats. It gives rates up to constants. It does not establish optimal leading constants, efficient computation, or performance for a recommendation selected from noisy observations.

**New consequence.** For at least two batches the lower rate against the best *catalog* value survives at every fixed positive ratio of catalog size to the proposed crossover, including ratios too small for the subtraction argument. The proof below also gives a quantitative, rapidly decreasing lower bound below the crossover. It uses the original good-count event and a change of measure that preserves the readings.

## Checks before the extension

* **Adaptive likelihood.** Include the seed and any independent catalog at time zero. Pad empty batches if needed. For fixed seed and readings, lengths, repeats, and locations have been determined. Indicators specifying the feasible path have no additional field dependence. Fixed-design posterior formulas therefore apply to the entire transcript, including a transcript with adaptive lengths. Conditioning only on the realized locations would be unsafe. The prior bump inequality, the unnormalized event measure, and the small-gradient volume argument are valid. In particular the latter is applied under a fixed posterior kernel, so domination on all Borel sets holds simultaneously. The first-exit argument uses that the *cumulative* count through batch j is known before that batch reports. At saturation the global count cap makes the same argument independent of the number of feedback rounds.
* **Potential predictions.** Give every tuple (copy, fitting stage, cube, node, repeat) its own independent error, even at equal levels or identical locations. The reveal set in the next stage is determined by the seed and previous reports. Induction on reveals gives exactly the required observation law. For the proof, the *unconditional* estimates over all potential centers are jointly Gaussian with the field. They dominate the number of actually accepted centers on every path. Conditioning these predictors on earlier retention could destroy Gaussianity and is unnecessary. On a good training catalog the same reasoning is conditional on that catalog alone.
* **Small gradients.** For distance r, the covariance of the pair of a gradient and the gradient increment divided by r is uniformly nonsingular as r tends to zero. This follows from the Hessian jet and compactness of directions. Gaussian regression on the first gradient preserves the required Hölder moments uniformly for conditioning values of norm at most one. With a small first gradient, the normalized annular count Y has bounded first moment, and a nonzero count forces a small singular value or a large Hölder norm. The conditional bound on its power p−1 uses Hölder with the event Y>0. Both dyadic sums are bounded for p<2. The estimated-gradient version needs only the marginal conditional regression at each deterministic site and interpolation with a strictly larger true-count moment below two.
* **Endpoint check.** The true-count second moment actually grows like
  \[
  \mathbb E N_\tau^2\asymp (\tau/h)^{2d}(1+\log(1/\tau)),\qquad h\le\tau\ll1 .
  \]
  For \(C\tau\le r\le r_0\) the joint density of \((g(z),(g(z')-g(z))/r)\) is bounded above and below on a fixed bounded box. The probability both gradients are small is comparable to \(\tau^{2d}r^{-d}\). A dyadic shell has order \(h^{-2d}r^d\) ordered pairs, giving the lower bound and the matching contribution to the upper bound. Distances below \(C\tau\) use the one-site probability and larger distances use the nonsingular two-site law. This rules out extending the uniform count moment to p=2. It does not prove that the policy's loss-moment range is sharp.
* **Chain and tails.** The maximum's cube is random, so apply a union bound over deterministic centers with \(|g(z)|\le C_d W^\epsilon s_j\), without conditioning on the maximum or the Hessian event. Conditional on a gradient in this ball, the regression mean of the error divided by the threshold is at most \(C s_j/C_0\), uniformly even for huge W. Each site costs at most \(C W^{d\epsilon}s_j^d e^{-cW^{2\epsilon}}\) in unconditional probability. The number of centers cancels the side-length factor. Count overflow costs \(O(W^{-q})\) for every fixed \(q<2\), by the previous estimate. The bounded number of active stages suffices. No simultaneous probability estimate over all copies is needed.
* **Schedule.** The fitting cost exponents are \(2\nu\beta_j\) and \((2\nu+d)\beta_j-da_{j-1}\), each at most one. At the final level the ratio contributes exactly one. Dyadic sides can coincide without breaking the cost or revealing errors twice. Choose \(1+d\epsilon<u\), \(p u\gamma<q<2\). Total copy cost is bounded by a constant times \(cT\sum_W W^{1+d\epsilon-u}\) over dyadic W. For the first successful W, using the next value on total failure, the tail follows from failure of one specific copy. Hölder uses any power strictly between \(pu\gamma\) and q on W. If no copy is affordable, use one arbitrary visit and enlarge the bounded-horizon constant.
* **Catalog upper bound.** Use a fixed ordering independent of the points, or an independent random ordering. Restrict decisions for the desired centers to the training half, including all overflow and stopping decisions. At the smallest fitting scale the expected site count in a small fixed fraction of a cube grows at least as \(cT_0^{1+d(\nu-2)\beta_{R-1}}\). A deterministic covering net therefore gives stable interpolation with superpolynomially small failure probability. A witnessing center of a successful copy can be chosen independently of the snapping half, conditional on the field and training data. The conditional squared displacement is \(O(N^{-2/d})\). Total failure is charged to the same last-copy tail. With one batch omit fitting, and for bounded N use an arbitrary catalog point. Independence of the two halves matters for this proof.

## Strengthening the catalog lower bound

Write \(j=R-1\ge1\), \(a=a_j\), \(\beta=b_j\), \(t=T^{-a}\), and \(h=\eta T^{-\beta}\). Let \(D_{\rm cat}\) be the maximum true value on N independent uniform sites minus the best true value among the visits, which must be to catalog sites. Then for every fixed \(\lambda>0\) and all sufficiently large T,
\[
 N\ge\lambda T^{1+da}
 \quad\Longrightarrow\quad
 \Pr\{D_{\rm cat}\ge c_\lambda T^{-2/d-2a}\}\ge p_\lambda>0.
 \tag{A}
\]
The constants can be uniform in R. Consequently the mean has order \(T^{-2/d-2a}\) in this range by the continuous-benchmark upper bound. The issue for small fixed \(\lambda\) is that the policy might visit *every* catalog point in a typical uncertainty region. A fixed, possibly large, shift of that region still has positive probability under the original law.

### 1. A bounded-cost family of shifts

Use two concentric small \(C^2\) balls about the cosine sum from the converse. Call the inner one E, with probability p, and allow room for perturbation within the outer one. Both have a unique maximum X, a global quadratic gap at least \(\kappa\rho^2\), and Hessian bound L. Use the existing first-exit argument with this E. With probability at least \(p/2\) we have E and
\[
 G=\{n_j(X,h)\le A T^{2\nu\beta}\}.
\]
At saturation take \(A=1\). Otherwise only finitely many indices are needed, so A can be uniform.

Partition the torus into equal half-open cubes \(Q_k\) of side comparable to h and diameter at most \(h/16\), with centers \(x_k\). Take w uniform in the Euclidean ball of radius M, independently of everything else. With \(\chi\) smooth, equal to one on the radius-1/4 ball and zero outside the radius-1/2 ball, use the deterministic perturbation
\[
 v_{k,w}(x)= t\, w\cdot(x-x_k)\chi((x-x_k)/h)
\]
in a local chart. On E choose k with \(X\in Q_k\). For fixed M and sufficiently large T,
\[
 \|v\|_H^2\le C M^2 t^2 h^{2-2\nu}\le C M^2,\qquad
 \|v\|_{C^2}\le C M t/h=o(1).
\]
The first inequality is precisely the converse's Fourier estimate. The second uses \(\nu>2\). On G, for the visits before the final batch,
\[
 V=\sum_{i\le m_j}v(z_i)^2
 \le C M^2 t^2 h^2 A T^{2\nu\beta}\le C M^2,
\]
where \(m_j\) counts the readings through batch j. The support is contained in \(B(X,h)\).

Let \(X'\) maximize \(f'=f+v\). The old quadratic gap and the Lipschitz constant of v give \(\rho(X,X')\le C Mt\). Hence \(X'\) lies in the region of constant added gradient, and
\[
 g(X')=-t w.
 \tag{B}
\]
This holds uniformly for all w in the ball. It also implies bounded overlap for the change of measure below, since \(X'\) is within \(h/4\) of \(x_k\).

### 2. Keeping the same transcript while changing the winning site

Keep the seed, catalog, and all readings through batch j fixed. This freezes *all* visits, including the final list. Put \(s=B t T^{-1/d}\), and choose b with \(\kappa b^2>L/2\).

On E the shifted maximizer is a function of the field and w alone. Before imposing G or any transcript restrictions, the probability of E and no catalog site within s of \(X'\) is at most \(p\exp(-\omega_d\lambda B^d)\). Choose B large enough that this is at most \(p/16\). No independence between the catalog and G is asserted.

For any fixed field in E and any fixed transcript and catalog, a visit z within bs of \(X'\) would require \(tw\) in the ball of radius \(Lbs\) about \(-g(z)\) by (B). The union bound over all visits costs at most
\[
 T\left(\frac{Lbs}{Mt}\right)^d=(LbB/M)^d.
\]
Choose M large enough that this is at most \(p/16\). With joint probability at least \(3p/8\), E and G hold, a catalog point is within s of \(X'\), and every visit is farther than bs. On this event the shifted field and frozen transcript yield
\[
 D_{\rm cat}(f')\ge(\kappa b^2-L/2)s^2.
 \tag{C}
\]

### 3. Paying for the shift when the cube is random

For a deterministic k and w, let \(Z_v(f)\) be the centered Gaussian linear score in the prior shift direction v. It has variance \(\|v\|_H^2\). In real Fourier coordinates it is the sum of coefficient products of v and f divided by their eigenvalues. The finite-coordinate Gaussian shift identities extend by square summability, with the exponential densities converging in \(L^1\) by their bounded second moments.

There is no need to take a maximum of the scores over all cubes. Indeed
\[
 \mathbb E[\mathbf1_E\mathbf1_{X\in Q_k} e^{Z_v(f)}]
 = e^{\|v\|_H^2/2}\Pr_{f+v}\{E,X\in Q_k\}
 \le C e^{CM^2}|Q_k|.
\]
For the last inequality apply the converse's small-gradient volume argument under the shifted prior. Its gradient covariance is unchanged, and the Hessian bound on E is unchanged. Summing over k shows that \(\Pr(E,Z_{v_{k(X),w}}(f)>K)\le C e^{CM^2-K}\), uniformly in w.

For the noise score \(S=\sum_{i\le m_j}v(z_i)\epsilon_i\), condition at the outset on the field, w, catalog, and seed. The chosen cube is now fixed. The coefficients are predictable for the fresh errors, including with an adaptive number of readings padded by zeros to T. Thus \(\mathbb E e^{-S-V/2}=1\) conditionally. On E and G the bound on V gives \(\Pr(E,G,S<-K)\le e^{CM^2-K}\). Taking \(K=C'(1+M^2)\) removes at most \(p/8\) in total from the good event of step 2.

For each fixed w, partition the remaining event into sets \(A_{k,w}\) by the original maximizer's cube. Let \(F_{k,w}\) add v to the field and leave the seed, catalog, and earlier readings unchanged. Under the original joint law P of these variables, change of variables on each piece gives
\[
 P(F_{k,w} A_{k,w})
 =\int_{A_{k,w}}\!
 e^{-Z_v(f)-\|v\|_H^2/2+S-V/2}\,dP
 \ge e^{-C(1+M^2)}P(A_{k,w}).
\]
The likelihood factor compares exactly the same feasible reading path under f and \(f+v\), so there is no final-batch noise cost. For fixed w, any image point belongs to at most a dimension-dependent number of these translated sets because its unique optimizer lies within \(h/4\) of the corresponding cube center. Each image satisfies (C). Sum over k, divide by this overlap bound, and average in w. The resulting probability under P is at least \(c p e^{-C(1+M^2)}\), proving (A).

### Range and limitations

For \(\lambda\le1\), one may choose \(B=C_1\lambda^{-1/d}\), \(M=C_2\lambda^{-1/d}\). The only smallness needed for the perturbation and overlap is \(Mt/h\le c\). In particular, with \(T^{1+da}/N\ge1\) and \(N\ge C_3 T^{1+d\beta}\), the same argument yields
\[
 \mathbb E D_{\rm cat}\ge c N^{-2/d}
 \exp\!\left[-C(T^{1+da}/N)^{2/d}\right].
\]
This lower bound alone does not determine the sparse-catalog rate. When N is at most T the catalog can be exhausted, giving zero gap. The shift argument uses \(j\ge1\) essentially.

For one batch and \(N\ge(1+\delta)T\), a separate argument gives order \(T^{-2/d}\). Large \(N/T\) is covered by subtraction. For \((1+\delta)T\le N\le C T\), take the translation-invariant event that the field has a unique optimizer and obeys the same quadratic and Hessian bounds. This event has positive probability, and its conditional optimizer is uniform and independent of the catalog and first-batch decisions. At least \(\delta T\) sites are unvisited. For \(s=\epsilon T^{-1/d}\) the expected number of sites with another site within \((b+2)s\) is at most \(C'\epsilon^d T\). Choose \(\epsilon\) small. In expectation at least \(\delta T/2\) unvisited isolated sites remain. Their disjoint s-balls give a fixed positive probability of a catalog point within s of the optimizer and all visits farther than bs. Use (C) without a shift.
