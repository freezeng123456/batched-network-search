# Exact success on arbitrarily dense clouds

A policy can win the exact-site contest more often by giving priority to **isolated sites near its estimated maximizer**. This is a different performance criterion from the best-value quantile. The construction below can attain both orders. It uses distances and the known dimension and smoothness. It does not estimate a covariance matrix.

## Statement

Use the setup and notation of [the manifold theorem](MANIFOLD.md), with **uniform volume sampling** in the lower bound on success. Let
\[
 b=T^{-(\nu-1)/(2\nu)},\qquad \gamma=\frac{N b^m}{L},
 \qquad 1\le L\le T\le N .
\]
For all sufficiently large T and all \(\gamma\ge2\), optimal success satisfies
\[
 \sup_\pi \Pr\{\text{one of the L reported visits maximizes f on the cloud}\}
 \ \asymp\ \frac{\log\gamma}{\gamma}.                                 \tag{1}
\]
The constants are independent of \(\gamma,L,N,T\). This includes ratios growing arbitrarily quickly with T, and lists of length one. The upper bound permits any cloud density bounded below and a list including unvisited sites. The attainable construction uses a uniform cloud of any fixed total manifold volume, including the unit-volume model in [Kim, Sanz-Alonso and Yang, Assumption 2.2](https://arxiv.org/pdf/2210.10962#page=9). The proof takes inspiration from the [fixed-ratio torus argument](CRITICAL.md) and needs additional estimates because ordinary vanishing exceptional probabilities may exceed (1).

## 1. Conditional probability of a small gradient relative to curvature

Use a finite atlas as in the manifold theorem, with positive margins. Write \(H(f)\) for the maximum chart \(C^2\) norm. It has all finite moments under the prior. For example, the dyadic grids used for continuity give finite norm moments by summing \(O_p(2^{-j\alpha}\sqrt{1+j})\) in every fixed moment norm, with \(\alpha>0\) as in that proof. At any reported site y, condition on the full data, design and all learner coins. Write \(\bar f\) for the posterior mean and \(G=\nabla f(y)\) in the chosen chart. As in MANIFOLD §2, \(G=g+\Sigma^{1/2} Z\), where \(Z\) is conditionally standard normal and \(\Sigma\succeq c b^2 I\).

Regress the posterior path on Z, obtaining \(f=\bar f+A Z+W\). The matrix of functions A has column \(C^2\) norms uniformly bounded by C, by Cauchy–Schwarz since each conditional derivative variance is at most its prior variance. W is conditionally centered Gaussian, independent of Z. Gaussian regression and differentiation can be justified first at a countable dense collection of chart derivative evaluations and extended by continuity. Set \(H_0=1+H(\bar f)+H(W)\), so \(H(f)\le H_0+C\|Z\|\). Uniformly over the selection of y,
\[
 \mathbb E H_0^m\le C.
\]
Indeed conditional Jensen gives this for \(H(\bar f)\) by taking suprema on countable grids. The identity for W bounds its moment using those of f, \(\bar f\), and Z. The same reasoning works when the site uses a highly adaptive conditional rule.

Conditional on the data and W, on shell \(j\le\|Z\|<j+1\), the event \(\|G\|\le s H(f)\) restricts Z to the inverse image of a ball of radius \(s(H_0+C(j+1))\). Its volume is at most \(C(s/b)^m(H_0+C(j+1))^m\). Normal density on this shell is at most \(C e^{-j^2/2}\). Sum over nonnegative integer j and average. Thus, for every reported y and \(s>0\),
\[
 \Pr\{\|\nabla f(y)\|\le s H(f)\}\lesssim (s/b)^m.                    \tag{2}
\]
This step avoids a curvature truncation with an additive probability error.

Let \(d=(C_1\log\gamma/N)^{1/m}\) with a fixed sufficiently large \(C_1\). The probability that no cloud site lies within d of the continuous maximizer X is at most \(1/\gamma\) by independence and the density lower bound. For large T this d is small uniformly because \(\gamma\le N\). Otherwise the best cloud gap to the continuum is at most \(C H(f)d^2\). In each chart Taylor ascent along the gradient gives \(f(X)-f(y)\ge c\|\nabla f(y)\|^2/H(f)\) for every site. Use a step equal to a fixed small multiple of the gradient divided by \(H(f)\), staying within the chart margin. The zero function is a null event. Hence every winning site has gradient at most \(C H(f)d\). Apply (2) to L sites, obtaining the upper bound \(1/\gamma+C L(d/b)^m\).

## 2. A policy using only distance ranks

1. Obtain y by the coarse search and polynomial fit of MANIFOLD §4. In this regime the width \(a=h\) there. Indeed \(R=N^{-1/m}\le b\) and \(N\ge T\) together give \((T^\eta R/h)^{\nu-1}=(R/b) T^{(\nu-2)/(2m)}R^{\nu-2}\le T^{-(\nu-2)/(2m)}\). The fit uses at most \(3T/8\) evaluations for large T.
2. Draw an independent integer \(J\ge1\) with probability \(2^{-J}\). Restrict to cloud sites within distance \(Jb\) of y. Rank them by **decreasing distance to the nearest other site in the entire cloud**. Keep the first \(2^J L\) or all if fewer. Query and report a uniform subset of size \(\min(k,\text{number kept})\) with \(k=\max(1,\lfloor L/4\rfloor)\).
3. For \(L\ge4\) also use the multiscale covering positions of MANIFOLD §5, including y. Fill unused visits if needed. For \(L=1,2,3\), the ranked choice is within \(Jb\) of y, or use y if empty. Since J has a fixed distribution and \(\|y-X\|=O_p(b)\), the value guarantee of order \(b^2 L^{-2/m}\) at any fixed quantile is preserved. For larger L the covering part supplies this guarantee. Duplicating a previously queried site in a proposal does not require extra slots. The budget and list both fit.

One integer J represents two unknown fixed constants in the proof. A single sufficiently large fixed J would suffice if they were supplied. The ranking requires neither the total manifold volume nor the threshold radius used in the following argument.

## 3. Attainment without subtracting unrelated error probabilities

Let \(\mu\) be normalized volume and \(v=|B_{\mathbb R^m}(0,1)|/\mathrm{vol}(M)\). With ambient Euclidean balls the small-ball estimate is
\[
 \mu(B(x,t))=v t^m(1+O(t^2))
\]
uniformly over x. To see it, represent a patch as a graph over its tangent plane with zero first derivative at the origin. Its area density differs from one by \(O(t^2)\), and the radial boundary from t by \(O(t^3)\). Set
\[
 s=(\log\gamma/(vN))^{1/m}.
\]
Then \(s/h\to0\), \(s/b\) is bounded and \(s^2\log\gamma+(\log\gamma)^2/N=o(1)\), uniformly in the allowed ratios. For the first two facts use \(s^m/b^m=(\log\gamma)/(v\gamma L)\) and \(b=o(h)\). The last follows from \(\gamma\le N\).

**A good event independent of the cloud.** There are fixed \(C_0<\infty\), \(0<q<1/2\), and an event involving only the function and independent observation noises with probability at least \(1/2\) for all sufficiently large T, on which the following facts hold.

* Any site within \(qs\) of X with no other site within s wins the cloud. This follows from (1) of MANIFOLD by bounding its two random coefficients above and away from zero and choosing \(q\) sufficiently small.
* The locator gives \(\|y-X\|\le C_0 b\) on **every** cloud which covers the manifold ball of ambient radius \(3h/4\) around X to a sufficiently small fixed mesh \(\epsilon h\), with at least one site within \(u=h/\log T\) of X and at least one within \(C_2 b\) of X for fixed \(C_2\). In fact the latter, for large T, implies the u condition. For this assertion restrict the function's quadratic gap bounds, its local normalized interpolation errors from MANIFOLD §3 and the fresh fit noise in standardized units to fixed large constants. Preassign independent standard normal averages for up to T pilot blocks and bound their magnitudes by \(\log T\). These bounds hold simultaneously with the claimed probability. The coarse proof then gives \(O(u)\) error and needs only the site within u for its comparator. A small fixed mesh suffices for the projection determinant and stencil tests by continuity. Estimate (4) there holds with a fixed constant. Comparing to the site within \(C_2 b\) gives the claimed center error. All these estimates use only the stated geometry of the realized cloud. The noise stream representation has the right law because fresh standardized block means are independent even at adaptively chosen sites. Choose \(C_2\) above the uniform bound on \(qs/b\).

Fix a path and noise realization in that event. The probability over the cloud that there is an s-isolated site within \(qs\) of X is
\[
 N\int_{B(X,qs)} (1-\mu(B(z,s)))^{N-1}\,d\mu(z)
 \asymp \frac{\log\gamma}{\gamma}.                                 \tag{3}
\]
There can be at most one such site since \(2q<1\). The void factor is uniformly comparable to \(\gamma^{-1}\) by the error bounds above.

**Condition on that rare configuration.** Given the exceptional index and its location z, the other \(N-1\) points are iid from \(\mu\) outside \(B(z,s)\), renormalized. Since \(s=o(h)\), each ball of fixed small radius proportional to h retains mass at least a positive constant times \(h^m\) after this removal. A fixed number of such balls suffices for the local mesh. Its failure probability conditional on this configuration is \(o(1)\), uniformly because \(Nh^m\to\infty\). In particular the locator succeeds with conditional probability tending to one. No unconditioned mesh failure probability is being subtracted from (3).

The exponential rank cutoff allows for polynomial growth in the search volume. To verify it, bound the number of s-isolated sites in \(B(X,(J+C_0)b)\). Within \(2s\) of z there can be at most a fixed number by packing. For other candidates w, the s-ball of w is disjoint from the removed ball. The conditional void probability is at most
\[
 \left(1-\frac{\mu(B(w,s))}{1-\mu(B(z,s))}\right)^{N-2}\le C/\gamma .
\]
Thus conditional expected count is at most \(C[1+(J+C_0)^m L]\), uniformly. Fix J large enough to contain the winning z when the locator succeeds, and with \(2^J\) larger than four times the count constant including its polynomial in J. By Markov and the conditional mesh bound, with conditional probability at least half the winner is among the retained ranked sites. Its inclusion probability on the uniform final draw is at least \(k/(2^J L)\), bounded below by a positive constant for this fixed J. The event of drawing this J itself has fixed positive probability. Multiply by (3) and the probability of the good path and noise event. This proves the lower bound in (1).

## What this establishes

A high density of sites can make an exact visit rare even with a very small gap in objective value. The extra logarithm in (1) comes from the probability of unusually large empty neighborhoods. The algorithm uses this information when deciding which of the plausible sites to query. There is no inference here that it improves expected gap or empirical performance on a particular cloud. The lower bound on attainable success uses uniform volume. Extending it to an unknown, arbitrarily varying density needs a separate argument.
