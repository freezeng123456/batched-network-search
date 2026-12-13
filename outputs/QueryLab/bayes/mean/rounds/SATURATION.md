# The exponent can saturate one batch before the leading constant

## Statement

Work on the known flat unit torus with the [fixed prior and score](compact_lower.md), continuum access, all T visits counted. Write
\[
 h=T^{-1/(2\nu)},\quad a=(\nu-1)/(2\nu),\quad b=T^{-a},\quad r=bT^{-1/d}.
\]
The unrestricted mean-gap coefficient from [the sharp calculation](../SHARP.md) is
\[
 C_*=\frac{Z_d c_{d,\nu}}{2}\ E[(\det A)^{-1/d}]
       \min_{0<q<1}\frac1{q^{2/d}(1-q)^{2a}},
 \qquad A=-D^2 f(X),\quad X=\arg\max f.
\]
Here \(Z_d\) is the high-resolution squared-error coefficient for a standard d-dimensional Gaussian and \(c_{d,\nu}\) the [one-coordinate optimal gradient variance coefficient](../../GRADIENT.md). For fixed \(R\ge2\) set \(s=R-2\). Use the exponents \(a_j\) of the [batch converse](compact_lower.md).

* If \(a_s<1/(2\nu)\), the best R-batch expected gap divided by \(r^2\) diverges by that converse.
* If \(a_s>1/(2\nu)\), the optimal R-batch coefficient equals \(C_*\).
* If \(a_s=1/(2\nu)\), the best R-batch gap has order \(r^2\), but its normalized liminf is **strictly greater** than \(C_*\). The actual optimum constant at equality is not computed here. One further batch suffices for \(C_*\).

In the equality case, locating the maximum to the measurement radius h with a small probability of failure takes a positive fraction of T. Those early measurements are mostly too far away to attain the optimal local variance. Skipping them instead makes the penultimate design too uncertain.

For \(R=3\), the transition is \(d=2\nu(\nu-2)\). For example \(d=2,\nu=1+\sqrt2\) gives equality. With \(d=2,\nu=2.5\) three batches already achieve \(C_*\). This classification is a consequence of the stated earlier results and inherits their torus and regularity assumptions.

## Strict localization suffices

Suppose \(a_s>1/(2\nu)\). Let j be the first index with \(a_j>1/(2\nu)\), so \(j\le s\). Choose \(1/(2\nu a_j)<\omega<1\). Run the j fitting stages of the [parallel-resolution policy](UPPER.md) for \(R'=j+1\) with sublinear budget \(\lfloor T^\omega\rfloor\). Use just one copy with \(W=\log T\) and effective size \(n\asymp T^\omega/(\log T)^C\) for large fixed C. Omit that copy's final visiting stage and idle any unused pilot rounds. Denote that last fitting side by l. In particular \(l^{\nu-1}(\log T)^2=o(h)\).

With probability tending to one the cube containing X survives, by the one-copy bounds. Simultaneously all potential final fits have value and gradient errors bounded by \(C(\log T)^2 l^\nu\) and \(C(\log T)^2 l^{\nu-1}\) throughout their cubes. For example the Gaussian dyadic modulus of the Hessian controls Taylor remainders at l and normalized interpolation, and a Gaussian union bound controls the polynomially many averaged node errors as in [the insurance estimates](../INSURANCE.md). Among points in the retained cubes with fitted gradient norm at most \(C'(\log T)^2l^{\nu-1}\), take one of highest fitted value u, using the respective closed cubes. Allow a fallback on failure. The true maximizer is feasible with high probability. Thus \(f(u)\to f(X)\) in probability, giving \(u-X=o_P(1)\) by uniqueness on the compact domain. Its true gradient is \(o_P(h)\), so nonsingularity of A and continuity of the Hessian give \(u-X=o_P(h)\).

In parallel reserve a separate fixed small fraction \(\eta T\) of the total budget for the R-batch [moment guarantee](UPPER.md). Its observations need not enter the main decisions. Let \(q_*=1/(1+ad)\). Of the remaining main budget use asymptotic fraction \(1-q_*\) in the penultimate batch for a fixed approximately optimal finite gradient stencil about u, at the length scale for this many probes. The final batch uses the remaining fraction \(q_*\) for the placement below. The pilot cost is sublinear. Use the first pilot grid also for consistency of the main posterior in \(C^2\), by the replica argument of [§3 of the sharp calculation](../SHARP.md). The grid fits give simultaneous errors tending to zero for derivatives through order two on every cube of the first partition.

Let w be the main posterior mean maximizer just before the final batch, \(B=-D^2\bar f(w)\), and S the posterior covariance of \(\nabla f(w)\). At u the deterministic stencil bound makes the posterior gradient error \(O_P(b)\). Thus \(\nabla\bar f(u)=o_P(h)\). Consistency and nondegeneracy give \(w-X=o_P(h)\). The stencil result therefore applies again at w, and conditional stationarity of the fitted mean gives \(w-X=O_P(b)\). As the stencil accuracy tends to zero after the horizon limit, \(S/b^2\) approaches \(c_{d,\nu}[(1-\eta)(1-q_*)]^{-2a} I_d\) in probability in the sense of successive limits, by the precision and trace bounds. The pilot is negligible in this covariance calculation.

Use the [posterior location calculation](../../tolerance/DENSE.md) and the Gaussian placement from [§4 of the sharp calculation](../SHARP.md). For clarity, the conditional distribution of \(Y=B^{1/2}(X-w)/b\) has vanishing total variation distance in probability from a Gaussian with covariance \(B^{-1/2}(S/b^2)B^{-1/2}\) on regular events. Use a nearly optimal quantizer for this Gaussian and map back by \(w+b B^{-1/2}Y\). One can project the codebook into the ball of radius \(\log T\) for comparison whenever the true Y lies there, so Taylor comparison is local. For any fixed clipping level M the expectation of \(\min(M,D_T/r^2)\) is bounded in the successive limits by \(C_*(1-\eta)^{-2/d-2a}\). This follows from bounded total variation comparison on compact spectra, uniform Gaussian quantization there, and then exhaustion of the spectra at fixed M. Relative quadratic comparison uses continuity of the Hessian on the shrinking ball. The actual combined score is at least the best true value of every backup visit. Its normalized gap has a bounded \(1+\delta\) moment at each fixed \(\eta\), uniformly in the main design. Hence remove clipping and then take \(\eta\downarrow0\). This proves the upper bound. The unrestricted converse supplies the opposite one.

## A necessary localization condition at equality

Assume \(a_s=1/(2\nu)\), hence \(s\ge1\) and \(a_{s-1}<1/(2\nu)\). We give details of why early location uncertainty forces a strict loss.

Use the positive-probability event E and its mass p in the [batch converse](compact_lower.md). On E all true curvature spectra at X lie in a fixed compact positive range. A useful consequence of that proof is the following. For any fixed j and \(\epsilon>0\), after j batches with budget n, there exists a transcript-measurable region G such that
\[
 \Pr(E,X\notin G)\le\epsilon,\qquad
 \Pr(E,X\in dx\cap G\mid\mathcal F_j)\le C_\epsilon n^{d a_j}dx.
 \tag{1}
\]
Use the same good regions as in §§3–4 there and choose their count thresholds to spend \(\epsilon\). This also holds at \(j=0\) with the entire torus. In particular, for any list of at most T points fixed after j batches, the expected fraction relative to T of points within distance D of X, multiplied by \(\mathbf1_E\), is at most \(\epsilon+C'_\epsilon n^{d a_j} D^d\), by integrating the list of indicators.

Call the first s batches early and write \(N_e\) for their number of visits. All their locations are fixed by \(\mathcal F_{s-1}\). For any fixed K, (1) at \(j=s-1,n=T\) shows that the early fraction inside \(Kh\) of X goes to zero on E in probability, since \(a_{s-1}<1/(2\nu)\). On \(\{N_e\le\delta T\}\), bound instead the fraction of penultimate points within \(Kh\) using (1) at \(j=s,n=\lfloor\delta T\rfloor\). To justify the smaller budget, stop the early policy **before** any batch that would exceed the cap, outputting an empty penultimate list on that branch. This duplicates the original list on the event in question. The expected fraction multiplied by both indicators is at most
\[
 \epsilon+C'_\epsilon K^d \delta^{d/(2\nu)}. \tag{2}
\]
No posterior conditioning on the latent event E or on a small early budget is required.

## Converting the lost measurements into a strict price

Freeze the transcript only through the penultimate batch, so every original location is known, including final visits. Do **not** give the analyst the final readings. Add \(\chi T\) measurements for analysis as in [the unrestricted converse](../SHARP.md), for each fixed small \(\chi>0\). A consistent pilot and fixed positive stencil fraction of the added budget suffice. The analyst uses these to obtain \(w,B,S\) with \(w-X=O_P(b),\ B-A=o_P(1)\), tight spectra and inverse spectra of \(S/b^2,B\), and the conditional total variation conclusion above. The earlier covariance lower bound applies because there are at most \((1+\chi)T\) readings including augmentation. All original placements are measurable in this enlarged transcript.

Let q denote the fraction of the **T original visits** inside distance \(\sqrt{bh}\) of w and put \(D_S=(\det(S/b^2))^{1/d}\). Write \(g(x)=\min_{0<z<x} z^{-2/d}(x-z)^{-2a}=g(1)x^{-2/d-2a}\). For any fixed \(\lambda>0\), the clipped quantization lower bound from [§§1–2 of the sharp calculation](../SHARP.md) uses the random factor
\[
 F=(q+\lambda)^{-2/d}D_S .
\]
More precisely its lower bound in expectation is \(Z_d/2\) times F multiplied by \((\det B)^{-1/d}\) on compact spectral restrictions, with a vanishing error after increasing the clipping level. The other original visits lie outside the clipped local region with probability tending to one. Tightness for fixed \(\chi\) permits restrictions to be exhausted after the horizon and clipping limits.

Globally, the [precision test](../../GRADIENT.md) gives \(F\ge c_{d,\nu} g(1+\chi+\lambda)-o(1)\). Indeed the fraction of readings available to the analyst outside the inner ball is at most \(1+\chi-q\). Any original final-batch location outside the ball takes up a slot without contributing information. The same test gives two useful refinements.

1. Suppose at most \(\zeta T\) original prefinal visits lie within \(Kh\) of w. Apply the scaled compact test \(G(x/K)\) from the precision proof with support initially in the unit ball and derivative identity at zero. Then
   \[
   b^2\operatorname{tr} S^{-1}\le C[K^{-2(\nu-1)}+K^2(\zeta+\chi)]+o(1).
   \]
   Hence F can be forced above \(2c_{d,\nu}g(1)\) for all sufficiently small \(\lambda,\chi\), by first taking K large and then \(\zeta\) small.
2. Suppose at least \(\delta T/2\) original prefinal visits lie outside \(K'h\) of w. For any fixed positive precision slack \(\eta\), take \(K'\) sufficiently large. Then
   \[
   b^2\operatorname{tr}S^{-1}/d
    \le (1+\chi-q-\delta/2)^{2a}/c_{d,\nu}+\eta+o(1).
   \]
   Here \(q+\delta/2\le1\) because the two excluded regions are disjoint. To obtain the bound, use the same compact odd vector tests as in the gradient proof. The distant observations contribute **zero** outside the test support, and observations in the shrinking inner ball contribute \(o(1)\). Take finitely many test functions approximating the precision curve on the compact interval of remaining fractions by continuity, and let \(K'\) include all their supports. The arithmetic-geometric mean bound on precision implies \(F\ge c_{d,\nu}g(1)+\Delta\) for some \(\Delta>0\) on this branch, when \(\chi,\lambda,\eta\) are sufficiently small compared with fixed \(\delta\). Indeed the slack-free minimum at zero augmentation is \(c_{d,\nu} g(1-\delta/2)>c_{d,\nu}g(1)\). Endpoint fractions pose no problem, since the product \((q+\lambda)^{2/d}[(1+\chi-q-\delta/2)^{2a}/c_{d,\nu}+\eta]\) converges uniformly on the compact q interval as slacks vanish.

Choose K and \(\zeta\) in part 1 first. Then choose \(\epsilon\) and \(\delta>0\) in (2) sufficiently small with radius \(2K h\) that the probability of the low-early-count branch on E having more than \(\zeta T/2\) penultimate points there is less than \(p/8\). Finally choose \(K'\) in part 2, possibly much larger than K. For these fixed radii the early counts inside \(2\max(K,K')h\) are negligible on E. The shift \(w-X=o_P(h)\) for fixed augmentation does not disturb the conclusions. Thus on a set of probability at least \(p/2\) for all large T, one of the two transcript conditions holds and the true curvature belongs to its fixed regular range.

Only the frequency of the stronger **transcript-measurable** lower bounds was estimated using the latent event E. In applying clipped quantization use the global lower bound everywhere on the spectral restrictions and add a fixed positive increment wherever the stronger transcript conditions hold and B is in a slightly enlarged regular curvature range. The increment survives spectral exhaustion since \(B-A=o_P(1)\). Its size can be chosen independent of sufficiently small \(\chi,\lambda\) by the preceding order of choices. Sending them to zero restores the unrestricted lower bound on the entire prior and leaves a strictly positive extra term. This proves the claimed strict liminf uniformly over R-batch rules at the equality threshold.
