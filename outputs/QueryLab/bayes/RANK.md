# One deterministic score for a uniform design

Under the uniform model in [ISOLATION](ISOLATION.md), let \(R_i=\min_{j\ne i}\|x_i-x_j\|\), \(d_i=\|x_i-y\|\), where y is the fitted location. Rank sites by decreasing
\[
 S_i=N v R_i^m-\tfrac12(d_i/b)^2,\qquad
 v=|B_{\mathbb R^m}(0,1)|/\mathrm{vol}(M).
\]
When the manifold has volume one, v is known. Report the first \(k=\max(1,\lfloor L/4\rfloor)\) and use the same covering slots as before when \(L\ge4\). This direct deterministic choice attains exact-hit probability of order \((\log\gamma)/\gamma\) for \(\gamma=N b^m/L\ge2\), while keeping the fixed-quantile guarantee. In one dimension on a unit circle with arclength distance, the isolation part is \(2N R_i\).

## Retaining an isolated winner

Use the good path and noise event from ISOLATION §3 with the nearest-site requirement \(C_2 b=b\). Fix its location error constant \(C_0\), independently of all subsequent choices. Let \(B_0\) be a large fixed number, \(A=\log\gamma+B_0\), \(s=(A/(Nv))^{1/m}\). Choose q sufficiently small depending on \(B_0\) that \(qs\le b\) and the winner implication of ISOLATION holds. The probability of an s-isolated winner z within \(qs\) of X is comparable to \((\log\gamma)/\gamma\), with a constant allowed to depend on the eventual fixed \(B_0\). This follows from (3) there since \(A\asymp_{B_0}\log\gamma\) and the additional void factor is \(e^{-B_0}\). Given the location and index of z, all other sites are iid outside \(B(z,s)\). The local mesh needed for the estimate of y holds with conditional probability tending to one uniformly in the ratios.

On this event \(S_z\ge A-C_3\). Every other site w that outranks or ties z must have an empty ball of radius t around it, where
\[
 Nv t^m=A-C_4+\tfrac14\log^2(1+\|w-X\|/b).
\]
Indeed \(\|w-y\|^2/(2b^2)\ge\|w-X\|^2/(4b^2)-C_0^2/2\). Both constants \(C_3,C_4\) are independent of \(B_0\). These necessary conditions concern only the cloud and X, so their probabilities are bounded without conditioning on the fitted center.

For \(s\le\|w-z\|\le4s\), the rival needs clearance at least \(s/2\) once \(B_0\) is large. The portion of this smaller ball outside \(B(z,s)\) has volume at least \(c s^m\), uniformly. In tangent coordinates at w take a ball of radius \(s/16\) displaced \(s/4\) in the direction away from z. Smooth graph error is \(O(s^2)\) over this region. Thus conditional expected count in this annulus is at most \(C A e^{-c'A}\).

For \(\|w-z\|=u s\), \(u\ge4\), the t-ball is disjoint from \(B(z,s)\). Indeed \(s/b\le C A^{1/m}\), and
\[
 t^m/s^m\le1+C\{\log^2(1+A)+\log^2(1+u)\}/A .
\]
The right side is at most \((u/2)^m\) uniformly for large \(B_0\), since \(\sup_{u\ge4}\log^2(1+u)/u^m<\infty\). Also \(Nv t^m=O_{B_0}(\log^2 N)\) as the domain is compact and \(b^{-1}\) polynomial in T. Hence the uniform small-ball errors in the exponent are \(o(1)\). The conditional void probability is bounded by
\[
 C e^{-B_0}\gamma^{-1}\exp[-\tfrac14\log^2(1+\|w-X\|/b)] .
\]
Integrating over w costs \(O(b^m)\), by dyadic annuli and the uniform volume bound on balls. The expected number of far rivals is \(O(e^{-B_0}L)\).

Choose \(B_0\) so large that the sum of these count bounds is below \(k/4\) uniformly. Markov and the conditional mesh event give a positive constant probability of reporting z. Multiply by its isolation probability and the good path and noise probability. This proves the lower bound. None of the constants or radii in the proof are tuning inputs.

## The single reported site

For \(L\ge4\), the covering argument already gives the value guarantee. When \(1\le L\le3\), we verify that the largest score occurs within \(O_p(b)\) of X, including along ratios tending to infinity. Truncate \(\|y-X\|/b\) above at a fixed large level with arbitrarily high probability. For bounded \(\gamma\), \(S_y\ge0\) since y is a cloud site. For \(\gamma\to\infty\), with arbitrarily high probability
\[
 \max_i S_i\ \ge\ \log\gamma-C
\]
for a sufficiently large constant C. To see this, count sites in \(B(X,b)\) with clearance at least \(s_0\) given by \(Nv s_0^m=\log\gamma-C'\). First fix \(C'>0\) and take \(\gamma\to\infty\). Conditional on X alone, the expected count is asymptotic to \(v L e^{C'}\). In the second factorial moment, pairs at distances exceeding \(2s_0\) have disjoint voids and contribute at most \(1+o(1)\) times the squared mean. Closer pairs must be at least \(s_0\) apart. Their union of excluded balls has mass at least \((1+c)v s_0^m\) for fixed c, by the annulus argument above. This contribution is at most
\[
 C N^2 b^m s_0^m e^{-(1+c)(\log\gamma-C')}=o(1).
\]
The probability of zero count is therefore at most \(1/(vL e^{C'})+o(1)\). Any counted site has a bounded distance penalty on the truncation event.

Consequently for any desired probability the winning score exceeds \(\log\gamma-C\) with that probability, also on bounded-ratio subsequences after adjusting C. A site beyond \(Jb\) can meet this threshold only if it has the clearance used in the far-rival estimate above, with \(A-C_4\) replaced by \(\log\gamma-C''\). Choose J large enough for positivity. Now the unconditional expected number of such sites, given X, is at most
\[
 C'''L\sum_{\ell\ge0}(2^{\ell+1}J)^m
  \exp[-\tfrac14\log^2(1+2^\ell J)] ,
\]
which tends to zero as \(J\to\infty\) for bounded L. This proves tightness of the normalized distance and completes the quantile argument.

**Limits.** This result uses the asymptotic polynomial fit and the theoretical b from [MANIFOLD](MANIFOLD.md). The numerical trial (archived path `trial/lock.md`) uses a finite prior and a location-specific scale. Its primary contrast is against taking only the nearest sites. The proof does not predict superiority to a policy that estimates whole Voronoi cell probabilities.
