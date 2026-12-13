# Independent audit of exact cloud success

I checked the uniform-in-`N` argument in [ISOLATION](ISOLATION.md) against [MANIFOLD](MANIFOLD.md). I find no rate counterexample under the stated assumptions. There is a small proof correction. I also give a separate argument below extending the rate to unknown densities with only a common lower bound, including a version conditional on a typical cloud. These are order bounds with model-dependent constants.

## Audit of the submitted proof

* **Scale correction, ISOLATION §2.** The assertion that \(N\ge 2b^{-m}\) alone implies \(T^\eta N^{-1/m}=o(h)\) fails in dimension one. Both hypotheses are available. Put \(R=N^{-1/m}\). Since \(R\le b\) and \(R\le T^{-1/m}\),
  \[
    (T^\eta R/h)^{\nu-1}
     =(R/b) T^{(\nu-2)/(2m)} R^{\nu-2}
     \le T^{-(\nu-2)/(2m)}.
  \]
  Thus the width is indeed \(h\) for large \(T\), uniformly.
* **Adaptive learner.** With the cloud and independent coins fixed, the joint density of the readings conditional on the function is the product of Gaussian densities at the realized, predictable queries. Taking the posterior at a transcript-measurable chart and site therefore preserves the fixed-design lower bound on gradient covariance. For the regression on the standardized gradient \(Z\), derivative covariances with its components are uniformly bounded by Cauchy–Schwarz. The derivative variances contract pointwise in each fixed-design posterior. Independence of the residual and \(Z\) is conditional on the transcript. The \(H_0^m\) moment is obtained **after averaging the transcript**, and holds for every fixed cloud. This is enough for each report slot separately. Missing slots can be padded before a union bound. There is no need to condition the Gaussian on the winning event.
* **Rare-event accounting.** The two void-expansion errors are \(O((\log N)^{1+2/m}N^{-2/m}+(\log N)^2/N)\), uniformly small. In the lower bound the isolated site pins the comparator within \(O(b)=o(h/\log T)\). The pilot and fitting noises can be assigned in advance as independent standardized block averages because block sizes and locations are predictable and the policy uses their averages. The proof of MANIFOLD §3 supplies a simultaneous bound in a fixed finite family of charts. Its use here is independent of the cloud. After conditioning on the isolated site, the surviving sites are iid outside its exclusion ball, since a second witness is impossible. Mesh and rank failures are charged to this conditional law. Counting all isolated sites at distance at most \((J+C_0)b\) from the true maximum handles the dependence of the search center on the cloud. Ties at the rank threshold are harmless when counting all sites at least as isolated as the threshold.
* **Budgets.** The random draw size \(k=\max(1,\lfloor L/4\rfloor)\) obeys \(k/L\ge1/7\). Use the multiscale covering allocation and \(y\) for \(L\ge4\), omitting MANIFOLD's separate nearest-neighbor allocation. This costs at most \(3T/8+1+L/2\le T\) eventually. For smaller lists the one ranked draw suffices. Exact success concerns a visited and reported site. The quantile guarantee against the continuum remains valid. At bounded ratios, the cloud gap can have a zero atom.

## A stronger statement

Keep the Gaussian, geometry, noise, and query assumptions of MANIFOLD. Let \(V\) be normalized volume on \(M\). For each horizon take an independent iid cloud \(\mathcal C\) of size \(N\) with unknown sampling measure \(\mu\) of density bounded below by a common \(c_*>0\) relative to \(V\). No upper density bound or regularity of the density is needed. Write
\[
 h=T^{-1/(2\nu)},\qquad b=h^{\nu-1},\qquad H=L b^{-m},\qquad
 \gamma=N/H\ge2,\qquad p_\gamma=(\log\gamma)/\gamma.
\]
There is one policy \(\pi_0\) and fixed constants \(c,C>0\) such that, on cloud events of probability \(1-o(1)\), simultaneously for all admissible policies \(\pi\),
\[
 c p_\gamma\le \Pr_{\pi_0}(\mathrm{win}\mid\mathcal C),
 \qquad \Pr_{\pi}(\mathrm{win}\mid\mathcal C)\le C p_\gamma .
\]
Here the error in the cloud probability is uniform over \(1\le L\le T\le N\) and all these sampling laws for fixed \(c_*\). The same order holds unconditionally. The upper bound also permits unvisited reports. The conditional probabilities integrate over the prior, noise and learner randomization. No claim is made for every fixed cloud.

### Policy

Sort the cloud by decreasing distance to the nearest **other** cloud site. Break ties deterministically. Retain a site if fewer than \(L\) already retained sites lie within distance \(b\). This global step is independent of all readings. Any ball of radius \(b/2\) contains at most \(L\) retained sites by considering its last retention. Each cloud point is within \(b\) of a retention.

Compute \(y\) by MANIFOLD §4. Sample \(k=\max(1,\lfloor L/4\rfloor)\) retained sites successively without replacement, stopping at exhaustion, choosing each proportionally to its remaining weight
\[
 w(z)=(1+\|z-y\|/b)^{-m-1}.
\]
Query and report the sample. For \(L\ge4\), also include \(y\) and the MANIFOLD §5 multiscale covering positions as above. Only query complexity is counted.

Uniform local volume bounds and compactness cover \(M\cap B(y,2^j b)\) by \(O(2^{jm})\) balls of radius \(b/2\) for \(j\ge0\), including radii beyond a fixed chart scale. The total weight is at most \(C L\) by summing the dyadic annuli. Any retained \(z\) at distance \(\le C_0 b\) from \(y\) therefore has inclusion probability at least \(1-(1-c_0/L)^k\gtrsim1\), for fixed \(C_0\). This holds conditionally on the entire locator history. For \(L<4\), the first draw is within \(O_p(b)\) of \(y\) since the weight outside radius \(2^j b\) is \(O(L2^{-j})\) and a retention within \(b\) contributes at least \(2^{-m-1}\). Thus the allocation also preserves the unconditional continuum quantile scale in MANIFOLD. Its dense-regime locator and cover use only the lower density bound.

### Many sufficiently isolated retentions

All radii below are ambient. Write \(s^m=a\log\gamma/N\) for a sufficiently small fixed analysis constant \(a>0\), unknown to the policy. Then \(s\lesssim b=o(h/\log T)\). Set \(p(z)=\mu(B(z,s))\). Since \(V(B(z,s))\le C_Vs^m\), Fubini gives
\[
 \int p(z)\,dV(z)\le C_Vs^m,\qquad
 G=\{z:p(z)\le 2 C_V s^m\},\qquad V(G)\ge1/2.
\]
This controls high-density regions without estimating their density.

Take a deterministic maximal \(b\)-separated net on \(M\) for analysis. Its \(b\)-balls cover \(M\), its size is \(O(b^{-m})\), and its \(2b\)-balls have uniformly bounded multiplicity. At least \(c b^{-m}\) centers \(x\) have \(V(G\cap B(x,b))\ge c' b^m\) for a sufficiently small fixed \(c'>0\). Indeed the other centers together account for at most \(1/4\) of the volume of \(G\), and each ball has volume \(O(b^m)\). Call these centers good.

For a good center, let \(I_x\) count cloud sites in \(A_x=G\cap B(x,b)\) with no other point within \(s\). For large \(T\), \(p(z)\le1/2\) on \(G\), and \(a\) may be chosen so \(4C_V a\le1/2\). Then
\[
 M_x=\mathbb E I_x
 =N\int_{A_x}(1-p(z))^{N-1}d\mu(z)
 \ge c N b^m\gamma^{-1/2}=c L\sqrt\gamma .
\]
Pairs within \(2s\), including the diagonal, contribute at most \(5^D I_x\) to \(I_x^2\) by packing. For two prospective sites \(z,w\) at distance greater than \(2s\), the voids are disjoint, and
\[
 (1-p(z)-p(w))^{N-2}
 \le (1+C s^m)(1-p(z))^{N-1}(1-p(w))^{N-1}.
\]
Integrating the far pairs against \(N(N-1)d\mu(z)d\mu(w)\) yields
\[
 \operatorname{Var} I_x\le C M_x+C s^m M_x^2 .
\]
In particular, \(\mathbb E\min(I_x,L)\ge c L\) by the second moment bound applied at \(M_x/2\).

If all counted sites are retained then at least \(I_x\) sufficiently isolated retentions lie in \(B(x,2b)\). Otherwise the first rejected counted site already has \(L\) retentions within \(b\), all at least as isolated by the ordering. Thus the total number of retained \(s\)-isolates dominates a constant times
\[
 F=\sum_{x\ \mathrm{good}}\min(I_x,L)
\]
by the bounded multiplicity of the doubled balls. In particular \(\mathbb E F\gtrsim H\), and \(F\lesssim H\) deterministically.

For the typical-cloud version split into two cases.

* If \(\gamma\le\sqrt H\), replacing one point changes \(F\) by \(O(1)\). Deletion can create only a bounded packing of new isolates within \(s\) of the deleted point. Insertion has the reverse bound, and each affected site occurs in boundedly many balls. The bounded-difference variance bound yields \(\operatorname{Var} F\lesssim N\), so \(\operatorname{Var}F/H^2\lesssim\gamma/H=o(1)\).
* If \(\gamma>\sqrt H\), the displayed variance bound gives \(\Pr(I_x<L)\lesssim 1/(L\sqrt\gamma)+s^m=o(1)\) uniformly over good centers. Markov applied to the fraction of deficient centers suffices.

Consequently at least \(c H\) retained sites are \(s\)-isolated with probability \(1-o(1)\). Also the entire manifold is covered to a sufficiently small fixed mesh \(\epsilon h\) except with probability \(O(h^{-m}\exp(-c N h^m))=o(1)\), since \(N h^m\ge2(h/b)^m\) grows polynomially in \(T\). Fix any cloud having both properties.

### Per-site probability under the prior

For each retained \(s\)-isolated \(z\), separately, I claim
\[
 \Pr\{z\text{ is the unique winner and }\|y-z\|\le C_0 b\mid\mathcal C\}\ge c s^m. \tag{A}
\]
No simultaneous approximation event over all sites is required.

Use a finite atlas with margins and let \(G_z\) be the chart gradient at \(z\). Its covariance is uniformly bounded and bounded away from singularity. The conditional prior given \(G_z=g\) has law \(P_z f+B_zg\) for
\[
 B_z=\operatorname{Cov}(f,G_z)\operatorname{Var}(G_z)^{-1},
 \qquad P_z f=f-B_zG_z .
\]
Here the \(f\) on the right is an unconditional draw. The maps \(B_z:\mathbb R^m\to C^2(M)\) and \(P_z:C^2(M)\to C^2(M)\) have uniformly bounded norms by the chart derivative variance bounds.

Let \(\phi_z(u)=-\|u-z\|^2\) on \(M\). These smooth functions form a compact family in \(C^2\), belong to the Cameron–Martin space, and are fixed by \(P_z\). The probability of every fixed-radius \(C^2\)-ball around \(\phi_z\) is uniformly positive. At zero, two independent copies fall in the same sufficiently small ball with positive probability by separability, and their difference has law \(\sqrt2 f\). Positivity transfers by Cameron–Martin translation and uniformity follows by a finite cover. Equivalently one can approximate each center in the Cameron–Martin norm, which controls \(C^2\), by finite linear combinations of kernel sections. Translation by such a combination is a finite Gaussian tilt, giving the same positivity. Therefore for any sufficiently small fixed \(\epsilon_0>0\), given \(\|g\|\le\delta s\), the conditional probability of
\(\|f-\phi_z\|_{C^2}<\epsilon_0\) is at least a fixed \(p_0>0\), uniformly in \(z,g\) for large \(T\).

On this event the function has a uniformly strongly concave patch around \(z\) in local coordinates and its maximum \(X\) is inside that patch. Indeed the chart Hessian of \(\phi_z\) at \(z\) is minus twice the metric, and there is a uniform drop outside a fixed small neighborhood by compactness and embeddedness. Choose a smaller inner patch for \(X\) before fixing \(\epsilon_0\). The gradient bound gives \(\|X-z\|\le C\delta s\) by strong concavity. Taylor's theorem inside and the uniform drop outside give both global quadratic gap bounds of MANIFOLD (1) with fixed constants \(c_1,C_1\). Choose \(\delta\) so \(q=C\delta<1/2\) and \(C_1q^2<c_1(1-q)^2\). Then \(z\) wins strictly.

Under the same gradient conditioning, MANIFOLD §3 on deterministic enlarged boxes around \(z\) gives bounded expected normalized \(C^1\) interpolation errors after division by \(h^\nu\). Indeed conditioning on \(G_z\) reduces all residual increment variances and gives a mean bounded by \(C\|g\|\) in this norm. Use all eligible projection charts in the fixed finite family of §4 with fixed margins. A union bound and Markov make the conditional failure probability at most \(p_0/4\) by fixing a sufficiently large error constant. This step is conditional only on the gradient. The event of a good peak is then intersected by subtraction. Bound the pilot and fresh standardized noises as in ISOLATION §3 with failure probability at most \(p_0/4\). Since \(z\) is within \(O(b)=o(h/\log T)\) of \(X\), the pilot comparison uses \(z\). The fixed cloud mesh gives the determinant and fit bounds. Comparing the fitted maximum to \(z\) by MANIFOLD (4) gives
\[
 c_1\|y-X\|^2\le C b^2 + C b(\|y-X\|+b),
\]
and hence \(\|y-z\|\le C_0 b\). The conditional probability is at least \(p_0/2\). Integrating over \(\|G_z\|\le\delta s\), whose probability is uniformly at least \(c s^m\), proves (A).

The winning events in (A) are disjoint. The weighted draw includes each corresponding winner with probability bounded away from zero. Summing therefore gives conditional success at least \(c H s^m=c a p_\gamma\). This summation is the reason that ordinary mesh failure probabilities suffice even for arbitrarily fast growth of \(N\).

### Matching upper bound on a typical cloud

The ISOLATION §1 shell argument holds at a fixed cloud, as noted above. With \(d^m=A\log\gamma/N\) for sufficiently large fixed \(A\), the conditional upper bound for every policy is
\[
 C L(d/b)^m+U(\mathcal C),\qquad
 U(\mathcal C)=\Pr_X\{\operatorname{dist}(X,\mathcal C)>d\},
\]
where \(X\) has its prior law. Independence and the lower density bound give \(\mathbb E U\le\gamma^{-3}\). This already proves the unconditional upper bound.

For a deterministic \(z\), \(\Pr_X(\|X-z\|\le d)\lesssim d^m\) by the same shell argument with no data and the uniformly nonsingular prior gradient covariance. Proximity implies gradient at most \(C d\|f\|_{C^2}\). Thus replacing one cloud site changes \(U\) by \(O(d^m)\). For \(\gamma\le\sqrt H\),
\[
 \operatorname{Var}(U)/p_\gamma^2\lesssim N d^{2m}/p_\gamma^2
 \lesssim\gamma^2/N=\gamma/H=o(1).
\]
For \(\gamma>\sqrt H\), Markov gives \(\Pr(U>p_\gamma)\le1/(\gamma^2\log\gamma)=o(1)\). This proves the conditional upper bound on cloud events of probability tending uniformly to one. The argument gives no sharp leading constant and makes no computational efficiency claim about sorting the full cloud.

## Deterministic policy with the same guarantees

The weighted draw can be eliminated. Use the same greedy rule with capacity \(k=\max(1,\lfloor L/4\rfloor)\) throughout, then query and report the \(k\) retained sites nearest to \(y\), or all if fewer. Include \(y\) and the multiscale allocation for \(L\ge4\) as before. Fix deterministic tie breaks throughout. The proof for many isolated retentions uses \(\min(I_x,k)\) in \(F\) and is unchanged since \(k\ge L/7\). The small-list quantile follows directly because some retained site is within \(b\) of \(y\).

For exact success, strengthen (A) to \(\|y-z\|\le b/4\). Keep the conditional good-peak, interpolation and pilot events in its proof, and postpone the fresh fit noise. Condition on the path and pilot. The stencil and graph projection are now fixed. Use unscaled projection coordinates \(u\) and write \(u_i,u_z\) for the stencil and candidate coordinates. Let \(Q\) be the polynomial interpolating the true values at the stencil. The interpolation bound and bounded inverse in MANIFOLD §4 yield \(\|\nabla Q(u_z)\|\le C b\), because the true gradient there is \(O(s)=O(b)\). The candidate lies in the fitting neighborhood by the pilot estimate. Require the independent fresh averaged errors \(e_i\) to satisfy
\[
 |e_i+\nabla Q(u_z)\cdot(u_i-u_z)|\le\epsilon_1 h^\nu
 \quad\text{for every stencil site }i.
\]
Each shift is \(O(bh)=O(h^\nu)\), each standard deviation is comparable to \(h^\nu\), and the number of sites is fixed. For fixed \(\epsilon_1>0\) this costs only a constant factor in conditional probability. These shifts define an event for the proof and require no knowledge of \(f\) in the policy. Polynomial reproduction of the linear correction and the normalized interpolation inverse give \(\|\nabla\widehat f(u_z)\|\le C\epsilon_1 b\).

The fitted polynomial is also uniformly strongly concave throughout the enlarged projected box. To see this, take the quadratic Taylor polynomial of \(\phi_z\) at \(u_z\) with its value and linear coefficients replaced by those of \(f\) there. At the stencil sites its difference from the observed averages is \(O(\epsilon_0 h^2+h^3+h^\nu)\), by the \(C^2\) bound on \(f-\phi_z\), uniform smoothness of \(\phi_z\) in the finite chart family, and the fresh noise event. Since the fit reproduces quadratics, the bounded normalized inverse gives an unscaled Hessian difference \(O(\epsilon_0+h+h^{\nu-2})\) everywhere in the box. Choose \(\epsilon_0\) sufficiently small using the fixed geometric inverse bounds before the conditional small-ball step in (A). The constants multiplying \(h^{\nu-2}\) may then depend on the resulting good-peak probability. The quadratic's Hessian is uniformly negative definite, so the claim follows for large \(T\).

Comparing \(\widehat f(y)\ge\widehat f(z)\) along the projected segment gives \(\|y-z\|\le C\epsilon_1 b\) by strong concavity and the chart's uniform Lipschitz bound. Fix \(\epsilon_1\) small enough for the strengthened (A). All retained sites as close to \(y\) as \(z\) are in \(B(z,b/2)\), which contains at most \(k\) retentions. Hence \(z\) is reported even in a tie. The same disjoint summation proves the rate without any private coins.
