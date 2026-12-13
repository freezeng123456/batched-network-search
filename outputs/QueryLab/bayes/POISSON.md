# Gaussian mass of the best Voronoi cells on a flat torus

## Statement

Fix \(m\ge2\). Let \(U_1,\ldots,U_N\) be iid uniform sites on \(\mathbb T^m=\mathbb R^m/\mathbb Z^m\), independent of \(X\). Suppose \(b\to0\) and \(n=Nb^m\to\infty\). Write \(r=N^{-1/m}\), so \(r/b=n^{-1/m}\to0\). Let \(M,\Sigma\) range over compact sets of positive definite symmetric matrices, with all eigenvalues in \([\alpha,\beta]\subset(0,\infty)\). For each \(M\) use the periodic distances
\[
 d_M(x,u)^2=\min_{k\in\mathbb Z^m}(x-u+k)^\top M(x-u+k).
\]
Let \(I_M(x)\) be the nearest site index, breaking ties by index, and \(V_i(M)\) its cells. Let \(p_i(h,\Sigma,M)\) be the probability of \(V_i(M)\) under the wrapped Gaussian with center \(X+bh\) and covariance \(b^2\Sigma\), where \(|h|\le B<\infty\). Denote the sum of the largest \(K\) masses by \(P_K\), with \(P_0=0\).

Adjoin the origin to a unit-intensity homogeneous Poisson process in \(\mathbb R^m\). Let \(W\) be the volume of the Euclidean Voronoi cell of this added point, the typical Palm cell. Write \(\phi_m\) for the standard Gaussian density and put
\[
 F_m(t)=\int_{\mathbb R^m}\mathbb E[(W\phi_m(z)-t)_+]\,dz,\qquad
 H_m(x)=\inf_{t\ge0}\{F_m(t)+xt\}.
\]
Then
\[
 \boxed{\quad
 \mathbb E\sup_{\substack{|h|\le B,\ \Sigma,M\\ K\in\{0,\ldots,N\}}}
 \left|P_K(h,\Sigma,M)-
 H_m\!\left(\frac{K}{n\sqrt{\det\Sigma}}\right)\right|\ \longrightarrow\ 0 .
 \quad} \tag{1}
\]
The parameters and \(K\) can depend jointly on the cloud and any other observations. Tight \(|h|,\|\Sigma\|,\|\Sigma^{-1}\|,\|M\|,\|M^{-1}\|\) suffice by truncation. The error is absolute. In particular (1) by itself gives no relative equivalent for \(K/n\to0\).

## Palm volume and the limiting profile

Let \(W_R(M)\) be the volume of the added point's \(M\)-cell intersected with the Euclidean ball \(B(0,R)\) in the Poisson model. As \(R\to\infty\) it increases to \(W_\infty(M)\). The map \(x\mapsto (\det M)^{-1/(2m)} M^{1/2}x\) has determinant one. It preserves the law of the Poisson process by the independent Poisson counts on disjoint sets, and turns the distances into Euclidean ones up to a common scale. Hence \(W_\infty(M)\) has law \(W\). With \(\kappa_m=|B(0,1)|\), the probability that \(x\) belongs to the added point's Euclidean cell is \(\exp(-\kappa_m |x|^m)\), since \(B(x,|x|)\) must be empty. Thus
\[
 \mathbb E W=\int_{\mathbb R^m}e^{-\kappa_m |x|^m}\,dx=1.
\]
Also \(W>0\) almost surely, and \(W\) has unbounded support since an empty ball of radius \(2R\) about zero ensures \(W\ge\kappa_m R^m\).

It follows that \(F_m\) is continuous, \(F_m(0)=1\), and \(F_m(t)\downarrow0\). For \(t>0\),
\[
 -F_m'(t)=C_m(t)=\int_{\mathbb R^m}\Pr(W\phi_m(z)>t)\,dz.
\]
Indeed each positive level of \(w\phi_m\) has zero Lebesgue measure for every finite \(w>0\), and the integrand at thresholds above \(t/2\) is bounded by \(2\phi_m(z)/t\). Thus \(C_m\) is continuous. It decreases strictly from infinity to zero by positivity, unbounded support and the strictly decreasing radial density. For \(x>0\) the unique minimizing threshold solves \(C_m(t)=x\), giving \(H_m'(x)=t>0\) by comparing the infima at adjacent arguments. Hence \(H_m\) is strictly concave, increases to one and is continuous at zero with \(H_m(0)=0\) by first fixing a large threshold. No density assumption on \(W\) is needed.

## A local law for fixed parameters

Condition on \(X\) and translate it to zero. Write \(s=\sqrt{\det\Sigma}\),
\[
 f(z)=s^{-1}\phi_m(\Sigma^{-1/2}(z-h)),\qquad
 G_N(t)=\frac1n\sum_{i=1}^N(np_i-t)_+ .
\]
For now fix \(h,\Sigma,M,t\) with \(t\ge0\). We show \(G_N(t)\to F_m(st)\) in \(L^1\). Use the principal cube for lifts. For fixed \(A,R>0\) restrict to nuclei \(z_i=U_i/b\) in \(B(0,A)\), and replace \(p_i\) there by the mass \(p_i^R\) of \(V_i(M)\cap B(U_i,Rr)\), using ordinary torus balls. Denote the resulting sum by \(G_N^{A,R}(t)\). Put
\[
 D_i^R=N|V_i(M)\cap B(U_i,Rr)|\le\kappa_m R^m .
\]
Uniformly on the restricted nuclei,
\[
 np_i^R=D_i^R f(z_i)+o(1).
\]
In fact the Gaussian density multiplied by \(b^m\) at \(by\) is \(\sum_{k\in\mathbb Z^m}f(y+k/b)\), equal to \(f(y)+o(1)\) uniformly on bounded \(y\) by Gaussian tails. On the clipped cell \(|y-z_i|\le Rr/b=o(1)\). The scaled volume is \(D_i^R/n\). The expected restricted count is \(n\kappa_m A^m\), so the replacement costs \(o(1)\) in mean in the normalized sum.

Let \(D=\sqrt{\beta/\alpha}\). A point within \(Rr\) of the nucleus can be won only by sites within \(DRr\) of that point in Euclidean distance. Consequently \(D_i^R\) is determined by the other sites within \((1+D)Rr\) of \(U_i\). In these fixed-radius neighborhoods in units of \(r\), all relevant lifts are Euclidean for sufficiently large \(N\). Conditional on \(U_i=bz\), the count of other sites there has law \({\rm Bin}(N-1,v/N)\) with \(v=\kappa_m((1+D)R)^m\), and the rescaled positions given the count are iid uniform in the radius-\((1+D)R\) ball. The count probabilities converge at each integer to those of \({\rm Pois}(v)\), with uniformly small tails by the bounded first moment. Thus the conditional expectation of any bounded measurable function of \(D_i^R\) converges to the corresponding expectation for \(W_R(M)\).

Likewise, condition on two nuclei \(bz,bz'\) for distinct fixed \(z,z'\in B(0,A)\). Their local neighborhoods are disjoint eventually since \(b/r\to\infty\). Neither nucleus enters the other's neighborhood. The two counts among the remaining \(N-2\) have multinomial probabilities with cell probabilities \(v/N,v/N,1-2v/N\). For fixed counts \(j,k\), these probabilities converge to \(e^{-2v}v^{j+k}/(j!k!)\). The position samples conditional on the counts are independent across the two balls. This proves the corresponding two-mark limit with independent copies of \(W_R(M)\).

Apply these facts to \(g_z(d)=(df(z)-t)_+\), bounded for \(d\le\kappa_m R^m\). The mean of the replaced sum tends to
\[
 J_{A,R}(t)=\int_{|z|\le A}\mathbb E\,g_z(W_R(M))\,dz
\]
because \(Nb^m/n=1\). In its second moment the diagonal is \(O_{A,R}(1/n)\). The off-diagonal integral over \(B(0,A)^2\) has prefactor \(N(N-1)b^{2m}/n^2\to1\) and tends to \(J_{A,R}(t)^2\) by the two-mark limit and bounded convergence away from the null diagonal. This gives \(L^1\) convergence of \(G_N^{A,R}(t)\) to \(J_{A,R}(t)\).

The omitted contribution satisfies
\[
 0\le G_N(t)-G_N^{A,R}(t)\le 1-G_N^{A,R}(0)
\]
by positivity and the unit Lipschitz bound for the positive part. As \(A,R\to\infty\), \(J_{A,R}(0)\to1\) and
\[
 J_{A,R}(t)\to\int_{\mathbb R^m}\mathbb E[(Wf(z)-t)_+]\,dz
 =F_m(st),
\]
by monotone convergence and the change of variables \(z=h+\Sigma^{1/2}y\). This proves the claimed fixed-parameter limit. There is no need for a global bound on the largest cell.

## Stability under adaptive changes of metric

Let \(\mu_{h,\Sigma}\) denote the wrapped Gaussian. For \(R\ge1\) fixed and \(N\) sufficiently large, we claim
\[
 \mathbb E\sup_{\substack{h,\Sigma,M,M'\\\|M-M'\|_{\rm op}\le\delta}}
 \mu_{h,\Sigma}\{x:I_M(x)\ne I_{M'}(x)\}
 \ \le\ C\left(e^{-cR^m}+\delta R^{2m}\right). \tag{2}
\]
Constants depend only on \(m,\alpha,\beta,B\). The bound holds with the supremum inside the expectation. This placement matters for a metric fitted to the cloud.

The densities are bounded by the periodization of \(b^{-m}g(x/b)\) where
\[
 g(z)=C_0\exp[-(|z|-B)_+^2/(2\beta)] .
\]
Write this envelope as \(e_b(x)\). Its integral is bounded independently of \(b\). The integral of \(e_b^*(u)=\sup_{|x-u|_{\mathbb T}\le Rr}e_b(x)\) is also bounded independently of \(R,b,N\) once \(Rr/b\le1\), by using \(B+1\) in the same envelope.

At points \(x\) with no site within Euclidean distance \(Rr/D\), charge \(e_b(x)\) in full. The expected charge is at most \(Ce^{-\kappa_m(R/D)^m}\) by the binomial void probability at each fixed \(x\). Else all winning lifts under all allowed metrics are within \(Rr\) of \(x\). For large \(N\), \(4Rr<1\) and the relative lift of each competing pair \(u,v\) at distance at most \(2Rr\) is unique.

If \(u\) wins at \(M\) and \(v\ne u\) wins at \(M'\), the two linear comparisons in these lifts have opposite weak signs. Writing \(a=(u+v)/2\), \(d=v-u\), we obtain
\[
 |(x-a)^\top M d|\le\delta |x-a||d|\le\delta Rr |d|.
\]
Since \(|Md|\ge\alpha |d|\), such \(x\) lie in a slab of half-width \(\delta Rr/\alpha\) through \(a\). Its intersection with \(B(u,Rr)\) has volume at most \(C\delta(Rr)^m\), uniformly even for nearly coincident sites. **Take this volume bound before optimizing over metrics.** The slab orientation can depend on the cloud. For every allowed choice the total mass of all such switches is bounded by the same quantity
\[
 C\delta (Rr)^m \sum_{i\ne j}e_b^*(U_i)
 \mathbf 1\{|U_i-U_j|_{\mathbb T}\le 2Rr\}.
\]
Its expectation is at most \(C\delta (Rr)^m N(N-1)(2Rr)^m\int e_b^*\le C'\delta R^{2m}\) by independence. This proves (2). The same-index coupling gives
\[
 \sum_i |p_i(h,\Sigma,M)-p_i(h,\Sigma,M')|
 \le 2\mu_{h,\Sigma}\{I_M\ne I_{M'}\}.
\]
In particular any \(o_p(1)\) perturbation in the metric on these compact sets changes the entire mass vector by \(o_p(1)\) in \(\ell^1\). The slab normal is \(Md\) and uses only the first metric. Thus for a fixed realization and one base \(M\), the very same union of slabs and uncovered region also bounds disagreement if the second metric is chosen separately at each \(x\) within \(\delta\) of \(M\). This remains valid for a random perturbation coupled to the Gaussian point. If the proximity or eigenvalue bounds fail on an event, add its probability to the disagreement bound.

## Uniformity and ranking

For fixed \(M\), changing \(h,\Sigma\) changes the vector in \(\ell^1\) by at most the \(L^1\) difference of the two lifted Gaussian densities, bounded by \(C(|h-h'|+\|\Sigma-\Sigma'\|_{\rm op})\). Indeed the derivatives of \(f\) along the segment are bounded by \(C(1+|z|^2)g(z)\), and wrapping and partitioning contract \(L^1\). For any \(t\), changing the masses changes \(G_N(t)\) by at most their \(\ell^1\) difference. The suprema are measurable since for distinct sites a fixed metric has ties only on a null union of bisectors, so the integrated masses and disagreement probabilities are continuous in the parameters by dominated convergence.

For a fixed parameter triple, the \(L^1\) convergence holds uniformly in \(t\ge0\) by monotonicity, a finite grid on a compact interval and the vanishing tail of the continuous limit. The functions \(F_m(st)\) vary continuously with \(s\) in supremum norm over \(t\ge0\), by the same compact interval and tail argument with \(s\) bounded away from zero. Take finite parameter nets of mesh \(\delta\). At their finitely many members the expected maximum error tends to zero. Off the net use (2) and the Gaussian bound. Sending \(N\to\infty\), then \(\delta\downarrow0\), then \(R\to\infty\), proves
\[
 \mathbb E\sup_{h,\Sigma,M,\ t\ge0}|G_N(t)-F_m(st)|\to0 .
\]
Finally the exact identity
\[
 P_K=\inf_{t\ge0}\{G_N(t)+(K/n)t\}
\]
follows by placing \(t\) between the \(K\)-th and \((K+1)\)-st largest scores \(np_i\), above all scores for \(K=0\) and at zero for \(K=N\). Replacing \(G_N(t)\) by \(F_m(st)\) costs at most the preceding supremum for every \(K\) simultaneously. Substituting \(u=st\) proves (1).
