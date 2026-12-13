Put \(h=T^{-1/(2\nu)},\ s=h^{\nu-1},\ d=sT^{-1/m}\). The optimal quantile is
\[
 \Theta(d^2)=\Theta(T^{-(\nu-1)/\nu-2/m})
\]
on the torus and in the dense regime. The threshold is \(N_*=d^{-m}=T^{1+m(\nu-1)/(2\nu)}\). The two spatial scales arise from locating the maximizer to accuracy \(s\), then spending a constant fraction of the queries covering that neighborhood.

Write \(x\) for the continuous maximizer and use torus distance. Almost surely there exist \(0<a\le B<\infty\) such that
\[
 a|y-x|^2\le f(x)-f(y)\le B|y-x|^2
 \qquad\text{for every }y.
\]
This follows locally by Taylor expansion and elsewhere by compactness and uniqueness. Thus any best cloud point \(x_N\) satisfies \(|x_N-x|=O_p(N^{-1/m})\) by independence and the empty-ball probability at \(x\). Indeed, for small \(t\) that probability is \((1-v_m t^m)^N\), with \(v_m\) the unit ball volume, and \(|x_N-x|\) is at most \(\sqrt{B/a}\) times the nearest-site distance. These bounds hold simultaneously for every maximizing cloud point.

### Local regularity

For deterministic \(u\downarrow0\) and fixed \(L\),
\[
 \sup_{|y-x|\le Lu}\|D^2f(y)-D^2f(x)\|=O_p(u^{\nu-2}).
\]
Indeed the variance of any Hessian component increment at distance \(t\le1\) is bounded by
\[
 C\sum_{j\ne0}|j|^4\lambda_j\min(1,t^2|j|^2)\le Ct^{2(\nu-2)}
\]
by splitting at \(1/t\) and summing in shells. Fourier differentiation in mean square is valid by the finite fourth spectral moment and agrees with the path derivatives.

Cover by \(O(u^{-m})\) balls of radius \(u\) with deterministic centers \(z\). On \(\|D^2 f\|_\infty\le M\), a ball containing \(x\) has \(|\nabla f(z)|\le Mu\), of probability \(O_M(u^m)\) since the gradient covariance is positive definite by the coordinate frequencies. Conditional on any such gradient value, the expected supremum of absolute Hessian increments from \(z\) within \((L+1)u\) is \(O_{M,L}(u^{\nu-2})\). In fact Gaussian regression bounds the mean increments by Cauchy-Schwarz using the fixed inverse gradient covariance, and centered increment variances only decrease. On successive dyadic grids in an enclosing cube about \(z\), starting at \(z\), the expected largest absolute centered child-parent difference at level \(k\ge0\) is at most \(C_L u^{\nu-2}2^{-k(\nu-2)}\sqrt{k+1}\) by the Gaussian maximum bound over \(O_m(2^{km})\) pairs. Sum and use continuity. Consequently for each center the probability of both a gradient of norm at most \(Mu\) and a supremum exceeding \(K u^{\nu-2}\) is at most \(C_{M,L}u^m/K\) by conditional Markov inequality. Summing over centers and using the triangle inequality bounds the probability of exceeding \(2K u^{\nu-2}\) in the displayed claim by \(\Pr(\|D^2 f\|_\infty>M)+C_{M,L}/K\). Take \(M\) large, then \(K\) large. It also holds for tight random multiples of \(u\) as radii by truncation.

### Locating and visiting

Use \(u=h\) for the torus and \(u=\max(h,N^{-b})\) for the cloud, with \(1/[m(\nu-1)]<b<1/m\). The cloud covering radius is \(o_p(u)\) by partition into cubes of side comparable to \((C\log N/N)^{1/m}\) and a union bound for large \(C\). In particular all dyadic cells down to side comparable to \(u\) are occupied with high probability.

Obtain a pilot \(z\) within \(O_p(u)\) of \(x\). Starting at the whole torus and halving side length down to \(r\in[u,2u)\), evaluate one representative per active cell of side \(r\) (a cloud site when required), averaging \(\lceil C r^{-4}\log T\rceil\) fresh observations. Keep cells within \((\log T)r^2\) of the largest estimated value and activate their children. At the last level take the highest estimated representative. Abort to arbitrary play for missing representatives or if this stage would exceed \(T/4\) observations. With high probability all attempted errors are bounded by \(r^2\) by conditional Gaussian tails and a union bound over at most \(T\) attempted averages, taking \(C>4\). Conditional on the function, cloud and history preceding each batch, its design is fixed and the new noise is independent standard normal. The cell containing \(x\) then survives inductively when \(mB+2\le\log T\). All retained representatives are within \(r\sqrt{(mB+2+\log T)/a}\) of \(x\). Consequently, on fixed high-probability bounds for \(B,1/a\), cell counts per level are \(O((1+\log T)^{m/2})\) by volume, so the cap cannot bind for large \(T\) since \(u^{-4}\le T^{2/\nu}\). The last winner has gap at most \((mB+2)r^2\), giving the claim.

Use another \(\lfloor T/4\rfloor\) observations divided evenly up to rounding over sites at offsets from \(z\) equal to \(u\) times
\[
 0,\quad \pm e_i,\quad e_i+e_j\quad(i<j),
\]
snapped to nearest cloud points if needed. Fit a quadratic by interpolation of the fresh averages. Use local lifts around \(z\), which include \(x\) with high probability. In rescaled coordinates \((y-z)/u\) this stencil determines every coefficient by differences, so its inverse matrix remains bounded under the \(o_p(1)\) perturbations with high probability. Taylor expansion at \(x\) has value errors \(O_p(u^\nu)\) throughout this stencil by local regularity, while noise errors are \(O_p(T^{-1/2})=O_p(u^\nu)\). Thus relative to that Taylor polynomial the fitted coefficients in rescaled coordinates differ by \(O_p(u^\nu)\). In original coordinates its Hessian differs from \(D^2f(x)\) by \(O_p(u^{\nu-2})\) and its gradient at \(x\) is \(O_p(u^{\nu-1})\) since the rescaled location is tight. Its vertex \(w\), reduced modulo the torus, therefore satisfies
\[
 |w-x|=O_p(u^{\nu-1})
\]
by almost sure negative definiteness and tightness of the inverse. Use arbitrary fallback on singular or nonconcave fits.

For the torus or \(N/N_*\to\infty\), \(u=h\) eventually since \(N_*^{-b}=T^{-b}h^{bm(\nu-1)}=o(h)\). Cover the cube of radius \(As\) around \(w\) by a regular grid of at most \(\lfloor T/2\rfloor\) points with mesh \(O_A(d)\), visiting these or their nearest cloud sites. For fixed sufficiently large \(A\), with probability exceeding \(0.95\) eventually some grid point is within \(O_A(d)\) of \(x\). Snapping increases the resulting distance bound to at most twice that distance plus the nearest-cloud distance at \(x\), which is \(o_p(d)\). Truncating \(B\) gives the quantile upper bound.

If \(N/N_*\to0\), visit the \(\lfloor T/2\rfloor\) closest sites to \(w\). Both \(w\) and \(x_N\) are within \(o_p((T/N)^{1/m})\) of \(x\) since \(N^{-b(\nu-1)}=o(N^{-1/m})\) and \(Ns^m=o(T)\). All sites as close to \(w\) as \(x_N\) therefore lie with high probability in a ball about \(x\) of radius \(\epsilon_T(T/N)^{1/m}\) for some deterministic \(\epsilon_T\downarrow0\). Its expected count is \(O(\epsilon_T^m T)\) by independence, so Markov inequality shows that fewer than \(\lfloor T/2\rfloor\) sites lie in this ball with high probability. This proves success even though \(w\) depends on the cloud.

### Adaptive converse

We show uniformly over algorithms that the probability of visiting within \(\delta d\) of \(x\) becomes arbitrarily small for sufficiently small fixed \(\delta\) and large \(T\).

Use a regular torus grid of centers \(z\) of spacing comparable to \(h\) with covering radius at most \(h\). Define smooth periodized bumps
\[
 b_{zi}(y)=c h^\nu \phi_i((y-z)/h),\qquad
 \phi_i(v)=v_i\chi(v),
\]
where \(\chi=1\) on radius 3 and vanishes outside radius 4. For small fixed \(c>0\) one can write in law
\[
 f=g+\sum_{zi}Z_{zi} b_{zi}
\]
with independent standard normals and independent centered Gaussian residual \(g\). Indeed for any coefficient array \(q\) the sum with coefficients \(q\) has integer Sobolev norm of order \(k\) bounded by \(C_k c h^{\nu+m/2-k}\|q\|_2\) by scaling and bounded overlap. Each derivative of order \(\ell\le k\) of one bump has \(L^2\) norm at most \(C_k c h^{\nu+m/2-\ell}\), and at each point the square of a sum of weighted derivatives is bounded by a fixed multiple of their sum of squares. Parseval gives the asserted norm estimate. Hölder interpolation of Fourier sums between adjacent integers gives norm at order \(m/2+\nu\) at most \(Cc\|q\|_2\) using squared weights \(1/\lambda_j\). Taking \(Cc\le1\), Fourier Cauchy-Schwarz against any finite signed sum of evaluations bounds the sum of squared evaluations of this functional on the bumps by its variance under \(f\) (maximize over unit \(q\)). Hence residual covariance is positive semidefinite. Take the sum process on a countable dense set. Its law there is that of the original process, so almost surely it extends uniquely to a \(C^2\) path. Subtracting the finite smooth bump sum gives a \(C^2\) residual determined by the residual on the dense set, retaining independence.

Choose a measurable maximizer of \(g\) (e.g. recursively choose the first closed dyadic subcell attaining the maximum) and nearest center \(z\) using only \(g\). With high probability \(|x-z|\le2h\), since the perturbation sup norm is \(O_p(h^\nu\sqrt{\log(1/h)})=o_p(h^2)\) by Gaussian maxima and bounded overlap, and the quadratic gap applies to \(f\). Reveal for the analysis everything in the decomposition except \(Z=(Z_{zi})_{i=1}^m\) at this selected center. Conditional on \(g\) the selected index is fixed, so given all this information \(Z\) remains standard normal. Write \(F\) for the revealed sum including \(g\).

Compare with a null experiment giving noisy values of \(F\) while keeping the same latent variables, independent coins and any cloud. Condition on all these variables, including \(Z\). The likelihood ratio of actual to null responses has null second moment at most
\[
 \exp(C T h^{2\nu}|Z|^2)=\exp(C|Z|^2)
\]
by iterating the conditional Gaussian shift second moment, since each query is predictable and each shift bounded by \(Ch^\nu|Z|\).

On \(|x-z|\le2h,\ \|D^2f\|_\infty\le M\), a query \(y\) within \(\delta d\) of \(x\) must satisfy
\[
 |\nabla F(y)+cs Z|\le M\delta d
\]
by the linear bump region and stationarity at \(x\). Here \(\delta d<h\) eventually, so we can differentiate the selected bumps at \(y\) in the linear region. Under the null, integrating out \(Z\), the queries and \(F\) are independent of the selected vector, so the probability of any such inequality is at most \(C T(M\delta d/s)^m=C(M\delta)^m\) by bounded normal density. Writing \(E\) for existence of such an inequality and \(D\) for the response likelihood ratio, Cauchy-Schwarz gives
\[
 \Pr_{\rm actual}(E,\ |Z|\le M)
 \le \big(\mathbb E_{\rm null}[D^2 \mathbf 1_{\{|Z|\le M\}}]\Pr_{\rm null}(E)\big)^{1/2}
 \le C_M\delta^{m/2}.
\] The excluded events have arbitrarily small probability for large \(M\) then large \(T\), proving the assertion.

Finally truncate \(a\) away from zero with high probability. The assertion gives a continuous gap at least a fixed multiple of \(d^2\) with probability exceeding one half. In the dense regime the benchmark adjustment is \(o_p(d^2)\), giving the same quantile lower order, and exact success probability vanishes. Indeed it is bounded by the probability of a visit within \(\delta d\) of \(x\) plus the probability that some maximizing cloud point is farther than \(\delta d\) from \(x\). Take the limit superior for each fixed \(\delta>0\), then send \(\delta\) to zero.
