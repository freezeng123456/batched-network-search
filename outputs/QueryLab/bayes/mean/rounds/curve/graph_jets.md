# Derivative estimates and inverse curvature on a finite metric graph

Let \(\Gamma\) be a fixed finite compact metric graph with positive edge lengths, equipped with length measure and the nonnegative Kirchhoff Laplacian \(L=-d^2/dr^2\). Coordinates \(r\) on incident edge ends point away from the vertex. A loop contributes two ends. Take a centered Gaussian field with covariance operator
\[
 A^{-s},\qquad A=I+L,\qquad s=\nu+1/2,\qquad
 2<\nu<3,\qquad \alpha=\nu-2.
\]
We use its continuous version. Constants can depend on the graph and \(\nu\). All statements concern the length-carrying graph, with no isolated vertices.

**Conclusions.** There is an edgewise \(C^2\) version with continuous \(H=f''\) across vertices and \(\|H(x)-H(y)\|_{L^2(\Omega)}\le C d_\Gamma(x,y)^\alpha\) within each component. On the closed half of an edge measured from a vertex of degree at least two, the covariance matrix of \((f',H)\) lies between \(cI\) and \(CI\). There are localized unit-slope functions of RKHS norm \(O(h^{1-\nu})\) uniformly on these halves, including at the vertex. For some \(\epsilon>0\),
\[
 \mathbb E\sum_{x\in\arg\max_\Gamma f}|H(x)|^{-1-\epsilon}<\infty. \tag{1}
\]
This includes maxima at leaves. Nonleaf vertices almost surely cannot maximize. The proof of (1) adapts [the interval argument](leaf_persistence.md) without an assumption of independence between edges.

For context, [Bolin, Simas and Wallin, §2 and Proposition 11](https://arxiv.org/pdf/2205.06163#page=22) give the Kirchhoff derivative conditions for graph Whittle–Matérn fields. Their operator exponent on the left of the white-noise equation is \(s/2\). [Awadelkarim, Bolin and Simas, §§4–5](https://arxiv.org/pdf/2512.13308) treat uniform eigenfunction bounds and fractional power domains in greater generality. The elementary estimates below suffice here.

## 1. Upper bounds from trigonometric eigenfunctions

The quadratic form of \(L\) is \(\sum_e\int_e |u'|^2\) on edgewise \(H^1\) functions continuous at the vertices. The form domain embeds compactly into \(L^2(\Gamma)\) by edgewise compactness. Let \((k_j^2,\phi_j)\) be a real orthonormal eigensystem, repeated with multiplicity. Dropping vertex continuity enlarges the form domain to the direct sum of Neumann intervals. Min-max therefore gives
\[
 \#\{j:k_j\le K\}\le \sum_e (1+\lfloor K\ell_e/\pi\rfloor).
\]
For \(k_j>0\), on each edge \(\phi_j=a\cos(k_j r)+b\sin(k_j r)\) with \(a^2+b^2\le C\). Indeed the least eigenvalue of the two-function Gram matrix is \(\ell_e/2-|\sin(k_j\ell_e)|/(2k_j)\), bounded below away from zero for large frequencies. There are finitely many other positive frequencies. The zero modes are constant on components.

Put \(w_j=k_j^4(1+k_j^2)^{-s}\). For \(k_j\ge1\) this is comparable to \(k_j^{-1-2\alpha}\). Summing on dyadic frequency bands below and above \(1/u\) gives, for \(0<u\le1\),
\[
 \sum_j w_j<\infty,\qquad
 \sum_j w_j\min\{(k_j u)^2,1\}\le C u^{2\alpha}. \tag{2}
\]
In fact a band starting at \(K\ge1\) contributes at most \(C K^{-2\alpha}\min\{(Ku)^2,1\}\) to the latter sum.

Use the Gaussian series \(f=\sum_j (1+k_j^2)^{-s/2}Z_j\phi_j\) with independent standard normal coefficients. The series and its first two derivatives converge in mean square pointwise with uniformly bounded variances. Since \(\phi_j''=-k_j^2\phi_j\), (2) bounds the variance of a second derivative increment along an edge by \(C |x-y|^{2\alpha}\). The same bound for graph distance follows by bounding the oscillation of \(\phi_j\) along a shortest path by \(C\min(k_j d_\Gamma(x,y),1)\). Gaussian moments and Kolmogorov continuity give a version of \(H\) Hölder continuous for every exponent below \(\alpha\). Integrating it twice on each edge using the initial data of the series recovers \(f\) in mean square, hence gives the claimed version. The identities at finitely many endpoints hold by mean-square limits. Thus \(f,H\) are continuous and the outgoing slopes sum to zero at every vertex.

## 2. Localized functions including at a junction

The RKHS \(\mathcal H\) is \(D(A^{s/2})\) with norm \(\|A^{s/2}g\|_{L^2(\Gamma)}\), by the series. In particular for any linear combination \(F\) of values and derivatives through order two,
\[
 |Fg|\le \|Ff\|_{L^2(\Omega)}\|g\|_{\mathcal H}. \tag{3}
\]
This is coefficient Cauchy–Schwarz. The same tail estimate with the uniformly convergent variance sums justifies pointwise differentiation of the RKHS expansion.

A smooth edgewise function lies in \(D(A^2)\) if its values and second derivatives agree at each vertex and its outgoing first derivatives and outgoing third derivatives separately sum to zero. This follows by applying the Kirchhoff domain condition to \(g\) and \(Ag\). Suppose such a function has support of length \(O(h)\) and satisfies \(\|g^{(m)}\|_\infty\le C h^{p-m}\) for \(0\le m\le4\), \(0<h\le1\). Spectral Hölder gives
\[
 \|g\|_{\mathcal H}\le
 \|g\|_2^{1-s/4}\|A^2g\|_2^{s/4}
 \le C(h^{p+1/2})^{1-s/4}(h^{p+1/2-4})^{s/4}
 = C h^{p-\nu}. \tag{4}
\]
Here the norms on the right are on the graph.

Fix a smooth cutoff \(\rho=1\) on \([-2,2]\), supported in \((-3,3)\). Take \(h\le h_0=\min(1,\min_e\ell_e/20)\). Fix a target \(x\in[0,\ell_e/2]\) measured from a vertex \(v\) of degree at least two. Construct three functions \(g_p\), \(p=0,1,2\), equal on the target edge within distance \(h\) in its coordinate to \((r-x)^p/p!\).

* When \(x\ge 2h\), multiply these polynomials by \(\rho(2(r-x)/h)\) on the edge and extend by zero.
* When \(x<2h\), assign \(a_i=1\) on the target end, \(-1\) on any other end at \(v\), and zero on the rest. On each such end use
\[
 (g_0,g_1,g_2)_i(r)=\rho(r/(2h))\left(1,\ a_i r-x,\ r^2/2-xa_i r+x^2/2\right),
\]
and use zero elsewhere. The end neighborhoods are disjoint except at the vertex, including on a loop.

The common constants and common quadratic coefficients give agreement of values and curvatures. The linear coefficients sum to zero, and the third derivatives vanish near the vertex. These functions obey (4), vanish outside \(B_\Gamma(x,8h)\), and have \(g_p^{(m)}(x)=\mathbf 1_{m=p}\) for \(0\le m\le2\) along the target edge. In particular \(g_1\) has sup norm \(O(h)\), unit slope and zero curvature at the target, and norm \(O(h^{1-\nu})\). If a slope function vanishing at the vertex is wanted, use \(g_1+xg_0\) in the second case. A restriction to the single target end at \(x=0\) would violate Kirchhoff.

The slope cost is sharp under this support constraint. The point \(y=x+9h\) exists on the edge and has graph distance \(9h\) from \(x\), since any route bypassing the segment via opposite endpoints has length at least \(\ell_e-9h>9h\). A function \(g\) with that support has \(g'(y)=g''(y)=0\). By (3) and §1,
\[
 |g'(x)|\le\int_x^y |g''(r)-g''(y)|\,dr
 \le C\|g\|_{\mathcal H}h^{1+\alpha}.
\]
Unit slope thus requires norm at least \(c h^{1-\nu}\).

Taking \(h=h_0\) in (3) and testing any linear combination of \(f,f',H\) against these three functions bounds its standard deviation below by a fixed positive constant times the largest absolute coefficient. This proves uniform positive definiteness even for the three coordinates at one point. Interior points elsewhere have the same conclusion on compact subintervals by ordinary interior cutoffs. A nonleaf maximum would require all outgoing slopes to be nonpositive, hence all zero by Kirchhoff, which has probability zero. At a leaf the first derivative vanishes identically at the vertex, so a uniform lower bound for this pair extending to a leaf is false.

## 3. The local law at a leaf

Use distance from a leaf as coordinate on its incident edge. Each eigenfunction there has exactly the form \(c_j\cos(k_j r)\), \(|c_j|\le C\), by Neumann. Set
\[
 B=H(0),\quad D_x=f'(x)/x,\quad
 V_t=t^{-\nu}\big(f(t)-f(0)-t^2 B/2\big),\quad
 b(z)=1/2-(1-\cos z)/z^2.
\]
For positive frequencies the coefficients of \(B,D_x,H(x),V_t\) against \(\sqrt{w_j}c_j Z_j\) are respectively
\[
 -1,\quad -\operatorname{sinc}(k_j x),\quad -\cos(k_j x),\quad
 t^{-\alpha} b(k_j t).
\]
Here \(\operatorname{sinc}z=\sin(z)/z\) with continuous extension at zero. All four variables annihilate zero modes. The functions \(1-\operatorname{sinc}z,\ \cos z-\operatorname{sinc}z,\ b(z)\) are bounded by \(C\min(z^2,1)\) in absolute value. Hence (2) gives
\[
 \|D_x-B\|_2+\|H(x)-D_x\|_2\le C x^\alpha,
 \qquad \|V_t\|_2\le C,
\]
\[
 |\mathbb E V_u V_t|\le C(u/t)^\alpha\quad(0<u\le t),\qquad
 |\mathbb E V_tD_x|+|\mathbb E V_t B|\le C t^\alpha. \tag{5}
\]
Here and below \(\|\cdot\|_2\) for random variables denotes standard root mean square. For the cross-scale bound, keep the small-scale factor \(b(k_j u)\) and bound the other by a constant.

No lower spectral mass estimate for the \(c_j\)'s is needed. A cutoff equal to \(r^2/2\) near the leaf and zero away from it satisfies the conditions for (4), so (3) gives \(\|B\|_2>0\). Consequently \(\|D_x\|_2\asymp1\) for small \(x\). For \(\sigma_x^2=\operatorname{Var}(H(x)\mid f'(x))\), the upper bound on \(\|H(x)-D_x\|_2\) gives \(\sigma_x\le Cx^\alpha\). Test \(H(x)-aD_x\) for every \(a\) against an interior function equal to \((r-x)^2/2\) near \(x\) and supported in \((x/2,3x/2)\). Its evaluation is one and its norm is \(O(x^{2-\nu})\) by (4). Infimizing over \(a\) proves the lower bound. Similarly a smooth bump of height \(t^\nu\) at \(t\) supported in \((t/2,3t/2)\) has bounded norm and evaluates to one under \(V_t\). In summary, as \(x,t\downarrow0\),
\[
 p_{f'(x)}(0)\asymp x^{-1},\qquad
 \sigma_x\asymp x^\alpha,\qquad \|V_t\|_2\asymp1. \tag{6}
\]

## 4. Persistence on larger scales

Let \(P_U^\perp\) denote projection off the span of a Gaussian variable \(U\). Given \(D_x=0\), the joint law over \(t\) of \(t^{-\nu}(f(t)-f(x))\) equals that of
\[
 W_{t,x}=P_{D_x}^\perp\left[V_t-(x/t)^\nu V_x+
          \frac{t^2-x^2}{2t^\nu}(B-D_x)\right].
\]
This follows by subtracting a multiple of \(D_x\) before regression. From (5)–(6),
\[
 \|W_{t,x}-V_t\|_2\le C(t^\alpha+(x/t)^\alpha)
 \le Cx^{\alpha/4}\qquad(x^{3/4}\le t\le x^{1/4}).
\]
For the leaf itself condition on \(B=b_0\ne0\), writing \(x=|b_0|^{1/\alpha}\). The centered variables are then \(W_{t,x}=P_B^\perp V_t\) with error \(O(x^{\alpha/4})\) on the same scales. The constraints \(f(t)\le f(0)\) require
\[
 W_{t,x}\le -b_0/(2t^\alpha)-b_0\,\mathbb E[V_t B]/\mathbb E[B^2],
\]
whose thresholds have absolute value \(O(x^{\alpha/4})\).

In either case choose \(R>1\) large and \(t_j=x^{3/4}R^j\), \(0\le j<N=1+\lfloor\log(1/x)/(2\log R)\rfloor\). For small \(x\) all these sites lie on the incident edge. The standard deviations of \(W_{t_j,x}\) are bounded above and away from zero. After standardization, off-diagonal correlations are bounded in absolute value by \(C(R^{-\alpha|i-j|}+x^{\alpha/4})\). First choose \(R\) large and then \(x\) small so that \(2C/(R^\alpha-1)+CNx^{\alpha/4}<1/4\). The correlation eigenvalues lie in \([3/4,5/4]\), so the density is bounded by \((5/3)^{N/2}\) times the density of \(N\) independent \(N(0,5/4)\) variables. All standardized thresholds are at most \(Cx^{\alpha/4}\), hence the probability is at most \(q^N\), for any fixed \(\sqrt{5/3}/2<q<1\) and sufficiently small \(x\).

For \(\beta=\log(1/q)/(2\log R)>0\) these bounds give
\[
 \Pr(f(t_j)\le f(x)\ \forall j\mid f'(x)=0)\le x^\beta,\qquad
 \Pr(0\in\arg\max_\Gamma f\mid B=b_0)\le |b_0|^{\beta/\alpha}. \tag{7}
\]
In the second inequality the scales use \(x=|b_0|^{1/\alpha}\). Only finitely many comparisons on that edge were used. Uniform constants over leaves follow from finiteness. Integrating the second bound against the bounded density of \(B\) proves (1) for the finite set of leaves whenever \(0<\epsilon<\beta/\alpha\).

## 5. Interior global maxima

On compact subintervals of an open edge the derivative density is uniformly bounded by §2. Almost surely there is no simultaneous zero of \(f',H\) there. Indeed, on the event that the modulus of continuity of \(H\) at mesh width \(\delta\) is at most \(\eta\), a simultaneous zero forces some mesh point to have \(|f'|\le\eta\delta\). The union bound costs \(O(\eta)\). Send \(\delta\downarrow0\) and then \(\eta\downarrow0\), and exhaust by compacts.

Write \(M=\max_\Gamma f\). For \([a,b]\) inside an open edge, the sum in (1) over \((a,b)\) is bounded by the lower limit as \(z\downarrow0\) of
\[
 \frac1{2z}\int_a^b \mathbf 1_{\{|f'(x)|<z,\ M-f(x)\le z\}}
                |H(x)|^{-\epsilon}\,dx .
\]
Near a simple critical point which maximizes, change variables to \(u=f'(x)\). The deficit is \(O(u^2)\), and the Jacobian supplies \(1/|H|\). Disjoint neighborhoods give the bound for any finite subset. Apply Fatou. Near a leaf replace the deficit condition by \(E_{x,z}=\{f(t_j)-f(x)\le z\ \forall j\}\) from §4, using distance from that leaf as coordinate. Elsewhere take the sure event. For \(2\epsilon<1\), conditional Cauchy–Schwarz gives
\[
 \mathbb E[|H(x)|^{-\epsilon}\mathbf 1_{E_{x,z}}\mid f'(x)=u]
 \le C_\epsilon\sigma_x^{-\epsilon}\Pr(E_{x,z}\mid f'(x)=u)^{1/2}.
\]
The Gaussian negative moment estimate follows by scaling and using the bounded unit-variance density uniformly in its mean. At fixed \(x\) the probability converges to its value at \((u,z)=(0,0)\) by regression and the nonzero conditional variances from §4. Integrate against the derivative density over \(|u|<z\), divide by \(2z\), and use dominated convergence on the compact interval by §2. The resulting expected sum is bounded by
\[
 C_\epsilon\int_a^b p_{f'(x)}(0)\sigma_x^{-\epsilon}
           \Pr(E_{x,0}\mid f'(x)=0)^{1/2}\,dx.
\]
This integrand is bounded up to nonleaf endpoints. Near a leaf it is \(O(x^{-1-\alpha\epsilon+\beta/2})\) by (6)–(7). Choose \(0<\epsilon<\min(1/2,\beta/(2\alpha))\), or any \(0<\epsilon<1/2\) if there are no leaves. Monotone exhaustion and summation over the finitely many edges prove (1). The expected sum restricted to open-edge maximizers within distance \(d\) of leaves is \(O(d^{\beta/2-\alpha\epsilon})\), excluding the leaf atoms themselves.
