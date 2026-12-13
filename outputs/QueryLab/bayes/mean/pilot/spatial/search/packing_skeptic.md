# Sharp spatial approximation for a one-pilot Matérn search

## Conclusion and assumptions

Let \(X\) be a centered unit-variance stationary Gaussian field on \(\mathbb R^d\) with Matérn correlation \(\rho\), fixed \(\nu>0\) and distance measured in range units. A pilot is at \(o\), with \(T=X_o+\epsilon\). The list can use only \(T\) and randomness independent of the field and noise. Assume independent noise. The conditional result below takes Gaussian noise of variance \(\sigma^2\), including zero, with \(t=T/\sqrt{1+\sigma^2}\). The integrated result also holds for arbitrary independent noise.

Write \(M\) for the maximum at the finite set including the pilot and \(M_A\) for the maximum at the pilot and the \(k\) sites of list \(A\). Write \(G_A=M-M_A\). Apply Euclidean farthest-first traversal to the nonpilot sites to give \(F\), starting anywhere or starting with the pilot as an extra fixed center. For fixed \(1\le p<\infty\), uniformly in the layout, number of sites, noise variance, and adaptive list,
\[
 \|(M_A-M_F)_+\|_{p\mid t}
 \ \le\ C_{d,\nu,p}\,(1+t^2)/\sqrt{\log(ek)} .
 \tag{1}
\]
Consequently \(\|G_F\|_{p\mid t}-\inf_A\|G_A\|_{p\mid t}\) has the same upper bound. Unconditionally the right side loses the factor \(1+t^2\), including when the oracle optimizes integrated loss. This improves the proposed log-log numerator. A family below gives a strictly positive lower bound of order \(1/\sqrt{\log k}\) for the excess in gap norms itself, for every fixed \(p,d,\nu\), even for fixed \(t\). This is an additive approximation. It gives neither a uniform relative approximation nor a universal leading constant.

## Geometry and elementary Gaussian bounds

Write \(f(h)=1-\rho(h)\), \(\alpha=\min(2\nu,2)\), \(L=\log(ek)\), and choose \(r>0\) with \(f(r)=1/L\) for large \(k\). Absorb a fixed rescaling of length into the range. The integral representation
\[
 \rho(h)=\Gamma(\nu)^{-1}\int_0^\infty s^{\nu-1}\exp(-s-h^2/(4s))\,ds
\]
gives positivity, strict decrease, exponential decay by \(s+h^2/(4s)\ge s/2+h/\sqrt2\), and
\[
 f(h)\asymp h^\alpha(1+|\log h|)^{\mathbf1_{\nu=1}},\qquad
 f(ch)/f(h)\longrightarrow c^\alpha\quad(h\downarrow0,\ c>0).
\]
For the first relation integrate \(\min(1,h^2/s)\) against the gamma density. The limit follows by \(s=h^2u\) for \(\nu<1\), dominated convergence after division by \(h^2\) for \(\nu>1\), and \(f(h)\sim(h^2/4)\log(1/h^2)\) for \(\nu=1\) by splitting at \(h^2,1\) and expanding on the middle interval. Thus for some \(\beta>0\), for example \(\alpha/2\), and fixed small \(h_0\),
\[
 f(u)/f(v)\le C(u/v)^\beta\qquad(0<u\le v\le h_0).
 \tag{2}
\]
In particular \(r^{-1}\) is at most a power of \(L\). The canonical metric is \(\sqrt{2f(h)}\). These facts include the logarithmic critical case \(\nu=1\).

For any finite subset of a Euclidean ball of radius \(h\le h_0/4\) with center \(c\), a centered Gaussian process \(Y\) anchored at \(Y_c=0\) with increment metric at most that of \(X\) satisfies
\[
 \Pr\{\sup |Y|>C\sqrt{f(h)}(1+z)\}\le C e^{-c_1z^2},\qquad z\ge0 .
 \tag{3}
\]
Indeed take nested-scale Euclidean nets of radii \(2^{-j}h\) of size at most \(C2^{jd}\), beginning at the center, and connect each point to a nearest coarser point. By (2) edge standard deviations are at most \(C\sqrt{f(h)}2^{-j\beta/2}\). A union bound with standardized thresholds \(C'(\sqrt{j+1}+z)\), followed by summation along the chains, proves (3). This works for projected residuals because orthogonal projection contracts canonical distances. No dependence on the number of sites is incurred.

Let \(\Psi\) be the normal upper tail and \(b_m\) solve \(m\Psi(b_m)=1\) whenever \(m\) is large. Then \(b_m\sim\sqrt{2\log m}\). For \(b=b_m\ge1\), log-concavity and the normal Mills bounds imply
\[
 m\Psi(b+z/b)\le e^{-\lambda z},\qquad
 1\le\lambda=\phi(b)/(b\Psi(b))\le 2,\quad z\in\mathbb R .
 \tag{4}
\]
These facts also follow by integrating the increasing normal hazard (its derivative is the hazard times the difference between the hazard and its argument).

### Lower tail on a critical packing

Suppose \(m\) is between \(\sqrt{k}\) and \(k+1\). Take at least \(m/2\) and at most \(m\) sites separated by \(r\) or more, with maximum \(H\). Then
\[
 \|(b_m-H)_+\|_p\le C_p/b_m.
 \tag{5}
\]
For \(b_m/2\le u\le b_m\), let \(N_u\) count exceedances. Its variance is at most \(C m\Psi(u)\), as follows.

* For neighbors \(r\le h\le h_0\), the tail of the average of a pair gives
\[
 \Pr\{X_i,X_j>u\}\le
 \Psi(u\sqrt{2/(1+\rho(h))})
 \le \Psi(u)\exp[-u^2 f(h)/4].
\]
By (2) and \(u^2\gtrsim L\), the exponent is at most \(-c_2(h/r)^\beta\). The number in a shell \([jr,(j+1)r)\) per center is at most \(C(j+1)^d\) by disjoint \(r/2\)-balls. The sum per center is \(O(\Psi(u))\).
* For \(h>h_0\), differentiating the bivariate normal CDF in correlation gives the bivariate density at the thresholds. This follows directly by differentiating the density and integrating its mixed spatial derivative. Thus, with \(\rho_0=\rho(h_0)<1\), the covariance of indicators is bounded by \(C\rho(h)\exp[-u^2/(1+\rho_0)]\). Exponential decay and packing give \(\sum_{j\ne i}\rho(h_{ij})\le Cr^{-d}\) outside \(h_0\), by summing over shells of unit width. This polynomial in \(L\) is absorbed by \(\exp[-(1/(1+\rho_0)-1/2)u^2]\), even after the Mills factor \(1+u\). Again the sum per center is \(O(\Psi(u))\).

Chebyshev now gives \(\Pr(H\le b_m-s/b_m)\le C e^{-3s/4}\) for \(0\le s\le b_m^2/2\), since the normal hazard is at least its argument. Below \(b_m/2\) use this last probability at the cutoff and Cauchy–Schwarz with \((b_m-X_1)_+\). This proves (5) for every fixed finite \(p\). Extracting only points with pairwise correlations \(o(1/\log k)\) would unnecessarily lose a log-log factor here.

### Upper tail on a cover

For \(m\) in the same range, if the full set lies in \(m\) balls of radius \(2r\), its maximum \(H'\) satisfies
\[
 \|(H'-b_m)_+\|_p\le C_p/b_m .
 \tag{6}
\]
Within a ball with center \(c\), regress \(X_x=\rho(|x-c|)X_c+Y_x\). Then \(\sup X_x\le (X_c)_+ + W/b_m\) with \(W=b_m\sup|Y_x|\) independent of \(X_c\). From (3), \(\mathbb E e^{2W}\le C\) since \(b_m^2 f(2r)=O(1)\). Apply (4) with \(z=s-W\), bounding the positive-part normal tail by \(2\Psi\) even at negative thresholds. The probability of exceeding \(b_m+s/b_m\) in one ball is at most \(C e^{-s}/m\) for \(s\ge0\). The union bound proves (6).

## Conditioning and proof of (1)

Write \(S=T/\sqrt{1+\sigma^2}\) and \(q_x=\rho(|x-o|)/\sqrt{1+\sigma^2}\). Use the conditional coupling
\[
 X_x^{(t)}=X_x+q_x(t-S)=R_x+q_xt,\qquad R_x=X_x-q_xS .
\]
The residual \(R\) is independent of \(S\). The pilot remains a random true field value unless noise is zero. Also \(|q_x-q_y|\le\sqrt{2f(|x-y|)}\).

Let the selected set include the pilot when it was an initial center. Otherwise work on the nonpilot sites and add the pilot to the score afterwards. Denote its Euclidean covering radius on the corresponding domain by \(\delta\). Successive insertion distances are nonincreasing, so the list is \(\delta\)-separated. If the pilot was not an initial center, it need not satisfy this separation. It can be handled separately or included as one extra ball in an upper bound.

**When \(\delta\ge r\)** use \(m=k\). For the lower bound on the selected maximum, remove sites within \(D=C_0\log(ek)\) of the pilot. At most \(C(1+D/r)^d\) sites are removed from any \(r\)-packing, which is \(o(\sqrt k)\). Elsewhere \(q_x\le k^{-3}\) for sufficiently large \(C_0\). By (5) and the coupling, the conditional lower deficit has norm at most \(C_p/b_k+k^{-3}(|t|+\|S\|_p)\).

For the oracle, condition also on the list randomization. At each of its at most \(k+1\) sites,
\[
 X_x^{(t)}=q_xt+\sqrt{1-q_x^2}\,Z_x
 \ \le\ \sqrt{t^2+(Z_x)_+^2}
\]
for marginal standard normals, allowing a dummy variable if \(q_x=1\). No independence across sites is needed. The maximum \(V\) of the positive parts has \(\|(V-b_k)_+\|_p\le C_p/b_k\) by (4). Using \(\sqrt{t^2+V^2}\le b_k+t^2/(2b_k)+(V-b_k)_+\) proves (1) in this case. An upper bound on the full-field maximum by \(b_k+O(1/b_k)\) would fail when \(n\gg k\).

**When \(\delta<r\)** choose a maximal \(r\)-packing of the selected set of size \(m\). Every site in the domain is covered by the \(m\) balls of radius \(2r\). If \(m\ge\sqrt k\), the same removal and (5) apply at \(b_m\). To bound the full conditional maximum above \(b_m\), apply (6) and the coupling to balls centered more than \(D+2r\) away. On the remaining polylogarithmically many balls, use \(X^{(t)}_x\le R_x+|t|\). The residual has point variances at most one. On each ball its supremum above \(b_m/2\) has positive-part \(p\)-th moment \(O_p(\exp[-c b_m^2])\), by separating the center at \(b_m/4\) and the anchored increments at \(b_m/4\) using (3). Here the implicit constant may depend on \(p\). Summing gives norm \(O(1/b_m)\). The pilot can be added as one more near ball. Finally \((|t|-b_m/2)_+\le t^2/(2b_m)\). This proves (1), since \(b_m\asymp\sqrt L\).

If \(m<\sqrt k\), volume comparison using \(\delta\)-separation and the \(r\)-cover of the list yields \(k\le m(1+2r/\delta)^d\), hence \(\delta/r\le C k^{-1/(2d)}\) when \(\delta>0\). For \(\delta=0\) the true gap vanishes. Each site is within \(\delta\) of a selected center or is the pilot. Bound the maximum of the conditional increments by (3), a union bound over at most \(k+1\) centers, and \(|q_x-q_y|\le\sqrt{2f(\delta)}\). Its norm is at most
\[
 C_p\sqrt{f(\delta)}(\sqrt L+|t|)\le C_p(1+t^2)/\sqrt L ,
\]
by (2) and the polynomial shrinkage. Small fixed \(k\) are covered by bounding the oracle over \(k+1\) variables and the selected maximum below by the true pilot. This finishes (1).

Integrate the conditional estimate against a standard normal \(t\) for the integrated result. For arbitrary independent additive noise one can instead condition on the exact pilot \(X_o=t\), and treat the independent noise as part of the list randomization. For a conditional statement given non-Gaussian \(T\) the corresponding factor becomes \((\mathbb E[(1+X_o^2)^p\mid T])^{1/p}\) wherever finite. Independent noise matters. A side channel encoding remote field values would invalidate the oracle bound.

## Sharpness for the excess in the gap norm

Work on a line embedded in \(\mathbb R^d\). Let \(m\to\infty\), \(k=4m\), \(b=b_m\), and \(a>0\) solve \(b^2 f(a)=1\). Take the pilot at zero and \(m\) clusters centered at
\[
 c_j=100B(10m^2j+j^2),\quad 1\le j\le m,\qquad B=m^2 .
\]
Each cluster consists of two anchors \(c_j\pm B\) and a triple at offsets \(-a,0,(1-1/m)a\). The vanishing asymmetry resolves a potentially harmful tie. A comparison list \(E\) selects both anchors and both endpoints of every triple.

Each unvisited cluster has priority above every visited cluster until all have one representative. Its nearest visited cluster is the same for every point of the unvisited cluster. Indeed for distinct indices \(i,j,\ell\) including possibly zero, \(|c_i+c_j-2c_\ell|\ge100B\), since the leading linear term cannot be canceled unless \(i+j=2\ell\), and then the quadratic difference is nonzero. Perturbing by at most \(B\) preserves the unique nearer side. With the pilot initially included, the first pick in each cluster must therefore be an anchor. Without the pilot, the freely chosen first cluster alone may be exceptional. The second anchor in each ordinary cluster has priority \(2B\), then the center has priority \(B\), then the left endpoint has priority \(a\), then the right endpoint has priority \((1-1/m)a\). In the exceptional cluster a first center leads to the same set. A first endpoint leads to both anchors and the other endpoint, the latter at distance \((2-1/m)a>a\). Thus except for at most one cluster, FF selects anchors, center, left endpoint. All statements below are insensitive to one exceptional cluster, whose probability of a value above \(b+x/b\) goes to zero for fixed \(x\).

The anchors and triples can be treated as independent blocks in the extreme-value limit. Cross-block correlations are \(O(e^{-c B})\). For finite thresholds compare the joint Gaussian CDF to that with cross-block correlations set to zero along the convex covariance interpolation. Differentiating in a cross correlation gives the bivariate density at its two thresholds times a conditional CDF, by the mixed derivative identity. This stays bounded since cross correlations are small. The total error is \(O(m^2e^{-c B})\). The same holds for unequal thresholds. Conditional on fixed \(t\), the earlier coupling changes all nonpilot values by \(o_p(1/b)\) uniformly, and the pilot itself exceeds \(b+x/b\) with probability tending to zero. The following limits therefore hold both conditionally and after integration.

### Block calculation without an extreme-value theorem

For a list \(J=F,E\) let \(S_J\) be the two selected members of an ordinary triple and \(U_J\) the omitted member. Put \(A=b(M-b)\), \(H_J=b(M_J-b)\). For \(g\ge0\), the event \(\max(H_J,A-g)\le x\) places threshold \(b+x/b\) on selected sites and \(b+(x+g)/b\) on omitted sites.

For triple members \(i,j\) define \(\Lambda_{ij}=\lim b^2 f(|x_i-x_j|)\), equal to 1 for adjacent members and \(2^\alpha\) for the endpoints by regular variation. Conditional on one member \(U\) being \(b+y/b\) for fixed \(y\), the scaled differences \(b(X_i-X_U)\) converge jointly to normals \(D_i\) with
\[
 \mathbb E D_i=-\Lambda_{iU},\qquad
 \mathrm{Cov}(D_i,D_j)=\Lambda_{iU}+\Lambda_{jU}-\Lambda_{ij}.
\]
This follows by ordinary Gaussian regression and includes the singular \(\alpha=2\) case. The marginal differences have nonzero variance, so boundaries of the rectangles below have zero probability.

The selected pair exceedance probability at \(b+x/b\), multiplied by \(m\), tends to \(2e^{-x}\Phi(\sqrt{\Lambda_{ij}/2})\). To see this, partition by which member wins and integrate the density at \(b+(x+z)/b\) for \(z\ge0\). Its rescaled density \(m\phi(b+(x+z)/b)/b\) tends to \(e^{-x-z}\) and is bounded by a constant times \(e^{-z}\) for fixed \(x\). The conditional chance of winning tends to \(\Pr(D_j\le0)=\Phi(\sqrt{\Lambda_{ij}/2})\). The two independent anchors contribute \(2e^{-x}\). Thus define
\[
 \theta_J=2+2\Phi(\sqrt{\Lambda_{ij}/2}),\qquad \{i,j\}=S_J.
\]
One further disjoint contribution is that the omitted site beats the higher threshold and both selected sites stay below the lower one. Conditioning on \(U_J=b+(x+g+z)/b\) gives its rescaled limit \(e^{-x}\Delta_J(g)\), where
\[
 \Delta_J(g)= e^{-g}\int_0^\infty e^{-z}
 \Pr\{D_i\le-g-z,\ D_j\le-g-z\}\,dz .
\]
Taking the product over \(m\) blocks, the limiting CDF of \(\max(H_J,A-g)\) is \(\exp(-e^{-x}(\theta_J+\Delta_J(g)))\). That of \(H_J\) alone is \(\exp(-e^{-x}\theta_J)\). The centered scaled maxima are uniformly integrable in every fixed finite power. For the lower tail use (5) on a subset of \(m\) anchors. For the upper tail use (4) on all \(5m+1\) sites, with the conditional inequality for the oracle if needed. Consequently differences of the means converge, giving
\[
 \lim_m \mathbb E[(bG_J-g)_+]=
 \log(1+\Delta_J(g)/\theta_J).
 \tag{7}
\]

### Strict ordering for every finite \(p\)

For FF the omitted site is an endpoint and the two \(\Lambda_{iU}\) are \(1,2^\alpha\). For \(E\) the omitted site is central with \(\Lambda_{iU}=1,1\). The standardized thresholds \((\Lambda-g-z)/\sqrt{2\Lambda}\) increase in \(\Lambda\). The correlations of the differences are
\[
 r_F=2^{\alpha/2-1},\qquad r_E=1-2^{\alpha-1}.
\]
Here \(r_F>r_E\) for every \(\alpha>0\). The bivariate lower-tail probability increases in correlation by the density identity, including at \(\pm1\) by continuity. Hence \(\Delta_F(g)\ge\Delta_E(g)\), and \(\Delta_F(g)>0\) at every finite \(g\). Also \(\theta_F<\theta_E\). The limit in (7) is therefore strictly higher for FF for every \(g\ge0\).

Take \(g=0\) for \(p=1\). For \(p>1\) integrate (7) against \(p(p-1)g^{p-2}\,dg\), using \(x^p=p(p-1)\int_0^\infty (x-g)_+g^{p-2}\,dg\) and uniform higher-moment bounds to control the tail of the integral. Each \(b\|G_J\|_p\) has a finite limit, strictly larger for FF than for \(E\). Thus
\[
 \liminf_m b_m\left(\|G_F\|_p-\inf_A\|G_A\|_p\right)>0 .
\]
The statement also holds for norms conditional on fixed \(t\). This lower bound requires no use of pilot information by the competing list. It concerns the worst layout for farthest-first and does not certify a minimax lower bound for all spatial methods.

## Failed shortcuts and boundaries

* A packing separated at a fixed distance or at a slowly growing distance pays a log-log factor at the normal quantile. Counting correlated near exceedances at the shrinking distance \(r\) avoids it.
* A global union bound on tiny-ball increments at the critical radius gives only \(O(1)\). Regression at each center recovers the normal-tail prefactor in (6).
* A symmetric triple permits arbitrary endpoint allocations across clusters. The small inward displacement makes the second endpoint strictly lower priority.
* A difference in expected selected maxima alone proves the needed lower bound for \(p=1\) only. Formula (7) supplies every fixed finite moment.
* No bound for \(p=\infty\), field-dependent side information, growing dimension, unknown arbitrary covariance classes, or multiplicative approximation is claimed.
