The assertion holds with \(B=0\). In fact the argument works for any
\[
 1<s=1+\delta<1/(a+1/m).
\]
Fix \(2s(a+1/m)<p<2\). This interval for \(s\) is nonempty since \(a+1/m<1\). For a choice depending only on \(m,\nu\), take midpoints for both \(s\) and \(p\). All constants below can depend on these fixed exponents. We use a coarse search to select a resolution, followed by visits sampled from a density that favors small estimated gradients. No test has to certify which stationary point is best.

### Gradient occupation

Write \(F=\nabla f,\ H=DF,\ M=1+\|H\|_\infty\), with operator norms. Fix \(0<\beta<\alpha=\nu-2\). We can take \(\beta=\alpha/2\). The variable \(L=M+[H]_\beta\) has moments of all orders by the increment bound and Gaussian moments (apply the Hölder continuity theorem with arbitrarily high moment orders). In detail, the \(L^k\) norm of the maximum increment along neighboring edges of a dyadic grid of mesh \(2^{-n}\) is at most \(C_k2^{-n(\alpha-m/k)}\) by summing kth moments. The sum over \(n\) of these maxima weighted by \(2^{n\beta}\) controls the Hölder seminorm by continuity and chaining each pair to the grid of mesh comparable to its separation using boundedly many edges per finer level. This sum has bounded \(L^k\) norm for \(k>m/(\alpha-\beta)\), and adding a single point value controls the supremum. The argument also applies on fixed boxes. Derivative covariances follow by differentiating the Fourier series, since the Fourier weights \((1+4\pi^2|k|^2)^{-\nu-m/2}\) have summable fourth moments. In particular the field and derivatives are stationary. At a point, \(F,H\) are independent by parity, and each has nonsingular covariance on its natural space, including all symmetric entries for \(H\). Indeed no nonzero linear or quadratic form vanishes on every integer frequency, and all weights are positive. Thus
\[
 \mathbb E|\det H|^{-v}<\infty\qquad(0<v<1).
\]
Expand in the last diagonal entry conditional on the others. Its conditional density is uniformly bounded, hence its negative absolute moment of order \(v\) about any shift is bounded. The multiplying cofactor is the preceding principal determinant, giving the result by induction, with the same nonsingularity for every principal block.

The joint density of \(F(x),F(y)\) is bounded by \(C d(x,y)^{-m}\) off the diagonal. Indeed as \(y=x+de\) approaches \(x\), the normalized difference converges in mean square to \(H(x)e\), uniformly in unit directions. This limit has uniformly positive covariance and is independent of \(F(x)\). Away from the diagonal use continuity and nonsingularity. Any zero variance combination would annihilate all trigonometric polynomials, hence every smooth function by Fourier approximation, impossible since gradients at two distinct points can be prescribed independently.

For every \(t>0\) put
\[
 V_t=t^{-m}\int {\bf1}_{|F(x)|\le t}\,dx .
\]
We claim \(\sup_t\|V_t\|_q<\infty\) for every \(1\le q<2\). For \(z\ge2\) restrict the integral to \(L\le z,\ |\det H(x)|\ge z^{-1}\), calling this part \(U\). For any \(0<v<1\), the omitted part has expectation \(\le C_v z^{-v}\). For the determinant this follows by independence and the negative moment. For \(L\), condition on \(F(x)=g\). All conditional moments of \(L\) of order \(k\ge1\) are bounded by \(C_k(1+|g|)^k\), by Gaussian regression. Indeed the regression coefficients for \(H\) have bounded \(\alpha\)-Hölder norm by Cauchy–Schwarz and the increment bound, and the residual is independent with finite norm moments. Integration over \(|g|\le t\) against its Gaussian density gives the stated estimate.

In \(\mathbb E U^2\), pairs at distance above \(\rho=c z^{-(m+1)/\beta}\) contribute \(O(1+\log z)\) by the joint density. At a retained \(x\) the least singular value of \(H(x)\) is at least \(z^{-m}\). For \(|u|\le\rho\) the Taylor remainder of \(F(x+u)\) is at most \(z|u|^{1+\beta}\le |H(x)u|/2\) for small \(c\). Thus a retained pair must satisfy \(|H(x)u|\le4t\). The inner volume divided by \(t^m\) is at most \(C/|\det H(x)|\), whose truncated expectation is at most \(C_v z^{1-v}\), independently of \(F(x)\). More explicitly, with \(D=|\det H(x)|\), this bounds the near contribution by
\[
 C t^{-m}\int \mathbb P(|F(x)|\le t)\,\mathbb E[D^{-1}{\bf1}_{D\ge1/z}]\,dx
 \le C z^{1-v}\mathbb E D^{-v}.
\]
Applying second-moment Markov to \(U\) and first-moment Markov to \(V_t-U\), both at threshold \(z/2\), gives
\[
 \mathbb P(V_t>z)\le C_v(z^{-1-v}+z^{-2}(1+\log z)).
\]
Taking \(v>q-1\) and integrating proves the claim.

The restriction \(q<2\) for uniform occupation moments is sharp. For \(t\le d=d(x,y)\le d_0\) with \(d_0\) small, the density of \((F(x),(F(y)-F(x))/d)\) is bounded below on the radius-three ball by the same uniform covariance bounds. Thus the probability that both gradients have norm at most \(t\) is at least \(c t^{2m}d^{-m}\), by change of variables. Integrating gives \(\mathbb E V_t^2\ge c'\log(d_0/t)\). This concerns the occupation statistic alone.

For fixed \(b>m\), say \(m+1\), it also gives
\[
 \sup_{t>0}\left\|t^{-m}\int (1+|F|/t)^{-b}\right\|_q<\infty
\]
by summing dyadic shells with coefficients \(O(2^{(m-b)i})\).

### Selecting a scale

Take nested dyadic cubes of sides \(h_j=2^j h_0,\ 0\le j\le J\), rounding \(T^{-1/(2\nu)}\) and \(T^{-\gamma}\) upwards to dyadic sides for \(h_0,h_J\), respectively, where \(0<\gamma<1/(m+2\nu)\). Take for instance \(\gamma=1/(2m+4\nu)\). Use half-open cubes with consistent representatives and Lebesgue measure of total mass one. We work from \(J\) downwards. At side \(h\) use central differences at cube centers, step \(h\), with \(\lceil h^{-4}\log^2 T\rceil\) independent visits per stencil site. We use the usual symmetric first and second differences and the four-corner mixed differences. More precisely, writing \(Y(u)\) for the average at center plus displacement \(u\), the first, pure second and mixed estimates (\(i\ne l\)) are
\[
 \frac{Y(he_i)-Y(-he_i)}{2h},\quad
 \frac{Y(he_i)+Y(-he_i)-2Y(0)}{h^2},\quad
 \sum_{v,w=\pm1}\frac{vwY(h(ve_i+we_l))}{4h^2}.
\]
Thus \(d_m=1+2m+4\binom m2\) sites suffice. All coordinates wrap periodically.

Imagine fresh noises for every possible test. Except on an event of probability smaller than every inverse power of \(T\), all gradient noise errors are at most \(h\), all Hessian noise errors at most 1, and \(C_m L h_J^\beta\le1\) for any fixed sufficiently large stencil constant. Indeed each gradient noise coordinate has standard deviation \(O(h/\log T)\) and each Hessian entry \(O(1/\log T)\). The assertion follows from Gaussian tails over polynomially many sites and the moments of \(L\). Denote the good event by \(G\). At the coarsest scale test all cubes and set \(R=2+\max\|\widehat H\|\) over their centers. On \(G\), \(R\ge2\) and \(|R-2-\|H\|_\infty|\le 3\), so \(M\le 2R\) and \(R\asymp M\), since Taylor expansion bounds the Hessian stencil bias and variation within a cube by \(C_m L h_J^\beta\).

Mark a tested cube when the estimated gradient norm at its center is at most \(C_m' R h\). Take \(C_m'=4(1+\sqrt m)\), large enough that on \(G\) every tested cube containing a zero of \(F\) is marked, since then the center gradient is at most \(\sqrt m M h/2\), each noiseless centered first difference averages a partial derivative over \([-h,h]\) with bias at most \(M h/2\), and gradient noise has norm at most \(h\). Everywhere on a marked cube \(|F|\le C M h\). In particular the count \(N_j\) of marks satisfies, on \(G\),
\[
 N_j\le h_j^{-m}\operatorname{vol}\{|F|\le C M h_j\}.
\]
The right side has uniformly bounded \(q\)-moments for every \(1\le q<2\). On \(2^i\le M<2^{i+1}\) bound it by \(C'2^{im} V_{C2^{i+1}h_j}\), and sum using Hölder with an occupation moment strictly between \(q\) and 2 and arbitrarily high moments of \(M\).

Accept a level if \(N_j\le c_0 T h_j^{2\nu}\), with \(c_0=1/(8d_m)\). Level \(J\) always passes for large \(T\) since \(h_J^{-m}/(T h_J^{2\nu})\to0\). After acceptance test all children of marks unless at level 0. At first rejection use the preceding accepted level, otherwise use level 0. Write \(I\) for the chosen index. If an accepted level has zero marks, abort and fill visits arbitrarily, assigning \(I=0\) for bookkeeping. This exception cannot occur on \(G\). For \(j>0\), choosing \(j\) requires rejection at \(j-1\), with \(N_{j-1}>c_0 T h_{j-1}^{2\nu}\ge c_0 2^{2\nu(j-1)}\). Applying the count estimate with moment \(p\) gives
\[
 \mathbb P(G,I=j)\le C 2^{-2\nu p j},
\]
also valid at 0. The total search cost is \(o(T)\) deterministically. The initial cost is \(O(h_J^{-m-4}\log^2 T)\), which is \(o(T)\) by \(2\nu>4\). Even a rejected child level has at most \(2^m c_0 T(2h_j)^{2\nu}\) tests, by acceptance of its parent. Thus child tests cost at most
\(C T\log^2 T\sum_j h_j^{2\nu-4}=o(T)\).

### Fine estimates and sampling

At the chosen side \(h\), on each accepted marked cube use a fresh stencil with \(\lceil h^{-2\nu}\rceil\) visits per site. This costs at most \(2d_m c_0 T\le T/4\). Use the affine gradient estimate
\[
 P_h(y)=\widehat F(c)+\widehat H(c)(y-c)
\]
on the cube centered at \(c\). Again define hypothetical independent stencil noises for all cubes and levels, allowing bounds without conditioning on adaptivity. For \(\epsilon=h^{\nu-1}\) set
\[
 E_C=\sup_{y\in C}|P_h(y)-F(y)|/\epsilon .
\]
For any fixed \(y\) in the cube, including the center, and \(k\ge1\),
\[
 \mathbb E(E_C^k\mid F(y)=g)\le C_k(1+|g|)^k .
\]
Indeed the gradient and Hessian noise scales are \(O(\epsilon)\) and \(O(h^\alpha)\). Taylor expansion to second order, exact for the stencil on quadratics, bounds the normalized deterministic error by \(C_m h^{-\alpha}\) times the oscillation of \(H\) on a ball of radius \(C_m h\). After regression on \(F(y)\), the mean oscillation is at most \(C h^\alpha |g|\), and centered increments have no larger variance than before. Rescaling the ball to unit size and dividing by \(h^\alpha\) gives uniform oscillation moments by the same dyadic increment argument. This uses the increment exponent \(\alpha\) for the scale factor and only requires a strictly smaller exponent for continuity on the rescaled box.

Let \(C_*\) contain the maximizer \(x_*\), breaking boundary ties consistently. Then
\(A_h=1+\sqrt m M+E_{C_*}\) has all moments uniformly in \(h\). To see this, for each cube a critical point requires \(|F(c)|\le C_m h M\). The expectation of \(E_C^k\) on this event is \(O_k(h^m)\). Indeed conditional on \(F(c)=g\), the contribution is bounded by
\[
 C_{k,n}(1+|g|)^{k+n}\min(1,(h/|g|)^n)
\]
using the conditional moments above and those of \(M\), with \(n>m\). The polynomial times the Gaussian density is bounded, and the integral of the minimum factor is \(O(h^m)\) by scaling. Summing over \(h^{-m}\) cubes proves the assertion without conditioning on a selected maximizer.

Define the hypothetical full mass
\[
 W_h=\epsilon^{-m}\int (1+|P_h(y)|/\epsilon)^{-b}\,dy .
\]
It has uniform \(q\)-moments for \(1\le q<2\). Bound the integrand by
\((1+|F(y)|/\epsilon)^{-b}(1+E_{C(y)})^b\).
For \(z\ge2\) the part with \(1+E_{C(y)}\le z^\eta\) gives at most \(z^{\eta b}\) times the weighted occupation above. The remaining normalized integral has expectation \(O_N(z^{-N})\) for every \(N\), by conditioning on \(F(y)=g\), using arbitrarily high moments and integrating the kernel against a polynomial times a Gaussian density, bounded after normalization since \(b>m\). Indeed, with \(n\ge N/\eta\), the expected remainder is bounded by
\[
 C_{b,n}z^{-n\eta}\epsilon^{-m}
 \int_{\mathbb R^m}(1+|g|/\epsilon)^{-b}(1+|g|)^{b+n}
     e^{-c|g|^2}\,dg
 \le C'_{b,n}z^{-N}.
\]
Markov's inequality with an occupation exponent \(q'\in(q,2)\) and \(\eta>0\) so small that \(q'(1-\eta b)>q\) proves the bound.

Use at least \(T/2\) remaining visits independently from the density proportional to \((1+|P_h|/\epsilon)^{-b}\) restricted to the chosen marks. Only actual fine estimates are needed. For example generate uniform proposals on their cubes' union with independent acceptance probabilities given by the displayed weight, visiting only accepted proposals. Conditional on the estimates, the acceptance rate is strictly positive for nonempty marks. This randomization uses no oracle calls until a proposal is accepted. On \(G\) the maximizer's cube is included. For \(0<u\le\epsilon\), its intersection with the radius \(u\) ball about \(x_*\) has volume at least \(c_m u^m\) (take a box of side \(u/(2\sqrt m)\) toward the farther face in each coordinate, since \(\epsilon\le h\)). There \(|F|\le M u\), hence \(1+|P_h|/\epsilon\le A_h\). The actual density normalizer is bounded above by \(\epsilon^m W_h\), so the single-visit hit probability is at least \(c_m (u/\epsilon)^m/(A_h^b W_h)\). Thus conditional on the field and stencil data, the probability of missing this ball is at most
\[
 \exp\{-cT(u/\epsilon)^m/Z_h\},\qquad Z_h=A_h^b W_h .
\]
Loss is bounded by \(C M\) times the squared nearest distance by stationarity at the maximizer. Integrating the distance tail up to \(\epsilon\) and bounding larger distances by the diameter gives conditional \(s\)-moment at most
\[
 C M^s\left[\epsilon^{2s}(Z_h/T)^{2s/m}+(Z_h/T)^p\right].
\]

Indeed, for distance \(d_*\) to the nearest visit, integrate \(2s u^{2s-1}\mathbb P(d_*>u\mid\text{field and stencils})\). Extending the exponential bound's integral from \([0,\epsilon]\) to \([0,\infty)\) yields the first term by substitution. Above \(\epsilon\) the probability is bounded by \(e^{-cT/Z_h}\le C_p(Z_h/T)^p\). We use this conditional estimate only on \(G\), measurable with respect to the conditioning data, including hypothetical tests.

### Summation

The second term contributes \(O((1+\log T)T^{-p})\) summing over all levels even without selection indicators, by Hölder and the uniform moments with \(p<2\). For the first, \(M^s Z_h^{2s/m}\) has bounded moment of order \(mp/(2s)>1\), again by Hölder with slight slack in the mass moment. For a fixed level, Hölder therefore costs a factor \(\mathbb P(G,I=j)^{1-2s/(mp)}\) upon inserting its selection indicator, without any independence assumption. Using the selection probability, its total contribution including the deterministic factors is at most
\[
 C T^{-2s/m}h_0^{2s(\nu-1)}
 \sum_{j\ge0}2^{j[2s(\nu-1)-2\nu(p-2s/m)]}.
\]
The series converges by the choice of \(p\), and the prefactor is \(O(r^{2s})\). The second term is smaller by the same strict inequality. Finally \(G^c\) contributes less than any inverse power using \(D_T\le C M\). Taking the \(s\)-th root yields \(\|D_T\|_s\le C T^{-2a-2/m}=C r^2\). The given lower bound on the optimal 90th percentile also implies \(\|D_T\|_s\ge c_s r^2\) for every policy by Markov's inequality. Thus the order is optimal throughout the stated range of \(s\).
