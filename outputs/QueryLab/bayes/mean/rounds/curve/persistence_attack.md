# Leaf persistence audit and the exact curvature threshold

I found no counterexample to [PERSISTENCE.md](PERSISTENCE.md). Sections 1–2 below record my checks and a short independent proof of bounded factors for stationary persistence. Sections 3–5 derive additional consequences using the stronger comparison [time_change.md](time_change.md). The statements here concern the prior field alone and do not assume any design result.

Write \(\alpha=\nu-2\in(0,1)\), \(\theta=\theta_\alpha\) as in PERSISTENCE.md and
\[
 \kappa=1+\theta/\alpha .
\]
Use the finite Kirchhoff graph model of [graph_jets.md](graph_jets.md). For the almost surely unique global maximizer \(X\), set \(A=-f''(X)\), taking the incident edge derivative at a leaf. At a fixed leaf \(o\), identify points on its edge by arclength \(x\) from \(o\). The consequences are
\[
 \begin{split}
 p_X(x)&\asymp x^{\alpha+\theta-1},\qquad x\downarrow0,\\
 \Pr(o\ {\rm maximizes}\ f\mid f''(o)=-u)&\asymp u^{\theta/\alpha},\qquad u\downarrow0,\\
 \Pr(X=o,\ A\le u)&\asymp
 \Pr(0<X<b,\ A\le u)\asymp u^\kappa
 \end{split}                                                     \tag{A}
\]
for a sufficiently short fixed leaf segment \((0,b)\). In (A) the density is its Rice version. The last line uses the strict inequality \(\theta<\alpha\) from [leaf_design_check.md](leaf_design_check.md). If the graph has a leaf, \(\Pr(A\le u)\asymp u^\kappa\). Hence
\[
 E A^{-s}<\infty \quad\Longleftrightarrow\quad s<\kappa
 \qquad(s\ge0).
\]
This also holds separately when retaining just this leaf atom or just its adjacent open segment in the expectation. At equality the truncated moments grow as \(\log(1/u)\) up to bounded factors. No equivalent with a limiting constant follows here. No necessity claim is made for graphs without leaves.

## 1. Audit of the logarithmic result

* The slope constraint is Gaussian regression off \(D_x=f'(x)/x\) for every fixed \(x>0\), in the centered field. In particular this regression on a probability-zero event is a specified version. It does not give the law seen from a random critical point. The latter requires the curvature factor in §4. The kernel of \(B(u)+B(-u)\) is \(2(u^{2\alpha}+v^{2\alpha})-|u-v|^{2\alpha}-(u+v)^{2\alpha}\) on the positive quadrant. Uniform averaging gives \(2G\). Thus the extra factor \(\sqrt{c/2}\) is correct. Integration against \(s\,ds\) produces the triangular kernel of \(J\). For \(\alpha=1/2\) the two halves are independent Brownian motions.
* On a fixed graph the wave cutoff in [LEAF_DESIGN.md](LEAF_DESIGN.md) localizes the multiplier at the Neumann endpoint, with the other incident vertex beyond the cutoff time. The remainder is smooth and even since the symbol is smooth at zero, symbol derivatives decrease in order, and eigenfunctions are cosines on this edge. The interval expansion itself only needs a twice continuously differentiable remainder. The smooth difference is \(O(r^2)\) and projection and rank-one subtraction each cost \(O(r^{4\alpha})\) at scale \(r\). Both vanish relative to \(r^{2\alpha}\) for precisely the stated open range of \(\alpha\). Standard deviations of integrated contrasts are bounded below on relative scales \(t\ge2x\) by integrating on the top quarter, where \(d_s\ge1/3\). This also gives the claimed normalized derivative bound and tightness.
* All near constraints in the comparison with the far block are positive linear combinations or limits thereof of \(Y\), because value contrasts there integrate only over \(s\ge x\). Within the enlarged near block the full covariance is restored by \(U+aZ\), including its off-diagonal entries between derivative and integral coordinates. For comparison with independent near blocks after restricting the scalar, the remaining covariance really is pointwise nonnegative, by the small choice of \(b\) after \(K\). The sign on the far scalar needs \(W\le-c\) when \(-1\le Z\le0\), as used. A duplicated endpoint or overlap of lower-bound blocks is allowed by finite-grid comparison with singular covariances.
* For the upper bound the augmented within-block correlation is \((1-\delta)R_i+\delta\ge R_i\). At separation \(j-i\ge1\) the gap is at least \((j-i)g_L\). The AR(1) scalar density bound \(3^k\) follows from the stated spectral interval. The Hölder exponent \(L\) costs \(O_K(1)\) in the log and the sign of the Gaussian tilt is correct. The order of limits fixes \(K,L\) as \(x\to0\). Thus a fixed-block probability error is not being subtracted from an exponentially small global one.
* The middle-interval passage is also an application of [Dembo and Mukherjee, Theorem 1.6 and Remark 1.7](https://sites.stat.columbia.edu/sumitm/poly.pdf#page=6). Apply it to either normalized contrast process on its translated finite interval of length \(\log(1/x)-2\sqrt{\log(1/x)}\). Exponential correlation decay gives (1.15), fixed-window convergence and atomlessness give (1.17), and the same tilt with threshold \(M^{-\eta}\), Hölder exponent \(M^\eta\), gives (1.16) for every \(\eta>0\). The finite-horizon remark matters here. Strict and weak inequalities coincide for each compact middle interval by regression on one coordinate whose covariance is strictly positive throughout. [Aurzada and Mukherjee, Theorem 3.3](https://sites.stat.columbia.edu/sumitm/SPA.pdf#page=7) also gives the level continuity needed for (1.16). These results account for the logarithmic persistence transfer. They do not identify the graph tangent, pay for the far event, or give the bounded factors used below.

## 2. A local tolerance inequality and bounded factors

Let \(T\) be any unit-variance centered continuous Gaussian process with nonnegative correlations on a compact interval partitioned into consecutive blocks \(I_j\) of length at most one. Suppose
\(\Pr(T\le-1\text{ on }I_j)\ge c_*>0\)
uniformly. For nonnegative \(h_j\), let \(F(h)\) be the probability of \(T\le h_j\) on every \(I_j\). Then
\[
 F(h)\le F(0)\exp\{|\log c_*|\textstyle\sum_j h_j\}.             \tag{B}
\]
Indeed, \(F\) is log-concave by the Gaussian Prékopa inequality on finite grids, followed by monotone limits. The covariance comparison against independent blocks gives \(F(-e_j)\ge c_*F(0)\), with \(e_j\) the unit vector at block \(j\). Combine \(h\) with the vectors \(-e_j\) using weights \(1,h_1,\ldots,h_m\) divided by \(1+\sum h_j\), obtaining zero. Log-concavity proves (B) without differentiability or nonsingularity. Shared endpoints can be included in both adjacent blocks.

For the stationary process \(Z\) this hypothesis follows from regression on the block's left endpoint and continuity. For either standardized contrast of time_change.md the increasing time change with slope at most \(3/2\) and Gaussian comparison at level \(-1\) give the same conclusion, using \(Z\) on a block of length two.

Here is an independent bounded-factor argument for stationary persistence. Its only additional input is that \(R(h)\le\operatorname{sech}(\beta h)\) for some \(\beta\in(0,\alpha)\). Indeed \(1-R(h)\asymp h^2\) near zero by mean-square differentiability and positive derivative variance. Zero derivative variance would make the process constant by stationarity and integration. Also \(R(h)<1\) at every \(h>0\), since equality would give periodicity contradicting decay. The exponential upper bound at infinity and compactness then give the claim for small enough \(\beta\).

Take two adjacent intervals of lengths \(L,M\) separated by a fixed gap \(g\). Use distances \(s,t\) measured from the gap into each interval, two independent copies \(Z_i\) of \(Z\), a shared independent standard normal \(N\), and \(c(s)=e^{-\beta s}\). The block processes
\[
 (Z_i(s)+c(s)N)/\sqrt{1+c(s)^2}
\]
dominate the original correlations. Within a block use
\[
 \sqrt{(1+c(s)^2)(1+c(t)^2)}\le1+(c(s)^2+c(t)^2)/2,\quad
 \frac{2c(s)c(t)}{c(s)^2+c(t)^2}=\operatorname{sech}(\beta(s-t))\ge R(s-t).
\]
Across blocks the new covariance is at least \(e^{-\beta(s+t)}/2\), larger than \(R(g+s+t)\) for large fixed \(g\). Conditional on \(N\), (B) bounds the cost of the thresholds by \(\exp(C|N|)\) independently of both lengths. Integrating and applying Gaussian comparison gives \(p(L+M+g)\le C p(L)p(M)\). Since \(p(L+M+g)\ge p(L+M)p(g)\), we obtain \(p(L+M)\le C' p(L)p(M)\). Iterating at multiples of \(L\) and using the defining exponent shows
\[
 (C')^{-1}e^{-\theta L}\le p(L)\le e^{-\theta L}.             \tag{C}
\]
The upper bound here follows directly by the infimum defining \(\theta\). This proof requires neither an explicit Markov representation nor exact persistence constants.

## 3. Conditioning on curvature at the leaf atom

Let \(B=f''(o)=D_0\), \(P_0\) projection off \(B\), and condition on \(B=-u<0\). Write \(r=u^{1/\alpha}\). The conditional derivative divided by distance is
\[
 Y_s-u k(s),\qquad Y_s=P_0 D_s,\qquad k(s)=E[D_s B]/E[B^2].
\]
Choose \(b_0\) small so that \(1/2\le k(s)\le2\) near the leaf. The centered contrast is \(V_y=P_0(f(y)-f(o))\). For \(0<t\le b_0\) on the edge this is \(\int_0^t sY_s\,ds\). Its requisite upper threshold is \(u\int_0^t s k(s)\,ds\in [ut^2/4,ut^2]\). For any \(y\) farther along the graph the threshold is \(u E[(f(y)-f(o))B]/E B^2\), bounded in absolute value by \(C u\).

The comparison of LEAF_DESIGN.md applies directly with the projection point zero. In detail, for \(p=2\alpha,\ \eta=\min(p,2-p),\ 0<s\le t\le b_0\) the expansion gives
\[
 E Y_sY_t=cG(s,t)+O(s^pt^\eta)\asymp s^p .
\]
Indeed the smooth double difference costs \(O(s^2)\) by evenness and the projection product costs \(O(s^pt^p)\). For distant \(y\), \(|E Y_s V_y|\le C s^p\) from the cosine estimate and the projection product. For \(y\) on the initial segment, \(E Y_sV_y\ge0\) by integration. Choose the same far test \(\psi\), large \(K\), then small \(b\), and subtract \(a_s a_t\) from the near covariance with \(a_s=K E[Y_sY_b]\). Denote the near residual by \(U\). The same covariance expansion and nonnegativity hold for \(U\). The far tests are constant near \(o\) and annihilate \(B\). Thus the shared-normal comparison still works. The far requirement for its residual is \(W_y\le -c_y-C\) for \(u\le1\). It costs a fixed positive factor by the same plateau test.

For either \(H=Y\) or \(H=U\), apply §§3–4 of time_change.md to \(t^{-2}\int_0^t sH_s\,ds\) on \([a r,b]\) with fixed \(a>0\). The covariance error just proved gives their (4) with the projection point set to zero. Use \(t_z=a r e^z\), \(e(z)=t_z^\eta\), so no lower-cutoff error occurs and \(\int e\le b^\eta/\eta\). The same endpoint and diagonal bounds give time changes of cost at most one. In particular either centered persistence probability on this interval is comparable to \(p(\log(b/(a r)))\asymp r^\theta\) by (C), and the standardized process satisfies (B).

For the upper bound the positive thresholds after standardization are at most \(C u/t^\alpha=C a^{-\alpha}e^{-\alpha z}\), since \(\|V_t\|_2\asymp t^{2+\alpha}\). Their unit-block maxima have bounded sum, so (B) gives an upper bound \(C_a r^\theta\).

For the lower bound impose \(Y_s\le u/2\) on \([0,a r]\), centered contrasts nonpositive on \([a r,b]\), and the requisite far comparisons. These suffice. As before, after shared-normal comparison restrict the scalar to \([-1,0]\), and impose the analogous near events for \(U\). Their joint probability is at least the product by nonnegative covariance. The first factor is at least \(1/2\) if \(a>0\) is sufficiently small and fixed. Indeed \(U_0=0\) and \(\|U_s-U_t\|_2\le C|s-t|^\alpha\) by covariance domination and the averaged Hessian increment bound. Dyadic chaining gives \(E\sup_{s\le ar}|U_s|\le C(ar)^\alpha\), then use Markov's inequality. The centered contrast factor is at least \(c_a r^\theta\). This proves the second line of (A). The nondegenerate Gaussian density of \(B\) is positive and bounded near zero. Positive \(B\) precludes a leaf maximum. Integrating over \(-u\le B<0\) proves the leaf-atom part of (A).

## 4. Curvature marks at an interior winner

Condition now on \(f'(x)=0\), for a point \(x\) near the leaf. Write \(M_x\) for the event of global maximality there, \(P\) for projection off \(D_x\), and
\[
 H_x=P f''(x)=xP D'_x=Y_x,\quad
 \sigma_x=\|H_x\|_2\asymp x^\alpha,\quad N_x=H_x/\sigma_x.
\]
Here \(Y\) is the sign-adjusted process of LEAF_DESIGN.md for positive \(x\). Let \(E_x\) be nonpositivity of the centered contrasts standardized to unit variance, \(T_x(t)=P(f(t)-f(x))/\|P(f(t)-f(x))\|_2\), on \([A_0x,b]\), \(A_0\) sufficiently large and fixed. By time_change.md and (C),
\[
 M_x\subset E_x,\qquad \Pr(M_x)\asymp \Pr(E_x)\asymp x^\theta
\]
in this conditional law. Furthermore
\[
 0\le c_x(t)=E[N_x T_x(t)]\le C(x/t)^\alpha .                   \tag{D}
\]
Indeed the numerator before standardization is at most \(C x^{2\alpha}t^2\) by integrating (2) of LEAF_DESIGN.md against \(s d_s\,ds\), and the standard deviations are comparable to \(x^\alpha,t^{2+\alpha}\).

Regression on \(N_x\) shows \(z\mapsto\Pr(E_x\mid N_x=z)\) is nonincreasing by (D). Thus for \(-1\le z\le0\) it is at most \(\Pr(E_x)/\Phi(-1)\), by integrating over values below \(-1\). Consequently for \(0<h\le1\),
\[
 \Pr(M_x,-h\le N_x\le0)\le C h x^\theta.                        \tag{E}
\]
In the other direction Gaussian tilting by \(-\lambda N_x\), for \(\lambda\ge0\), gives
\[
 E[e^{-\lambda N_x}{\bf1}_{E_x}]
 =e^{\lambda^2/2}\Pr(T_x(t)\le \lambda c_x(t)\ \forall t)
 \le C x^\theta e^{\lambda^2/2+C\lambda}.
\]
Here (B) applies in log time, with sum of thresholds \(O(\lambda)\) by (D). Since \(M_x\) requires \(N_x\le0\), taking \(\lambda=1\) gives uniform exponential tails on the large-curvature side. In conjunction with (E), fixed \(0<c<C<\infty\) can be chosen so that
\(\Pr(M_x,c\le -N_x\le C)\gtrsim x^\theta\).
For every fixed \(m>-1\) it follows by direct integration that
\[
 E[|H_x|^m{\bf1}_{M_x}]\asymp x^{\alpha m+\theta}.              \tag{F}
\]

The change of variables proving (4) of [DESIGN.md](DESIGN.md) works with any nonnegative Borel mark \(g\) on curvature. Before cancellation its Jacobian gives
\[
 E[g(A){\bf1}_{X\in dx}]
 =p_{f'(x)}(0) E[ |H_x| g(|H_x|){\bf1}_{M_x}]\,dx
\]
with the conditional law on the right. Truncation and monotone convergence allow unbounded marks. Thus \(g=1\) and (F) give the density in (A). For \(g(a)=a^{-s}\), \(s<2\), the density is comparable to \(x^{-1+\theta+\alpha(1-s)}\). At \(s=\kappa<2\) this is precisely comparable to \(1/x\), proving logarithmic divergence with a spatial cutoff.

## 5. Curvature tails

For \(g(a)={\bf1}_{a\le u}\), (E), (F) and the Rice identity bound the segment mass above by
\[
 C\int_0^b x^{\alpha+\theta-1}\min(1,(u/x^\alpha)^2)\,dx
 \lesssim u^{1+\theta/\alpha}
\]
after splitting at \(u^{1/\alpha}\), since \(0<\theta<\alpha\). The moderate-curvature lower event of §4 suffices on \(0<x<c_0u^{1/\alpha}\) with \(c_0\) small, giving the matching lower bound. Away from leaf segments, uniform nonsingularity of the slope and second derivative from graph_jets.md bounds the mass by \(O(u^2)\) via the same Rice identity with the maximum condition dropped. Nonleaf vertices cannot win almost surely. Summing over the finitely many pieces proves the global claim.

Finally, if \(F(u)\asymp u^\kappa\) for any of these restricted curvature distribution functions, then \(\int_{[u,1]} a^{-\kappa}dF(a)\asymp\log(1/u)\) by integration by parts, since its boundary terms stay bounded. This proves divergence at equality and the stated transition. No conditional independence of curvature and victory was used.

## 6. Optional shorter comparison without tangent monotonicity

The same scalar loading argument also avoids the monotonicity calculation and the two time changes in time_change.md. The only required estimate is (7) there, whose derivation uses no monotonicity of the standardized limiting correlation. On \([0,L]\) suppose \(Q(u,v)\) is either standardized contrast covariance and \(d=v-u\ge0\). Then for a sufficiently small fixed \(\epsilon>0\),
\[
 |Q(u,v)-R(d)|\le\epsilon\,\min(1,d^2)e^{-\alpha d}
       [e^{-pu}+e^{-\eta(L-v)}].
\]
This follows by increasing \(A_0\) and decreasing \(b\), since the two coefficients before absorbing constants are \(A_0^{-p}\) and \(b^\eta\). For the atom the first term can be omitted. Both processes satisfy (B) uniformly without a time change. Indeed the correlations on \(d\le1\) have a fixed positive lower bound (take \(\epsilon\) small), and the unit-block expected absolute suprema are uniformly bounded by the mean-square logarithmic derivative bound. Regressing on the first coordinate and using Markov's inequality on the independent residual proves the uniform level \(-1\) probability.

Choose \(\beta<\min(\alpha,p/2,\eta/2)\) small enough that
\[
 \operatorname{sech}(\beta d)-R(d)\ge c\min(1,d^2)e^{-\beta d}.
\]
The same proof as in §2 gives this strict margin. Shrink \(\epsilon\) so the bound also holds with \(Q\) in place of \(R\), with constant \(c/2\). For either base process \(T\) with covariance \(D=R\) or \(Q\), add one independent standard normal with coefficient \(m(u)=e^{-\beta u}+e^{-\beta(L-u)}\), then divide by \(\sqrt{1+m(u)^2}\). Denote the resulting covariance by \(D'\). As \(|(\log m)'|\le\beta\),
\[
 \frac{2m(u)m(v)}{m(u)^2+m(v)^2}\ge\operatorname{sech}(\beta d).
\]
The arithmetic-mean denominator bound of §2 and \(m\le2\) now give
\[
 D'-D\ge c'\min(1,d^2)e^{-\beta d}[m(u)^2+m(v)^2]
       \ge |Q-R|
\]
for small enough \(\epsilon\). The last step uses \(2\beta\le p,\eta\). Thus \(R'\ge Q\) and \(Q'\ge R\), where primes denote this loading. For each process the loading raises persistence by at most a bounded factor by (B), since the sum of the unit-block maxima of \(m\) is bounded independently of \(L\). Comparing in both directions gives the requisite bounded ratios. This argument covers the positive-\(x\) projection and the zero projection of §3 and does not require an explicit formula for \(R'\) as a derivative.
