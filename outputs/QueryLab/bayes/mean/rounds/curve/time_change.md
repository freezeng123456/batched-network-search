# A stationary persistence law for the leaf weight

Consider the centered graph field of graph_jets.md, with covariance \((I+L)^{-\nu-1/2}\) for the nonnegative Kirchhoff Laplacian on a fixed finite compact metric graph with positive edge lengths. Take \(2<\nu<3\), \(\alpha=\nu-2\), \(p=2\alpha\), \(\eta=\min(p,2-p)\). At any leaf let \(x\) be distance into the incident edge. On its open part use the weight
\[
 w(x)=p_{f'(x)}(0)\Pr(f(x)=\max f\mid f'(x)=0).
\]
All conditionals use Gaussian regression. Constants may depend on the graph and on \(\nu\). I use the local covariance expansion and near/far comparison in leaf_weight.md and LEAF_DESIGN.md, as checked in leaf_design_check.md. The new step keeps value contrasts on the long middle block, making both bounds comparable to the **same** stationary persistence probability.

For independent uniform \(U,V\) on \([-1,1]\) set
\[
 L_0(s,t)=E|sU-tV|^p,\qquad
 G(s,t)=L_0(s,0)+L_0(0,t)-L_0(s,t),\qquad g=G(1,1).
\]
Define the even functions
\[
 D(h)=e^{-\alpha |h|}G(1,e^{|h|})/g,\qquad
 R(h)=\frac{\int_{\mathbb R} e^{-\nu|v|}D(h-v)\,dv}
 {\int_{\mathbb R} e^{-\nu|v|}D(v)\,dv}.
\]
Let \(Z\) denote the continuous centered stationary Gaussian process with covariance \(R\), and let
\[
 P_\nu(l)=\Pr(Z(u)\le0\ \text{for }0\le u\le l).
\]
Then
\[
 \boxed{\quad w(x)\asymp x^{-1}P_\nu(\log(1/x)).\quad} \tag{1}
\]
In particular, with the graph-independent exponent \(\theta_\nu=\inf_{l>0}[-\log P_\nu(l)]/l\),
\[
 w(x)\asymp x^{\theta_\nu-1},\qquad 0<\theta_\nu<\alpha.
 \tag{2}
\]
The strict upper bound on \(\theta_\nu\) uses the discrete interpolation argument of leaf_design_check.md. The older Brownian comparison alone gives \(\theta_\nu\le\alpha\). Section 6 removes any unbounded subexponential factor in the stationary persistence law. A leading constant is not claimed.

## 1. Two Gaussian families that suffice

Use \(D_s=f'(s)/s\), \(D_0=f''(0)\) for the field variables, \(P\) orthogonal projection off \(D_x\), and the derived Gaussian process \(Y_s=\operatorname{sgn}(s-x)PD_s/d_s\), \(d_s=|s-x|/\max(s,x)\), with \(Y_x=xPD'_x\). This notation distinguishes the field variables \(D_s\) from the scalar correlation function \(D(h)\).

Fix the far comparison constants of LEAF_DESIGN.md, then take \(b\) sufficiently small and \(A\ge2\) large. Further changes in these two constants will be made before taking \(x\downarrow0\). For the upper bound use
\[
 H_x^+(s)=PD_s\quad (x\le s\le b).
\]
For the lower bound apply the shared-normal comparison in LEAF_DESIGN.md to the local \(Y\) on \([0,b]\) and all far contrasts \(P(f(y)-f(x))\) on the complement including \(b\). In its notation \(a_s=K E[Y_sY_b]\) and \(U_s\) has covariance \(\operatorname{Cov}(Y)-aa^\top\). Use
\[
 H_x^-(s)=d_s U_s\quad (x\le s\le b).
\]
Extend both families by zero on \([0,x)\) and set
\[
 C_x^\pm(t)=t^{-2}\int_0^t s H_x^\pm(s)\,ds
           =\int_0^1 r H_x^\pm(rt)\,dr.
\]
Writing \(p_x=\Pr(f(x)=\max f\mid f'(x)=0)\), I claim
\[
 c_{A,b}\Pr(C_x^-(t)\le0\text{ on }[Ax,b])
 \le p_x\le
 \Pr(C_x^+(t)\le0\text{ on }[Ax,b]).
 \tag{3}
\]

For the upper bound, \(t^2 C_x^+(t)=P(f(t)-f(x))\). For the lower bound, impose \(Y\le0\) only on \([0,Ax]\), require \(P(f(t)-f(x))\le0\) for \(Ax\le t\le b\), and require all far contrasts nonpositive. These suffice by monotonicity on the initial segment. The middle constraints are positive linear combinations, by integration, of \(Y_s\) for \(x\le s\le b\). The within-local covariance of the joint vector of initial and middle constraints is preserved by replacing \(Y\) with \(U+aZ_0\) for the comparison scalar \(Z_0\). All cross covariances with the far block decrease under the simultaneous replacement there by \(W-cZ_0\). This follows by integrating the original pointwise inequalities with nonnegative weights. Use finite-grid orthant comparison, then continuity. On \(-1\le Z_0\le0\) the constraints suffice with \(U\le0\) on the initial segment, \(C_x^-\le0\) on the middle, and \(W\le-c\) on the far block. As in LEAF_DESIGN.md, the far factor stays uniformly positive for fixed \(b\). The cross covariances between \(U\) and \(C_x^-\) are nonnegative because \(\operatorname{Cov}(U_s,U_t)\ge0\) pointwise. Gaussian comparison against independent copies bounds the joint local probability below by the product. The initial factor stays uniformly positive for fixed \(A\) by the regression on \(U_x\) from the same proof. This proves (3).

Both families satisfy, for \(0<s\le t\le b\),
\[
 \left|E H_x^\pm(s)H_x^\pm(t)-c_*G(s,t)\right|
 \le C(x^p+s^p t^\eta),\qquad c_*>0,
 \tag{4}
\]
with constants independent of \(A,b,x\) after an upper cutoff for \(b\) is fixed. For \(s\ge x\) the singular rectangle replacement error is \(O(x^p)\) by \(0\le L_0(s,x)-L_0(s,0)\le x^p/(p+1)\). The smooth error is \(O(s^2)\) by the first-derivative estimate in the smaller coordinate. Both the projection and the removed rank-one product are \(O(s^pt^p)\). Since \(s^2\le s^p t^{2-p}\), this proves (4) there. For \(s<x\), use \(0\le G(s,t)\le s^p/(p+1)\). This extension to all positive \(s,t\) in the small square is useful for taking averages.

## 2. Stationary limit and strict monotonicity

The kernel \(c_*G\) is positive semidefinite on \((0,\infty)\). Indeed apply (4) to any finite set of dilated sites \(\lambda s_i\), take \(x=\lambda^2\), divide the covariance by \(\lambda^p\), and send \(\lambda\downarrow0\). Let \(H_*\) be the centered Gaussian process with this kernel. By homogeneity the process
\[
 Y_*(u)=(c_*g)^{-1/2}e^{-\alpha u}H_*(e^u)
\]
is stationary of correlation \(D\). The kernel is \(C^2\) away from the axes, including the diagonal, as follows from
\[
 L_0(s,t)=\frac{(s+t)^{p+2}-|s-t|^{p+2}}{2st(p+1)(p+2)}.
\]
Thus \(D\) is even \(C^2\) and \(Y_*\) has a continuous version by Gaussian moment bounds. The scaled average
\[
 e^{-\alpha u} C_*(e^u)
 =e^{-\alpha u}\int_0^1 r H_*(r e^u)\,dr
 =\sqrt{c_*g}\int_0^\infty e^{-\nu v} Y_*(u-v)\,dv
\]
has a positive constant variance. Its standardized covariance is exactly \(R\), because the difference of two exponential integration variables has kernel \(e^{-\nu|v|}/(2\nu)\). The integrals exist in mean square, also pathwise by Fubini and bounded first moments, with a continuous version on compact intervals. The log derivative of the unscaled average is \(H_*(e^u)-2C_*(e^u)\).

I next verify the quantitative monotonicity needed for both directions of comparison,
\[
 -R'(d)\ge c\min(d,1)e^{-\alpha d}\qquad (d>0).
 \tag{5}
\]

First \(D'(d)<0\) for \(d>0\). For \(d>0\) let \(B(d)=G(1,e^d)\). The binomial expansion of \(L_0\) gives
\[
 B(d)=\frac1{p+1}-\sum_{j\ge1} a_j e^{-\lambda_j d},
 \quad \lambda_j=2j-p,\quad
 a_j=\frac{\binom{p+2}{2j+1}}{(p+1)(p+2)}.
\]
Write \(J(d)=B'(d)-\alpha B(d)\), so \(D'(d)=e^{-\alpha d}J(d)/g\). By evenness and unit variance \(J(0)=0\) and \(J'(0)=gD''(0)\le0\). For \(d>0\),
\[
 J'(d)=-\sum_{j\ge1} a_j\lambda_j(\lambda_j+\alpha)e^{-\lambda_jd}.
\]
If \(p\le1\), this is strictly negative since \(a_1>0\), \(a_j\ge0\). If \(p>1\), only the first term on the right is negative. Multiplying by \(e^{\lambda_1d}\) leaves a negative constant plus a strictly decreasing sum of positive exponentials. Its limit at zero equals \(J'(0)\le0\) by the established \(C^2\) regularity, proving strict negativity on \((0,\infty)\) also in this case. This proves the claim. The expansion gives \(D(d)\sim [g(p+1)]^{-1}e^{-\alpha d}\) and \(-D'(d)\sim\alpha [g(p+1)]^{-1}e^{-\alpha d}\) at infinity.

Let \(N=\int e^{-\nu|v|}D(v)\,dv\). Differentiating the convolution via its exponential factor gives
\[
 R'(d)=\frac\nu N\int_0^\infty e^{-\nu v}
            [D(d+v)-D(d-v)]\,dv<0
 \qquad(d>0).
\]
Since \(N<2/\nu\), differentiating again yields \(R''(0)=\nu^2-2\nu/N<0\). At infinity dominated convergence using \(|D'(z)|\lesssim e^{-\alpha|z|}\) and \(\nu>\alpha\) gives a finite strictly positive limit of \(-e^{\alpha d}R'(d)\). Compactness for the remaining distances proves (5). Similarly \(0<R(d)\le C e^{-\alpha d}\).

## 3. Uniform errors through the diagonal

Suppress the family sign. Put \(t_u=Ax e^u\) and \(l_x=\log(b/(Ax))\). For \(u\in[0,l_x]\) let
\[
 F_x(u)=t_u^{-\alpha}C_x(t_u),\qquad
 \dot F_x(u)=t_u^{-\alpha}[H_x(t_u)-\nu C_x(t_u)].
\]
The second formula follows by differentiating the integral at its upper endpoint. No derivative of the covariance expansion is required. Define \(F_*,\dot F_*\) identically with the limiting field, and set
\[
 E_{uv}=(x/t_u)^p+t_v^\eta
 \qquad(0\le u\le v\le l_x).
\]
For \(i,j\in\{0,1\}\), \(d=v-u\),
\[
 \left|E[F_x^{(i)}(u)F_x^{(j)}(v)]-
 E[F_*^{(i)}(u)F_*^{(j)}(v)]\right|
 \le C e^{-\alpha d} E_{uv}. \tag{6}
\]
Indeed each constituent is an evaluation or integrated evaluation of (4) where the smaller site is at most \(t_u\) and the larger at most \(t_v\), even if their order reverses inside the averages. Dividing by \((t_ut_v)^\alpha\) gives (6). The limiting matrix entries are themselves \(O(e^{-\alpha d})\) by the analogous bound on \(G\).

Let \(\sigma_x(u)=\|F_x(u)\|_2\) and \(T_x=F_x/\sigma_x\). The limit \(\sigma_*=\|F_*\|_2\) is a positive constant. Taking \(A\) large and \(b\) small ensures \(\sigma_x\ge\sigma_*/2\). By (6) at equal points,
\[
 |\sigma_x(u)-\sigma_*|+|\dot\sigma_x(u)|\le C E_{uu}
\]
using \(\dot\sigma_x=E[F_x\dot F_x]/\sigma_x\). Therefore (6) also holds for the two standardized processes and their first derivatives, by the product rule and \(E_{uu},E_{vv}\le E_{uv}\).

For \(R_x(u,v)=E T_x(u) T_x(v)\) this immediately gives the large-separation bound. For \(d\le1\) use unit variances to write
\[
 1-R_x(u,v)=\tfrac12\int_u^v\int_u^v E[\dot T_x(y)\dot T_x(z)]\,dy\,dz.
\]
Every ordered pair in this square has endpoint error at most \(E_{uv}\). Subtract the identical limiting expression with stationary correlation \(R\), and combine both estimates to obtain
\[
 |R_x(u,v)-R(d)|\le C\min(d^2,1)e^{-\alpha d}E_{uv}. \tag{7}
\]
All constants in (6) and (7) remain valid as \(A\) increases and \(b\) decreases, with the same initial comparison coefficient \(K\) fixed. This quadratic near-diagonal error supplies the margin required by the vanishing derivative of \(R\) at zero.

## 4. Two time changes of bounded total cost

Set \(e(z)=(x/t_z)^p+t_z^\eta\), \(I_{uv}=\int_u^v e(z)\,dz\). Direct integration yields
\[
 I_{uv}=(x/t_u)^p\frac{1-e^{-pd}}p+
 t_v^\eta\frac{1-e^{-\eta d}}\eta
 \ge c_1\min(d,1) E_{uv},\qquad
 I_{0l_x}\le A^{-p}/p+b^\eta/\eta.
\]
Define \(\tau_\pm(u)=u\pm M\int_0^u e(z)\,dz\) with \(M\) a sufficiently large fixed constant. Increase \(A\) and decrease \(b\) once more to ensure \(M\sup e\le1/2\) and \(M I_{0l_x}\le1\). Both time changes then increase, and \(M I_{uv}\le\min(d/2,1)\). For all \(z\) between \(d-M I_{uv}\) and \(d+M I_{uv}\), (5) gives
\[
 -R'(z)\ge c_2\min(d,1)e^{-\alpha d}
\]
when \(d>0\), with \(c_2\) independent of \(M,A,b,x\). Thus either correlation change in absolute value is at least \(M c_1c_2\min(d^2,1)e^{-\alpha d}E_{uv}\). Choose \(M>C/(c_1c_2)\) for the constant in (7) and choose \(A,b\) accordingly. This proves for **both** families
\[
 R(\tau_+(v)-\tau_+(u))\le R_x(u,v)\le
 R(\tau_-(v)-\tau_-(u)).
\]
Gaussian orthant comparison and continuity on compact intervals now give
\[
 P_\nu(l_x+1)\le
 \Pr(C_x^\pm(t)\le0\text{ on }[Ax,b])
 \le P_\nu(l_x-1)
\]
for all sufficiently small \(x\), since the images of the time changes are full intervals of lengths within one of \(l_x\).

## 5. Persistence and scope

The probability \(P_\nu(l)\) is positive for fixed finite \(l\). Regress on \(Z(0)\) whose coefficient has a strictly positive minimum on this compact interval, then use that the continuous independent residual has almost surely bounded supremum. Nonnegative correlations and Gaussian comparison against independent copies on two adjacent intervals yield
\[
 P_\nu(l+m)\ge P_\nu(l)P_\nu(m).
\]
Consequently shifting the argument by any bounded amount changes the probability by at most a bounded factor in both directions. Since \(l_x=\log(1/x)+\log(b/A)\), (3) and \(p_{f'(x)}(0)\asymp 1/x\) prove (1).

Subadditivity of \(-\log P_\nu\) yields the asserted logarithmic limit by dividing a long interval into copies of a fixed length and one bounded remainder. The exponent is positive since \(R(d)\lesssim e^{-\alpha d}\) permits a fixed mesh with absolute off-diagonal row sums at most \(1/4\). The Gaussian density comparison of graph_jets.md then bounds an orthant of \(n\) grid samples by \((\sqrt{5/3}/2)^n\). Finally, the strict lower-probability power of leaf_design_check.md gives \(\theta_\nu\le\gamma<\alpha\). This proves (2) at the level of logarithmic exponents. In particular the logarithmic exponent of the optimal first arclength density conditional on DESIGN.md is \((\theta_\nu-1)/(1+2a)\), \(a=(\nu-1)/(2\nu+1)\). This proof leaves the value of \(\theta_\nu\), possible asymptotic prefactors, and comparison constants between different leaves unresolved.

## 6. Uniform multiplicative constants via the conditional endpoint law

The following argument removes the possible subexponential factor. In fact it applies to any continuous centered stationary unit-variance Gaussian process with correlation satisfying
\[
 0<c_0e^{-a|u|}\le R(u)\le C_0e^{-a|u|},\qquad a>0.
 \tag{8}
\]
Our \(R\) satisfies (8) by §2, including the lower bound by convolution of \(D\) and the positive exponential kernel. Write \(P(T)\) for its nonpositive persistence probability and \(A_T\) for the event on \([0,T]\).

**The endpoint under persistence has a uniform Gaussian tail.** First work on a finite set of sites \(s_i\in[0,T]\) including \(0\), and let \(A\) be nonpositivity at these sites. Define
\[
 f(b)=\log\Pr(Z(s_i)\le b_i\ \forall i).
\]
This is finite at every vector \(b\), by regressing on \(Z(0)\) and using the strictly positive coefficients. It is concave by the log-concavity of Gaussian marginals on convex sets. Explicitly, represent the vector as \(B\xi\) for a standard normal vector \(\xi\). The function \(e^{-\|\xi\|^2/2}\mathbf1_{B\xi\le b}\) is jointly log-concave, and integration over \(\xi\) preserves log-concavity by Prékopa’s theorem. This representation also covers singular covariance matrices.

For completeness the integration step follows one coordinate at a time. For a nonnegative jointly log-concave integrand \(q(y,z)\), fix two parameter values \(y_i\) with positive finite slice integrals \(m_i\) over scalar \(z\). Let \(z_i(u)\), \(0<u<1\), be the quantiles of the normalized slices. The densities are positive and continuous in the interiors of their interval supports, so \(z_i'=m_i/q(y_i,z_i)\). At the convex combination \(y_\lambda=(1-\lambda)y_0+\lambda y_1\), integrate along \(z_\lambda=(1-\lambda)z_0+\lambda z_1\). Log-concavity and arithmetic-geometric mean give
\[
 q(y_\lambda,z_\lambda)z_\lambda'
 \ge [q(y_0,z_0)z_0']^{1-\lambda}[q(y_1,z_1)z_1']^\lambda
 =m_0^{1-\lambda}m_1^\lambda.
\]
Integration over unit \(u\)-length proves the marginal inequality. A zero-mass slice is trivial. The Gaussian envelope makes the successive slice integrals finite.

Take any supergradient \(g_i\) at zero, so \(f(b)\le f(0)+\sum_i g_i b_i\), whose existence follows by finite concavity on the whole Euclidean space. Each \(g_i\ge0\) by monotonicity. For the sites \(I\) in any unit interval, Gaussian comparison with independent copies inside and outside that interval gives
\[
 \Pr(Z(s_i)\le-\mathbf1_{i\in I}\ \forall i)
 \ge \Pr(Z(s_i)\le0\ \forall i\notin I)\,
     \Pr(Z(s_i)\le-1\ \forall i\in I)
 \ge \Pr(A) p_1,
\]
where \(p_1=\Pr(\sup_{[0,1]}Z\le-1)>0\) by the same regression as in §5. Taking logarithms and applying the tangent bound at \(-\mathbf1_I\) gives
\[
 \sum_{i\in I}g_i\le-\log p_1.
\]
Partitioning the sites into unit bins from zero and using (8) now bounds \(\sum_i g_i R(s_i)\le C\) uniformly in the grid and its length. Gaussian exponential tilting at the endpoint gives for \(t\ge0\)
\[
 E[e^{-tZ(0)}\mid A]
 =\exp\{t^2/2+ f((tR(s_i))_i)-f(0)\}
 \le e^{t^2/2+Ct}.
 \tag{9}
\]
Take increasing finite grids dense in \([0,T]\), retaining the endpoint, and use dominated convergence for each fixed \(t\). Since \(P(T)>0\), (9) holds conditioned on \(A_T\). Chernoff's inequality gives
\[
 \Pr(-Z(0)\ge y\mid A_T)\le e^{-(y-C)_+^2/2},
 \qquad
 \sup_T E[e^{\kappa Z(0)^2}\mid A_T]<\infty
 \quad (0<\kappa<1/2).
 \tag{10}
\]
The last estimate uses \(Z(0)\le0\) on \(A_T\). By time reversal it holds at either endpoint.

**Comparing two blocks.** Fix \(r\in(0,1)\) and a gap \(l>0\) large enough that \(C_0 e^{-a l}\le r c_0^2\), so
\[
 R(s+l+t)\le r R(s)R(t)\qquad(s,t\ge0).
\]
Consider two blocks of lengths \(S,T\), separated by this gap, indexed by distances \(s,t\) outward from the two facing endpoints. Ignoring constraints in the gap gives an upper bound on \(P(S+l+T)\). Replace the two blocks by two copies of the stationary field, coupling only their endpoint normals with correlation \(r\) and leaving their two regression residuals independent of each other and of both endpoints. This preserves within-block covariances and increases cross covariances to \(rR(s)R(t)\), hence increases the orthant probability by Gaussian comparison.

Relative to independent blocks, the new law has likelihood ratio at the two endpoint values \(u,v\)
\[
 k_r(u,v)=\frac1{\sqrt{1-r^2}}
 \exp\left(\frac{2ruv-r^2(u^2+v^2)}{2(1-r^2)}\right)
 \le \frac1{\sqrt{1-r^2}}
 \exp\left(\frac r{2(1+r)}(u^2+v^2)\right).
\]
By (10) this ratio has uniformly bounded expectation under the two independent blocks conditioned on their respective persistence events. Hence
\[
 P(S+T)P(l)\le P(S+l+T)\le C' P(S)P(T).
\]
The first inequality uses the positive-association comparison of §5. Since \(P(l)>0\), a constant \(C_*\ge1\) satisfies
\[
 P(S)P(T)\le P(S+T)\le C_*P(S)P(T).
\]
Iterate at \(nT\), take \(n\)-th roots and pass to the limit from §5. This proves
\[
 C_*^{-1}e^{-\theta_\nu T}\le P_\nu(T)\le e^{-\theta_\nu T}.
\]
Combining with (1) removes all subpower ambiguity and gives **matching powers at each leaf**. The argument yields bounded ratios, without showing convergence to a single positive prefactor.
