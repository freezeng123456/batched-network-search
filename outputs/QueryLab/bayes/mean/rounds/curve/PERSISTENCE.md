# A universal leaf exponent from Gaussian persistence

On any fixed graph in [the allocation result](DESIGN.md) let x measure distance to a leaf from its incident edge. Write \(\alpha=\nu-2\in(0,1)\). Let B be standard two-sided fractional Brownian motion of index \(\alpha\), with stationary increments and \(B(0)=0\). Define
\[
 J(t)=\int_0^t(t-u)(B(u)+B(-u))\,du,\qquad
 Z(v)=\frac{J(e^v)}{e^{\nu v}\sqrt{\operatorname{Var}J(1)}}.
\]
Then Z is stationary of unit variance. Set
\[
 p(L)=\Pr(Z(v)\le0,\ 0\le v\le L),\qquad
 \theta_\alpha=\inf_{L>0}-L^{-1}\log p(L).
\]
The proposed logarithmic asymptotic is
\[
 \boxed{\displaystyle
 \Pr(x\text{ maximizes }f\mid f'(x)=0)=x^{\theta_\alpha+o(1)},\quad
 \rho_*(x)=x^{-(1-\theta_\alpha)/(1+2a)+o(1)} .}
 \tag{1}
\]
The same exponent applies to every leaf regardless of topology or edge length. Here \(0<\theta_\alpha\le\alpha\), and \(a=(\nu-1)/(2\nu+1)\). These are logarithmic powers. No multiplicative asymptotic equivalent is claimed. At \(\nu=5/2\), \(B(u)+B(-u)\) is \(\sqrt2\) times standard Brownian motion on the positive half-line. Thus the exponent is the persistence exponent of **twice integrated Brownian motion**. The faster computed power \(1/2\) from a direct derivative-sign bound is only an upper bound for this exponent.

The [interval estimate](leaf_weight.md) and [far comparison](LEAF_DESIGN.md) are inputs. We give the block argument explicitly to justify the passage from local convergence to a probability vanishing on a growing time interval.

## 1. Tangent field

Let \(p_0=2\alpha,\ G(s,t)=L_0(s,0)+L_0(0,t)-L_0(s,t)\), where \(L_0(s,t)=E|sU-tV|^{p_0}\) and U,V are independent uniforms on \([-1,1]\). This is the G of the interval proof. Its monotonicity and the bound there give \(G(s,t)\asymp\min(s,t)^{2\alpha}\). The averaged process \(s^{-1}\int_0^s(B(u)+B(-u))du\) has covariance \(2G(s,t)\) by the fractional Brownian covariance formula. Integrating against \(s\,ds\) gives J. In particular
\[
 0<c e^{-\alpha|v|}\le R(v):=E Z(0)Z(v)\le C e^{-\alpha|v|}.
 \tag{2}
\]
Indeed for \(s\le t\) the double integral with weights \(uv\) on \([0,s]\times[0,t]\) is comparable to \(s^{2+2\alpha}t^2\), using the top halves for a lower bound.

The stationary persistence probability is positive on each fixed interval. Regress on \(Z(0)\), whose regression coefficient has a positive minimum by (2), and use continuity of the independent remainder. Nonnegative correlations and Gaussian comparison with independent blocks give \(p(L+M)\ge p(L)p(M)\). Thus \(-\log p(L)/L\to\theta_\alpha\) by tiling and monotonicity. The probability decays at least exponentially by sampling at a sufficiently large fixed spacing. The off-diagonal row sums of correlations are then below \(1/4\), so the same determinant and orthant estimate as in [the leaf lemma](leaf_persistence.md) applies. This proves \(0<\theta_\alpha<\infty\).

Use \(P,D,Y\) from [the far comparison](LEAF_DESIGN.md) and for \(x<t\le b\) define
\[
 V_x(t)=P(f(t)-f(x))=\int_x^t s\,P D_s\,ds .
\]
Also consider its comparison version \(\widetilde V_x(t)=\int_x^t s\,d_s U_s\,ds\) with U the near process after rank-one subtraction in that proof. Here \(d_s=1-x/s\), and this U is unrelated to the auxiliary uniform variable above. In both cases the integrated derivative covariance is nonnegative on the near block. For \(2x\le t\le b\) the standard deviations are comparable to \(t^\nu\) by (2) of the far comparison and the preserved pointwise covariance lower bound for U. For the lower bound restrict both integrals to \([3t/4,t]\). For \(2x\le s\le t\le b\), dividing by the respective standard deviations, correlations are at most \(C(s/t)^\alpha\) by the same calculation as for (2).

On every fixed logarithmic interval \([0,L]\), the processes evaluated at \(t=r e^v\) and divided by their pointwise standard deviations converge in law in \(C[0,L]\) to Z whenever \(r\to0,\ x/r\to0\). In fact, for fixed positive u,v the kernel of \(r^{-\alpha}P D_{ru}\) converges to \(c G(u,v)\) by (1)–(4) of the interval proof. Subtract \(D_x\) before projecting, use homogeneity of \(L_0\), and note that the smooth difference in the two coordinates is \(O(r^2)\), the projection correction \(O(r^{4\alpha})\). Both are \(o(r^{2\alpha})\). The additional near subtraction is also \(O(r^{4\alpha})\) in the derivative covariance. The bound by \(C\min(u,v)^{2\alpha}\) on the integrated range permits dominated convergence. Integration therefore gives the covariance limit of \(\sqrt{c/2}\,J\) before variance normalization and after scaling by \(r^{-\nu}\). Tightness follows from bounded rms logarithmic derivatives on this fixed block by the integral representation. The standard deviations after rescaling are bounded away from zero and Lipschitz. All convergence is uniform over any range of starting scales whose largest r and largest \(x/r\) vanish, by the sequential criterion. Fixed-block supremum laws converge at each threshold. The limit supremum has no atoms since, given the independent residual, it is a strictly increasing continuous function of \(Z(0)\) with slopes bounded below by \(\min_{[0,L]} R>0\).

## 2. Lower probability bound

Write \(n=\log(1/x)\) and \(l=\sqrt n\). Use the near/far comparison of [the leaf proof](LEAF_DESIGN.md), choosing b small fixed. In its near block require \(Y_s\le0\) on \(0\le s\le xe^l\), the contrasts \(V_x(t)\le0\) on \(xe^l\le t\le e^{-l}\), and \(Y_s\le0\) on \(e^{-l}\le s\le b\). Also impose the same far block as before. These conditions suffice for global maximality. The comparison still applies because all displayed contrasts are positive weighted integrals of near coordinates. Within-block covariances are preserved, and after conditioning the comparison scalar to lie between \(-1\) and zero the near constraints follow from the corresponding U and \(\widetilde V_x\) constraints. The far part costs a fixed positive factor.

All covariances among the latter near constraints are nonnegative, so their simultaneous probability is bounded below by the product over any split into blocks. The first and last derivative intervals together cost at worst \(\exp(-C(1+l))\). For clarity, on \([0,2x]\) the positive lower bound follows by regression on \(U_x\) as in the leaf proof. On every dyadic interval \([r,2r]\subset[2x,b]\), (2) there bounds the regression coefficients on the standardized \(U_r\) after scaling by \(r^{-\alpha}\) above and away from zero. The expected supremum of the centered residual stays bounded. Indeed \(D_s'\) has rms \(O(s^{\alpha-1})\), projection and covariance subtraction only decrease this bound for \(d_s U_s\), and \(d_s\ge1/2\) with \(|d_s'|\le1/s\) there. Integrate over one interval. Thus each factor is bounded below uniformly, also on truncated final intervals.

Divide the middle log interval into blocks of length L and one remainder, extending the latter to a full overlapping block ending at the right endpoint if necessary. The fixed-block convergence gives a lower bound \(p(L)-o(1)\) per block uniformly. Denoting the desired conditional probability by \(q_x\), we have
\[
 \limsup_{x\downarrow0}\frac{-\log q_x}{n}
 \le -L^{-1}\log p(L).
\]
Take the infimum over L.

## 3. Upper probability bound

Global optimality implies nonpositive contrasts throughout that middle interval. Keep only disjoint length-L blocks with intervening gaps \(g_L=O(\log L)\), for L large. Standardize each contrast process to variance one. Between blocks i and j all correlations are at most \(C e^{-\alpha g_L|j-i|}\). Set \(\delta=L^{-3}\) and increase \(g_L\) so this is at most \(\delta\,2^{-|j-i|}\). Let \(W_i\) be independent copies of the respective standardized blocks and independent of a stationary Gaussian sequence \(\xi_i\) of unit variance and correlation \(2^{-|i-j|}\). The processes
\[
 \sqrt{1-\delta}\,W_i+\sqrt\delta\,\xi_i
\]
have correlations within and across blocks at least as large as the retained ones. Gaussian comparison thus bounds \(q_x\) above by their joint orthant probability.

For k retained blocks the covariance of \((\xi_1,\ldots,\xi_k)\) has spectrum in \([1/3,3]\), by the Fourier series of \(2^{-|j|}\) and the quadratic form of a trigonometric polynomial. Its density is at most \(3^k\) times the product of \(N(0,3)\) densities. Split each scalar integral at \(|\xi_i|=K\sqrt L\). The upper bound is
\[
 q_x\ \le\
 \big[3\{\Pr(\sup_{[0,L]} Z\le 2K/L)+o_x(1)+2e^{-K^2 L/6}\}\big]^k ,
 \qquad k/n\longrightarrow1/(L+g_L).
 \tag{3}
\]
Here L and K are fixed when taking the small-x limit.

The small upward tolerance in (3) does not change the exponential rate. In the Gaussian linear space put \(S_L=c_1\int_0^L Z(v)dv\). Choose \(c_1\) fixed large so that \(E[S_L Z(u)]\ge1\) on the entire interval for \(L\ge1\), using (2). Also \(E S_L^2=O(L)\). Under the tilt by \(\exp(-tS_L-t^2 E S_L^2/2)\), Z acquires mean \(-t E[S_L Z(u)]\), so for \(t=2K/L\) the probability at tolerance t is at most the tilted nonpositive probability. By Hölder with exponent L on the likelihood, for \(L>1\) this is at most
\[
 p(L)^{1-1/L}\exp((L-1)t^2 E S_L^2/2)
 =\exp(-\theta_\alpha L+o(L)).
\]
Choose \(K^2/6>\theta_\alpha\). First take \(x\to0\) in (3) in the negative log per n, then \(L\to\infty\). Since \(g_L/L\to0\), this gives the opposite bound \(\liminf(-\log q_x)/n\ge\theta_\alpha\). Combining both bounds with (1) of [the leaf estimate](LEAF_DESIGN.md) and the [density formula](DESIGN.md) proves (1), including \(\theta_\alpha\le\alpha\).

