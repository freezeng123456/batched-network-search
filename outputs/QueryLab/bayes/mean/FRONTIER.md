# The price of robustness in two-dimensional Matérn search

Use [the expected-gap model](SHARP.md) in dimension two, \(T^\zeta\le L\le T\), \(L/T\to\lambda\), with continuum visits or a dense uniform cloud satisfying \(Nb^2/L\to\infty\). Both the cloud and continuous benchmarks work. The learner knows the flat torus and prior. Write
\[
 U=D/(b^2/L),\quad V=\frac{C}{2q_*(1-\lambda q_*)^{2a}\sqrt{\det A}},
 \quad q_*=\min(1,1/[\lambda(1+2a)]) .
\]
Here D is the gap of the best true value among at most L reported distinct visits. Take \(L=T\) to score all visits. Use \(q_*=1\) for \(\lambda=0\). A is the negative Hessian at the global maximum, \(C\) the sharp gradient coefficient and \(a=(\nu-1)/(2\nu)\). The randomness of V is part of the answer. Use the unit-area regular hexagon moments
\[
 j_1=5/(18\sqrt3),\quad j_2=14/405,\qquad
 A_v=8\pi j_1 v,\qquad B_v=32\pi^2 j_2 v^2 .
\]
Set \(\overline A=E A_V,\ \overline B=E B_V\). By [the curvature estimate](POWERS.md) §1 these two quantities and \(E B_V|\log V|\) are finite.

[Prior art](PRIOR.md) · [Independent audit](FRONTIER_AUDIT.md) · [Limiting law](LAW.md) · [Scalar implementation](frontier.py) · [Independent quadrature](test_frontier.py)

The Gaussian tail and endpoint ratio have direct precedents in quantization. Here the location and curvature must be learned from noisy readings, and extra visits used for coverage are charged to the observation budget. The explicit intermediate curve resolves the choice of list when both moments matter.

## Conclusions

* The optimal asymptotic mean of U is \(\overline A\). The optimal asymptotic second moment is \(27\overline B/8\).
* A policy attaining that second moment can have mean \(9\overline A/8\), and no such policy can have smaller limiting mean. Thus **12.5% is the minimum extra mean loss for optimal root-mean-square loss**. The ratio is independent of the unknown Hessian distribution.
* Among sequences approaching the optimal mean the normalized second moment necessarily diverges. More quantitatively let \(R(\epsilon)\) be the infimum of \(\limsup E U^2\) among sequences with \(\limsup E U\le\overline A+\epsilon\). Then
\[
 \boxed{\displaystyle
 R(\epsilon)=\overline B\log(\overline B/\epsilon)
       + E\!\left[B_V\left(\tfrac12-\log(2B_V/A_V)\right)\right]+o(1)
       \quad(\epsilon\downarrow0).}                                   \tag{1}
\]
The limit is first in the horizon at fixed tolerance in the *mean*, then in that tolerance. Equation (1) makes no universal claim about divergence speed along horizon-dependent sequences.

These are asymptotic optimization statements. They do not imply a finite-sample gain for any of the earlier simulated policies.

## 1. Conditional tradeoff for a known density

For \(v,\theta>0\) define
\[
 F(v,\theta)=\inf_{s>0,\int_0^1s=1}
       \int_0^1 \left(\frac{A_v}{s(y)}
                      +\frac{\theta B_v}{y s(y)^2}\right)\,dy.           \tag{2}
\]
The functions are measurable. We first explain the meaning of (2). Let \(Y\sim N(0,\Gamma)\) in two dimensions, with \(\Gamma\succ0\). Choose up to n points P to minimize
\[
 E[Q+\theta Q^2],\qquad Q=(L/2)d(Y,P)^2.
\]
When \(n,L\to\infty\) at comparable rates, this minimum equals
\[
                  F\left(\frac{L\sqrt{\det\Gamma}}{2n},\theta\right)+o(1)
                                                                         \tag{3}
\]
uniformly on compact positive ranges of the ratio, spectra and \(\theta\).

**Geometric input.** For uniform density on a square of area S with k arbitrary centers, the average of distance to the power \(2j\) is at least \(j_j(S/k)^j\), \(j=1,2\), for \(k\ge2\). This is [G. Fejes Tóth's convex-domain inequality, p. 261](https://link.springer.com/content/pdf/10.1007/s00454-007-1337-4.pdf#page=3). For the unit hexagon with apothem \(d=(2\sqrt3)^{-1/2}\), the two moments are \(6d^{2j+2}\int_{-\pi/6}^{\pi/6}\sec^{2j+2}u\,du/(2j+2)\), giving the constants above. Both bounds are approached by the **same** triangular lattice. Namely take a hexagonal tiling of density \((1-k^{-1/4})k/S\), keeping all centers whose cells meet the square. Boundary cells cost \(O(\sqrt k)\) points by a strip-area bound. The number fits eventually. Summing the full-cell integrals over intersecting cells gives the required simultaneous upper estimates. The geometric and general density allocation precedents include [Dereich and Vormoor, Lemma 2.3 and §§3–5](https://arxiv.org/pdf/1010.4248#page=7).

**Local allocation.** In physical coordinates x, write g for the Gaussian density, \(d(x)\) for the fraction of centers per unit area and \(c=L/(2n)\). The limiting problem is
\[
 \inf_{\int d\le1}\int g(x)\left[\frac{j_1 c}{d(x)}
                           +\frac{\theta j_2 c^2}{d(x)^2}\right]dx.   \tag{4}
\]
A zero density on a set of positive area gives infinite cost. To read (4), put \(x=\Gamma^{1/2}z\) and \(u(z)=\sqrt{\det\Gamma}\,d(x)\). By strict convexity and radial symmetry average u over rotations. Put \(y=e^{-|z|^2/4}\) and \(u(z)=ys(y)/(4\pi)\). Then \(dz\) in radial integration becomes \(4\pi\,dy/y\) and \(\phi_2(z)dz\) becomes \(2y\,dy\) in increasing y order. This is (2), and any unused budget can improve the cost. The strictly positive optimal density from §3 is continuous, has finite cost and equalizes marginal benefit to a positive constant price. This also certifies equality with the price dual over all densities, including nonradial ones.

Here are details of the passage to (4). For a lower bound take a large square, subdivided into finitely many smaller squares. Assign each actual center to at most one square. Add to each square a mesh of its boundary at spacing \(n^{-3/4}\), costing \(o(n)\) for this fixed partition. Its local distance is at most the global distance plus \(O(n^{-3/4})\), since a segment going outside crosses the boundary. For powers two and four, Young's inequality bounds the local scaled costs above by \(1+\delta\) times the global costs plus \(o(1)\) at fixed \(\delta>0\). Replace the density by its infimum on each square. Apply the geometric inequality locally with center density equal to local count divided by n times area in the denominator, namely \(d_i=k_i/(n S_i)\). Total assigned mass is at most \(1+o(1)\). For any fixed price \(\mu>0\) add \(\mu d_i\) to the local cost per unit area and minimize pointwise, subtracting \(\mu(1+o(1))\) globally. Refine the mesh on the fixed large square, exhaust the plane by monotone convergence of the nonnegative pointwise infimum, then let \(\delta\downarrow0\). Use the optimal price for (4). This proves the lower bound without a hypothesis that the center counts already have a density.

For the upper bound reserve fraction \(\delta\) of n for [the safety grid](SHARP.md) (3). Its scaled cost outside a large square tends to zero as the square grows, uniformly for fixed \(\delta\), by Gaussian tails. On the fixed square use the optimal density with factor \(1-2\delta\). Allocate counts by flooring n times the integrated masses of the small squares. Use the simultaneous hexagonal upper construction in each, with the supremum of g for weighting. Pass to the limit in n, refine the finite partition, enlarge the region and send \(\delta\downarrow0\). This proves (3). Uniformity follows by subsequences, transporting lists by a near-identity linear map between converging covariances and comparing the positive cost coefficients multiplicatively. This argument is specialized to two dimensions. Separate Zador bounds for two losses would not by themselves prove simultaneous attainment in another dimension.

## 2. Transfer through a noisy search

For every fixed \(\theta>0\),
\[
        \lim_T\inf_\pi E[U+\theta U^2]=E F(V,\theta).                  \tag{5}
\]
In the lower bound use the conditional normal experiment in [SHARP §2](SHARP.md). With K inner reports augment their list by \(\lceil\delta L\rceil\) safety centers as in its equation (4). Clip at M for the TV comparison of the weighted objective. On compact spectral ranges the tail cost of augmentation vanishes as M grows, since the enlarged list has normalized weighted loss bounded by \(C_{\delta,\theta}(1+|z|)^8\) for standard Gaussian z. Outer reports cannot enter a fixed clipping level with nonvanishing probability. Apply (3) with \(n=K+\lceil\delta L\rceil\). Its first argument is bounded below up to a vanishing error by
\[
        \frac{C}{2(K/L+\delta)(1+\epsilon-K/T)^{2a}\sqrt{\det B}}
\]
where B is the augmented posterior negative Hessian and \(\epsilon T\) the analyst's extra observation cap. Here \(B-A=o_p(1)\). The function F increases in v and is continuous on positive parameters by multiplicative comparison. Maximize the denominator over \(K/L\in[0,1]\). Exhaust spectral ranges and send the two small budget fractions to zero as in SHARP. This gives the right side of (5) as lower bound, with the same \(q_*\) for every \(\theta\).

For attainment use [POWERS](POWERS.md) §§2–3 at \(p=2\), including the anisotropic insurance and final safety grids. In dimension two condition (1) there has no required inequalities at \(p=2\), and there is slack up to some \(p'>2\) for every \(\zeta>0\). For the main list at the fitted Gaussian, use a measurable minimizer up to \(o(1)\) of the weighted normalized criterion in (3), keeping a fixed safety fraction \(\delta\) separate. Countable rational search suffices. The conditional TV step works for clipped costs. The \(p'\)-moment control just cited uses only the safety grid and backup, hence is unchanged by this main objective. It lets the clipping level grow, including the snapping cost. The main list alone has limiting first argument \(V/(1-\delta)\) in successive stencil limits, so let \(\delta\downarrow0\). The cost is bounded in the limit by a constant times \(V+V^2\) by using any fixed density with finite integrals in (2). This proves (5). The cloud benchmark transfer uses the \(L^2\) discretization bound and the bounded second moments on any sequence with bounded weighted cost.

## 3. One scalar equation for the entire frontier

Define \(\tau=\theta B_v/A_v\). Solve for \(r_0>1\) by
\[
 \omega=r_0(r_0^2-1),\quad
 \ell=\log\!\frac{r_0^2}{r_0^2-1},\quad
 H=r_0+\tfrac{\omega}{2}\ell,\qquad
       \tau=\frac{\omega}{2H}
            =\frac{1}{2/(r_0^2-1)+\ell}.                              \tag{6}
\]
The right side increases continuously from zero to infinity. For \(0<y\le1\), take the unique \(z\ge r_0\) with \(z^3-z=\omega/y\) and use \(s(y)=z/H\). Since
\[
 \int_0^1 z\,dy=r_0+\omega\int_{r_0}^\infty\frac{dz}{z(z^2-1)}=H,
\]
this is feasible. It satisfies \(H^2s^3=s+2\tau/y\), the stationarity equation for (2) with strictly positive mass multiplier \(A_v H^2\). The pointwise objective is strictly convex, so it gives the unique minimizer up to null sets. This supplies the constant price used in §1.

The normalized factors for the two losses are
\[
 \begin{aligned}
 P(\tau)&=\int_0^1\frac{dy}{s(y)}
   = H\left[\frac1{r_0}-\frac{\omega}{2}(\ell-1/r_0^2)\right],\\
 Q(\tau)&=\int_0^1\frac{dy}{y s(y)^2}
   = H^2\left[\ell+\frac1{2r_0^2}\right].
 \end{aligned}                                                       \tag{7}
\]
For the first equality integrate \(1/z\) by parts using \(y=\omega/(z^3-z)\). For the second integrate \(z^{-3}+2/[z(z^2-1)]\) from \(r_0\) to infinity. A check is \(P+2\tau Q=H^2\). Thus \(F=A_v P+\theta B_v Q\).

The achievable frontier in the plane of mean and **second moment** is parametrized by
\[
         M(\theta)=E[A_V P(\theta B_V/A_V)],\quad
         R_\theta=E[B_V Q(\theta B_V/A_V)].                             \tag{8}
\]
To verify attainability, the two optimality inequalities at distinct positive weights imply that Q decreases and P increases strictly. Equality would force the same density, whereas the mean-only optimizer \(s=1\) and the second-moment-only optimizer \(s=(2/3)y^{-1/3}\) differ, and subtracting two stationarity equations would require both at once. Equations (6)–(7) give continuity, \(P(0+)=1,\ Q(0+)=+\infty,\ P(\infty)=9/8,\ Q(\infty)=27/8\). In the last case one can use \(z(y)/r_0\to y^{-1/3}\), \(H/r_0\to3/2\) with comparable bounds once \(r_0\ge2\). The second moment at fixed positive \(\theta\) is integrable by testing (2) with the second-moment-only optimizer. Local domination in \(\theta\) follows from monotonicity. The two optimality inequalities now give
\[
                   \frac{d}{d\theta} E F(V,\theta)=R_\theta .
\]
On a sequence attaining (5) at a fixed weight, compare the costs at that weight plus and minus a small increment with their limiting optima. The two difference quotients force the actual second moments to converge to \(R_\theta\). Subtraction gives convergence of the means to \(M(\theta)\). Conversely any sequence whose limsup mean is at most \(M(\theta)\) has liminf second moment at least \(R_\theta\) by (5).

In particular \(R(\epsilon)=R_\theta\) for the unique solution of \(M(\theta)=\overline A+\epsilon\) when \(0<\epsilon<\overline A/8\). At and above that endpoint a slow deterministic diagonal of attaining sequences with \(\theta\to\infty\) attains \(27\overline B/8\), which is also the unconditional optimum by [POWERS](POWERS.md). For any sequence attaining that second moment, (5) gives limiting lower mean at least \(M(\theta)+\theta(R_\theta-27\overline B/8)\ge M(\theta)\) for each fixed weight. Let \(\theta\to\infty\). This proves the minimum extra mean claim. Similarly any sequence attaining the mean has divergent second moments by taking \(\theta\downarrow0\).

## 4. The small-allowance expansion

As \(\tau\downarrow0\), (6) gives \(r_0^2-1=2\tau+O(\tau^2|\log\tau|)\). Substitution into (7) gives
\[
           P(\tau)=1+\tau+o(\tau),\qquad
           Q(\tau)=\log(1/(2\tau))+1/2+o(1).
\]
For integration, \((P-1)/\tau\) is bounded over all positive \(\tau\) by the expansion, continuity and bounded P. Also \(Q(\tau)-\log(1/(2\tau))-1/2\) is bounded by \(C(1+\log_+\tau)\). Since \(B_V/A_V\) is proportional to V, the integrability at the start of this note gives
\[
 M(\theta)-\overline A\sim\theta\overline B,\qquad
 R_\theta=\overline B\log(1/\theta)
       +E[B_V(1/2-\log(2B_V/A_V))]+o(1).
\]
Eliminating \(\theta\) proves (1). A vanishing allowance therefore changes the leading squared risk logarithmically. The calculation concerns the algorithm optimized for the stated average constraint. The policy attaining a prescribed point uses the prior to calibrate the weight, and the fitted covariance to adapt the local placement.
