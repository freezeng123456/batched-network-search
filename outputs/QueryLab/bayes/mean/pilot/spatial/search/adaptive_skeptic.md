# Skeptic review of the adaptive Matérn comparison

**Verdict.** The proposed projection and first-entry argument survives for a *Gaussian* field. The claim needs explicit noise, geometry and loss assumptions. At a fixed catalog size the logarithm must be capped. In particular, the excess is exactly zero for \(n=k\).

Let \(X\) be centered jointly Gaussian with unit variance and correlation \(\rho(h)=2^{1-\nu}h^\nu K_\nu(h)/\Gamma(\nu)\) in range units. Fix integer \(d\ge1\), \(\nu>0\), \(1\le p<\infty\). The catalog \(S\subset\mathbb R^d\) is fixed independently of the field, finite of size \(n\), with no diameter restriction. The policy sees the geometry, uses independent randomness and observes \(X(x)+\epsilon\) after visiting \(x\). Take independent \(N(0,\sigma^2)\) noise with fixed finite \(\sigma\), independent of the field. The score \(M_\pi\) is the largest *true* value visited in \(k\) queries. Write \(M=\max_S X\), \(R_p(\pi)=\|M-M_\pi\|_p\). Let \(F\) be any geometry-only farthest-first design of \(k\) sites. For \(b=b_k=\Phi^{-1}(1-1/k)\) and \(q=q(b)\) solving \(b^2(1-\rho(q))=1\), the strengthened claim is
\[
 \sup_{|S|=n}\{R_p(F)-\inf_\pi R_p(\pi)\}
 =\frac{\log H}{b}+O(1/b),\qquad
 H=\min\left\{\frac nk,\left(\frac{\log b}{q}\right)^d\right\}.
\]
The remainder is uniform in \(n\ge k\) as \(k\to\infty\). The proof also works with the best fixed design in place of \(F\), by farthest-first on the upper side and a union bound on the lower side. Maximizing over \(n\) recovers the proposed coefficient. The same leading term holds for \(\sup_\pi\|(M_\pi-M_F)_+\|_p\) maximized over catalogs.

## Points vulnerable to misinterpretation

- The event that a policy eventually **visits the cell itself** can depend on near-field values. Use first entry into a larger neighborhood, at a different radius for each band. Never condition the band on the policy record at the time of a later visit.
- Many almost coincident exterior points make a covariance-inverse argument unsafe. The Fourier dual bound below has no separation condition. Restrict projection to the finite exterior catalog, so the telescoping expansion ends.
- A generic Gaussian concentration bound on a local supremum can lose the normal Mills factor and shift the leading answer by \((\log b)/b\). The direct regression estimate below keeps that factor. A sign argument transfers the estimate to a residual with variable variance.
- The two maxima compared in the loss must live on one coupled sample. Pointwise \((M-M_F)\le(M-M_\pi)+(M_\pi-M_F)_+\) gives the required bound by Minkowski. Subtracting the norms of the two maxima themselves is unjustified.
- Matérn covariance alone is insufficient. For example, replace \(X\) by \(AX\) where \(A\) is independent and equals 0 or \(\sqrt2\) with equal probabilities. Covariance is unchanged, yet for \(p=1\) the upper bound scales by \(\mathbb EA<1\) even if the policy knows \(A\). A field-dependent seed or side information about unvisited sites would also invalidate first-entry independence.

## Estimates used on both sides

Write \(v=1-\rho\) and \(\Psi=1-\Phi\). By the [Bessel integral](https://dlmf.nist.gov/10.32.E10) after changing variables,
\[
 \rho(h)=\Gamma(\nu)^{-1}\int_0^\infty t^{\nu-1}e^{-t-h^2/(4t)}\,dt .
\]
It gives spectral density \(f(\xi)=c_{d,\nu}(1+|\xi|^2)^{-(\nu+d/2)}\) by Gaussian Fourier transformation. Comparing \(1-e^{-h^2/(4t)}\) to \(\min(1,h^2/t)\) gives \(v(h)\asymp h^{2\nu}, h^2\log(e/h), h^2\) near zero for \(\nu<1,\nu=1,\nu>1\), respectively. In particular
\[
 q(u)\asymp
 \begin{cases}u^{-1/\nu}&\nu<1,\\
 (u\sqrt{\log u})^{-1}&\nu=1,\\
 u^{-1}&\nu>1 .
 \end{cases}
\]
For some \(\beta>0\) and all \(0<s\le t\le h_0\), \(v(s)/v(t)\le C(s/t)^\beta\). Any \(0<\beta<2\min(\nu,1)\) works. The [large-argument expansion](https://dlmf.nist.gov/10.40.E2) gives \(\rho(h)\asymp h^{\nu-1/2}e^{-h}\) at infinity. All fixed-order spatial derivatives away from zero are bounded by \(C(1+h)^A e^{-h}\). This last estimate also follows directly by differentiating the integral and substituting \(t=hs\). The resulting powers of \(s\) times \(\exp[-(s+1/(4s)-1)]\) are integrable and \(s+1/(4s)\ge1\).

**Elementary chaining estimate.** For a centered Gaussian family on a finite subset of a unit ball, suppose point standard deviations are at most \(CL\) and increment standard deviations at most \(CL |x-y|^\alpha\), \(\alpha>0\). Then \(\Pr(\sup|Z|>CL(1+t))\le C e^{-ct^2}\) for \(t\ge0\). Use dyadic nets of mesh \(2^{-j}\) with \(O(2^{jd})\) points and nearest parents. At level \(j\) put threshold \(C'L 2^{-j\alpha}(\sqrt{j+1}+t)\) on each difference. Union bounds sum for large enough \(C'\), and the thresholds sum to \(O(L(1+t))\). Use the same estimate at the initial net. Finite sets avoid measurable-path issues.

**Local upper tail.** On a subset of a ball of radius \(C q(u)\), choose a site \(a\) and decompose \(X(x)=\rho(|x-a|)X(a)+Z(x)\). The residual family is independent of \(X(a)\). Projection contracts the increment metric, so after scaling space by \(q(u)\), \(Z\) satisfies the preceding estimate with \(L=1/u,\alpha=\beta/2\). Put \(S_Z=\sup|Z|\). Since \(0\le\rho\le1\),
\[
 \Pr(\sup X>u)
 \le\mathbb E[{\bf1}_{S_Z\le u/2}\Psi(u-S_Z)]+\Pr(S_Z>u/2)
 \le C\Psi(u).
\]
Here \(\Psi(u-s)\le C e^{us}\Psi(u)\) for \(0\le s\le u/2\) by Mills, \(\mathbb E e^{u S_Z}\le C\), and the last error is \(O(e^{-c u^4})\). For a radius \(C q(b)\) and \(u\ge b\), cover by \(C(u/b)^D\) smaller balls for some fixed \(D\), using the estimate for \(v(s)/v(t)\). Hence the bound becomes \(C(u/b)^D\Psi(u)\), valid at arbitrarily large \(u\).

**Separated-set lower tail.** Suppose \(m\) sites have pairwise distances at least \(c_0 q(b_m)\). For \(u\in[b_m/2,b_m]\), let \(N_u\) count exceedances. Then
\[
 \mathrm{Var}(N_u)\le C m\Psi(u).
\]
For \(h\le h_0\), the standardized sum of a pair gives
\[
 \Pr(X_i>u,X_j>u)\le\Psi(u\sqrt{2/(1+\rho(h))})
 \le\Psi(u)e^{-u^2v(h)/4}.
\]
This sums to \(C\Psi(u)\) per site by packing in shells of width \(q(b_m)\), since \(u^2v(h)\gtrsim(h/q(b_m))^\beta\) when \(h\ge q(b_m)\). For \(h>h_0\), differentiate the bivariate normal tail in the correlation \(z\). The derivative equals the density at \((u,u)\), by integrating the identity \(\partial_z\phi_z=\partial_x\partial_y\phi_z\). The covariance of the indicators is therefore at most \(C\rho(h)\exp[-u^2/(1+\rho(h_0))]\). The per-site sum of \(\rho(h)\) is \(O(q(b_m)^{-d})\) by packing and exponential decay. This polynomial factor in \(b_m\) is absorbed by the strict extra exponential decay relative to \(\Psi(u)\).

It follows that \(\Pr(\max X<b_m-x/b_m)\le C e^{-x/2}\) for \(0\le x\le b_m^2/2\) by Chebyshev and Mills. Below \(b_m/2\), use that endpoint probability and Hölder with the \(2p\) moment of \((b_m-X_1)_+\). Thus \(\|(b_m-\max X)_+\|_p\le C_p/b_m\). The local upper tail similarly yields \(\|(\max X-b_m)_+\|_p\le C_p/b_m\) for any finite collection covered by \(O(m)\) balls of radius \(Cq(b_m)\), by integrating at \(u=b_m+x/b_m\). No independence between remote groups is needed.

## Adaptive upper bound

Partition space into half-open cubes \(C\) of side \(q\) with centers \(a_C\), retaining occupied cubes. For \(r\ge4\) and large \(k\) write \(P_r^C\) for projection in Gaussian \(L^2\) onto the span of \(X(z)\) at catalog sites with \(|z-a_C|\ge r\). Define \(E_C(r)\) to be the event that one of the first \(k\) queries lies strictly inside that radius. The first such query can be detected by simulating the policy with only the exterior field values, its seed and the independent noise. Therefore \(E_C(r)\) is independent of every vector of Gaussian linear combinations orthogonal to this exterior span. Pathwise each query enters at most \(C_d(r/q)^d\) neighborhoods, giving
\[
 \sum_C\Pr(E_C(r))\le C_d k(r/q)^d.
\]

**Exterior bound.** Uniformly in \(x,y\in C\),
\[
 \|P_r^C X(x)\|_2\le L_r,\qquad
 \|P_r^C(X(x)-X(y))\|_2\le L_r |x-y|,
 \quad L_r=C(1+r)^A e^{-r}.
\]
Choose a smooth radial cutoff \(\chi_r\) centered at \(a_C\), zero up to \(r-1\), one from \(r\) outwards, with bounded derivatives of every fixed order. Set \(g_x(z)=\chi_r(z)\rho(|x-z|)\). For \(V=\sum_j a_j X(z_j)\) using only exterior sites, Fourier inversion and weighted Cauchy–Schwarz give
\[
 |\mathbb E[X(x)V]|=\left|\sum_j a_j g_x(z_j)\right|
 \le C\left(\int |\widehat g_x|^2/f\right)^{1/2}\|V\|_2 .
\]
The integral norm is at most \(C\|g_x\|_{H^m}\) for integer \(m\ge \nu+d/2\). The derivative bounds above give this and the corresponding norm for \(\partial_{x_i}g_x\) at most \(L_r\), by integration outside \(r-1\) and \(|x-a_C|\le1\). Apply the mean value bound in \(x\) to \(g_x-g_y\), then take the supremum over unit \(V\). No differentiability of the field at the origin is required.

Set \(R=3\log b\). In each cube decompose the process into
\[
 Y=(I-P_R^C)X,\qquad Z_r=(P_r^C-P_{2r}^C)X,\qquad r=2^j R,\ j\ge0.
\]
Then \(X=Y+\sum_r Z_r\) on the cube. For finite catalogs the sum terminates. The event \(E_C(R)\) is independent of \(Y\). For the maximizing index of \(Y\) in the cube, the complementary projection at that index is conditionally centered Gaussian, hence nonnegative with probability at least \(1/2\). Thus \(\Pr(\sup_C Y>u)\le2\Pr(\sup_C X>u)\). The union bound and local upper tail give
\[
 \Pr\left(\max_{C:E_C(R)}\sup_C Y>u\right)
 \le C k(R/q)^d (u/b)^D\Psi(u),\qquad u\ge b .
\]
The left side also admits \(n\Psi(u)\) by summing the point tails of \(Y\), whose variances are at most one. At \(u=b+(\log H+x)/b\), \(x\ge0\), this gives \(C(1+x)^D e^{-x}\), since \(\log H=O(\log b)\). Integration yields positive excess of order \(1/b\) in \(L^p\).

For the band \(Z_r\), nested exterior spans imply independence from \(E_C(2r)\). Its point and increment standard deviations are bounded by \(L_r\) and \(L_r|x-y|\), respectively. The chaining estimate and summed entry probabilities yield
\[
 \left\|\max_{C:E_C(2r)}\sup_C |Z_r|\right\|_p
 \le C_p L_r\{1+\sqrt{\log(k(2r/q)^d)}\}.
\]
Summing in \(r\) costs \(O(b(1+R)^A e^{-R})=o(1/b)\). Every visited site lies in a cube entering all corresponding maxima. Consequently for every policy
\[
 \|(M_\pi-b-(\log H)/b)_+\|_p=O(1/b).
\]

## Farthest-first and the dense case

Let \(\delta\) be the minimum separation of \(F\). Greedy farthest-first implies \(S\) is covered by the \(k\) balls of radius \(\delta\) centered at \(F\). If \(\delta\ge q\), the separated-set estimate already gives \(\|(b-M_F)_+\|_p\le C_p/b\), proving the upper comparison.

If \(\delta<q\), take a maximal \(q\)-separated subset of \(F\) of size \(m\). It covers the whole catalog at radius \(2q\). If \(m\ge\sqrt{k}\), then \(b_m\asymp b\) and \(q(b_m)\asymp q\). Apply the two estimates at \(b_m\) to this subset and to the catalog to get \(R_p(F)\le C_p/b\). If \(m<\sqrt k\), packing \(k\) separated points inside \(m\) balls gives \(\delta/q\le C k^{-1/(2d)}\). The increment process centered at each member of \(F\), on its radius-\(\delta\) ball, satisfies the chaining estimate after rescaling with \(L=\sqrt{v(\delta)}\). A union bound over \(k\) balls therefore gives
\[
 R_p(F)\le C_p b\sqrt{v(\delta)}
 \le C_p (\delta/q)^{\beta/2}=o(1/b).
\]
This split is needed because the crude increment bound at \(\delta\approx q\) by itself gives order one.

## Matching construction with a finite catalog

Take \(m=\lfloor k/2\rfloor\) mutually remote centers, with distances at least \(10\log b\). In each ball place \(B=\lfloor\min(n/k,c_0((\log b)/q)^d)\rfloor\) grid points in the annulus of radii \((\log b)/4,(\log b)/2\), separated by \(q\). A small fixed \(c_0>0\) permits this by Euclidean packing. There are \(N=mB\asymp kH\) grid points. The centers plus grids require at most \(n\) sites. Place extras within \(q\) of one center. Then \(b_N\asymp b\), \(q(b_N)\asymp q\), and Mills expansion gives \(b_N=b+(\log H)/b+O(1/b)\) uniformly since \(\log(N/k)=O(\log b)\). The grid maximum has lower deficit \(O_{L^p}(1/b)\) relative to \(b_N\), and the entire catalog has upper excess \(O_{L^p}(1/b)\) by the local cover.

Query the centers. Screen at threshold \(b^{1/4}\) and visit all grid sites in balls passing the screen if they fit the remaining budget. Resolve overflow and unused budget by fixed rules. The overflow probability is at most \(C B\exp(-c b^{1/2})\) by Markov on the total intended second-round cost. For \(w=b_N-A\log b_N/b_N\), \(A>8p\), the separated-set estimate gives grid maximum below \(w\) with probability \(O(b^{-A/2})\). Conditional on any one grid site having value at least \(w\), its noisy center has failure probability at most \(e^{-c b^{1/2}}\). Indeed conditional on the exact value \(z\ge w\) its mean is at least \(w\rho((\log b)/2)\gtrsim b^{1/2}(\log b)^{\nu-1/2}\) and variance at most \(1+\sigma^2\). Summing miss probabilities costs \(N\Psi(w)e^{-c b^{1/2}}\), with \(N\Psi(w)=O(b_N^A)\). Except on these failures the visited maximum dominates the grid maximum. On failure use Hölder with a fixed visited center as fallback, paying \(O(b)\Pr(\mathrm{failure})^{1/(2p)}=o(1/b)\) in the deficit. Therefore \(R_p(\pi)=O(1/b)\).

Every fixed design of size \(k\) has \(\mathbb E M_F\le b+O(1/b)\) by the marginal union bound. Since \(\mathbb E M\ge b_N-O(1/b)\), this proves the lower comparison. The construction uses two rounds and needs no approximation by independent balls.

**Noise extension.** The upper argument allows any independent exogenous noise sequence. The matching lower argument extends to iid additive noise with a fixed moment \(\mathbb E|\epsilon|^\eta<\infty\) for some \(\eta>0\). Use a fixed odd number \(J\) of distinct probes within distance \(1/4\) per center with \(m=\lfloor k/(2J)\rfloor\) balls and screen the median. For each probe the latent Gaussian error beyond half the threshold is exponentially unlikely under the null, and a probe below twice threshold is exponentially unlikely conditional on a high grid value. By a union bound on latent errors and independence of noises, each screening error is at most \(C_J(e^{-c b^{1/2}}+b^{-\eta(J+1)/8})\). Choose \(J\) large enough to absorb the polynomial factors \(B\), \(N\Psi(w)\), and \(b^{4p}\). All counts and logarithms change by fixed factors or additive constants. This extension still requires observation noise independent of the field.

## Stronger extension using the shape of the predicted signal

A two-round policy attains the same formula for **any fixed iid additive noise distribution on the real line**, independent of the field. This also works for a uniformly tight sequence of iid laws. The probe geometry and policy can be chosen deterministically without knowing the noise law. The previous one-probe argument suffices for fixed Gaussian noise.

Keep \(B\) above with smaller fixed \(c_0\) if needed. Use identical grid offsets in each ball, restricted to the cone \(x\cdot e_1\ge 3|x|/4\) within the annulus. This still permits \(B\) points by packing. Choose \(D_0\) so that \(B\le C b^{D_0}\) and a fixed integer \(J\) with \(J/4>2D_0+4p+2\). Set \(m=\lfloor k/(2J)\rfloor\), \(N=mB\). Each center now denotes a location with \(J\) distinct probes in its unit ball. The catalog fits because \(m(J+B)\le n\). Place extras within \(q\) of one probe. The old estimates at \(b_N\) still apply to the grid and full catalog, with \(J\) fixed. In round one query all \(mJ\) probes. A ball passes when **some** grid site \(x\) in it satisfies
\[
  |Y_j-b_N\rho(|x-z_j|)|\le \tau,\quad j=1,\ldots,J,\qquad
  \tau=b^{1/8},
\]
where \(z_j,Y_j\) are the probe positions and observations in that ball. In round two query all grid points of passing balls, with the same overflow rule.

**Why false positives do not consume the budget.** Use a deterministic array of probe offsets. For each \(j\) choose a separate closed interval of positive length in \([-1,1]\), disjoint from the others, and put \(L=\lceil b^{1/4}\rceil\) equally spaced candidate coordinates in it. Cycle the \(m\) balls through the \(L^J\) Cartesian-product tuples of probe positions \(t_j e_1\) relative to the center, using one tuple per ball. Each tuple occurs at most \(2m/L^J\) times eventually since \(m\) grows faster than every power of \(b\).

For a fixed grid offset \(x\), matching implies either some \(|X(z_j)|>\tau\) or all the additive errors are within \(2\tau\) of the corresponding predicted values. The first event costs at most \(2J\Psi(\tau)\) per ball. By the cone restriction the absolute derivative of the distance \(h=|x-t_j e_1|\) in \(t_j\) is at least \(1/2\) for large \(b\). On the entire distance range \([(\log b)/4-1,(\log b)/2+1]\),
\[
  b_N |\rho'(h)|\gtrsim b^{1/2}(\log b)^{\nu-1/2}\gg b^{3/8}.
\]
This follows by differentiating the Bessel integral, which replaces \(h^\nu K_\nu(h)\) by \(-h^\nu K_{\nu-1}(h)\) up to the same normalization. For any fixed target error and grid offset, the set of matching probe coordinates is therefore contained in an interval of length \(O(\tau b^{-3/8})=O(b^{-1/4})\). At most \(C_J\) mesh points per coordinate fit. For any fixed vector of errors the fraction of matching balls for this offset is bounded by \(C_J/L^J\). Integrating this uniform bound against the common law of the error vector gives the same bound on the average probability over balls. Union over the \(B\) possible offsets and Markov on the intended cost give
\[
 \Pr(\text{overflow})\le C B\{2J\Psi(\tau)+C_J B b^{-J/4}\}=o(b^{-4p}).
\]

**Why true positives suffice.** Mark a ball when all its \(J\) errors are within \(\tau/2\) of zero. These marks are independent across balls and independent of the field. Their probability \(a\) tends to one, so \(a\ge1/2\) eventually. There is no need for a polynomial rate here. With \(N_{\ell,u}\) counting grid exceedances in ball \(\ell\), the marked count \(W_u=\sum_\ell I_\ell N_{\ell,u}\) has mean \(aN\Psi(u)\) and
\[
 \mathrm{Var}(W_u)
 =a^2\mathrm{Var}(N_u)+a(1-a)\sum_\ell\mathbb E N_{\ell,u}^2
 \le C N\Psi(u),\qquad b_N/2\le u\le b_N.
\]
The within-ball variances sum to at most the full variance by nonnegative indicator covariances. The sum of squared means is \(NB\Psi(u)^2\), and \(B\Psi(b_N/2)=o(1)\). Thus the same lower-tail bound holds for absence of marked exceedances.

Set \(w=b_N-A\log b_N/b_N\), \(A>8p\). The chance that there is no marked site above \(w\) is \(O(b^{-A/2})\). The chance of any grid value above \(b_N+1\) is \(O(e^{-b_N})\). Conditional on an exact grid value in \([w,b_N+1]\), each predicted latent probe value differs from its conditional mean by at most one, with Gaussian residual variance at most one. The probability of any latent prediction error above \(\tau/2\) at any such site is at most \(2JN\Psi(w)e^{-c\tau^2}\). Except on these events and overflow, every marked grid site above \(w\) is visited. The combined failure probability is \(o(b^{-4p})\). Integrating the marked-count tail on success and using a fixed visited probe with Hölder on failure again yields \(\|(b_N-M_\pi)_+\|_p=O(1/b)\). Thus even arbitrarily slow marginal noise tails do not change the logarithmic excess in the worst catalog. The use of several probes per ball is for this robust extension only.
