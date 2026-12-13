# One-dimensional Gaussian mass of the best Voronoi cells

Let \(U_1,\ldots,U_N\) be independent uniform sites on the unit circle, independent of \(X\). Write \(V_i\) for the nearest-site cells, \(n=Nb\), and \(w=X+bh\) modulo one. Assume \(b\to0\) and \(n\to\infty\). Throughout, \(|h|\le B<\infty\) and \(0<\tau_-\le\tau\le\tau_+<\infty\). Let \(p_i\) be the mass of \(V_i\) under a wrapped \(N(w,\tau^2 b^2)\), and \(P_m(h,\tau)\) the sum of the largest \(m\) such masses, with \(P_0=0\).

Write \(\phi\) for the standard normal density and \(D=(E+E')/2\) for independent unit exponentials \(E,E'\). Define
\[
 F(t)=\int_{\mathbb R}\mathbb E\big[(D\phi(y)-t)_+\big]\,dy
 =\int_{\mathbb R}\phi(y)(1+t/\phi(y))e^{-2t/\phi(y)}\,dy,
 \qquad H(x)=\inf_{t\ge0}\{F(t)+xt\}.
\]
Then
\[
 \mathbb E\sup_{h,\tau,\,0\le m\le N}
 \left|P_m(h,\tau)-H\!\left(\frac{m}{n\tau}\right)\right|\longrightarrow0. \tag{1}
\]
In particular if \(L\to\infty\) and \(n/L\to c\in(0,\infty)\), the answer for \(m=\lfloor qL\rfloor\) is **\(H(q/(c\tau))\)**, uniformly over \(0\le q\le1\), including \(q=1\). All three parameters can be chosen from the same cloud and arbitrary further data. Tight random \(h,\tau,1/\tau\) follow by truncation, in absolute error. This result describes the Gaussian cell masses. Applying it to another posterior law requires control of that approximation.

For \(x>0\), the minimizing \(t=t(x)>0\) uniquely solves
\[
 x=C(t)=-F'(t)=\int_{\mathbb R}(1+a_y)e^{-a_y}\,dy,\qquad a_y=2t/\phi(y).
\]
The answer can equivalently be computed as
\[
 H(x)=\int_{\mathbb R}\phi(y)(1+a_y+a_y^2/2)e^{-a_y}\,dy.
\]
Indeed \(D\) has density \(4d e^{-2d}\) on \(d>0\). The displayed integrals follow by integrating this density. For \(t>0\), differentiation is justified locally by the integrable bound \(2\phi(y)/t\) on the exceedance probability at thresholds above \(t/2\). The function \(C\) is continuous, strictly decreasing from infinity to zero. Consequently \(H\) is strictly increasing and strictly concave, with \(H'(x)=t(x)\), \(H(\infty)=1\) and \(H(0)=0\). Continuity at zero follows by fixing a large \(t\) in the infimum, then sending \(x\) to zero. This also justifies replacing \(m/(n\tau)\) by \(q/(c\tau)\) uniformly.

## Proof of the uniform law

Condition on \(X\) and rotate it to zero. Put \(z_i=(U_i-X)/b\) using signed shortest displacements, \(D_i=N|V_i|\), \(S_i=np_i\), and \(f_\tau(y)=\phi(y/\tau)/\tau\). We first show that
\[
 \sup_{|h|\le B,\,\tau_-\le\tau\le\tau_+,\,t\ge0}
 \left|F_n(h,\tau,t)-F(\tau t)\right|\to0
 \quad\text{in }L^1,\qquad
 F_n(h,\tau,t)=\frac1n\sum_i(S_i-t)_+ . \tag{2}
\]

Cut the circle at \(X\). The \(N+1\) consecutive spacings on the cut interval are distributed as \(E_j/R\), with independent unit exponentials and \(R=\sum_{j=1}^{N+1}E_j\). This follows by the constant density of ordered uniforms and normalization of the exponential vector, which gives the same constant density on the simplex. On the clockwise side take the first \(\lfloor An\rfloor\) sites for fixed \(A>0\). They are disjoint from the corresponding counterclockwise block eventually since \(n/N=b\to0\). Uniformly in each block,
\[
 z_j=\pm j/n+o_p(1),\qquad
 D_j=(N/R)(E_j+E_{j+1})/2\quad(j\ge2),
\]
where the exponential sequence is read from the relevant end. The position estimate follows by the maximal partial-sum inequality for centered unit exponentials and \(R/N\to1\). Each first site has the additional spacing across the cut in its mark and has \(D_j=O_p(1)\). The block average of \(D_j^2\) is \(O_p(1)\), and its maximum cell length divided by \(b\) is \(o_p(1)\) by the exponential tail.

In these blocks the scaled density is \(f_\tau(z-h)+o(1)\) uniformly on bounded \(z\), since all other wrapped copies have vanishing sum. The scaled cell length is \(D_j/n\). Integrating on the cell and using bounded first derivatives gives
\[
 S_j=D_j f_\tau(z_j-h)+O(D_j^2/n)+o(1)D_j
\]
on events of probability tending to one. For fixed \(h,\tau,t\), replacing \(S_j\) by \((E_j+E_{j+1})f_\tau(\pm j/n-h)/2\) therefore changes the sum of positive parts divided by \(n\) by \(o_p(1)\). The first sites can be omitted. The remaining summands have bounded second moments and are independent at separations greater than one, so the variance of their normalized sum is \(O_A(1/n)\). Their expectation is a Riemann sum. Together the two blocks converge to
\[
 \int_{-A}^A \mathbb E\big[(D f_\tau(y-h)-t)_+\big]\,dy.
\]
At \(t=0\) the full sum equals one exactly. Hence the omitted part for every \(t\ge0\) is bounded by the omitted mass at zero, whose limit is \(1-\int_{-A}^A f_\tau(y-h)\,dy\). Taking \(A\to\infty\) proves pointwise convergence in probability to \(F(\tau t)\). No upper bound on the largest gap anywhere else on the circle is required.

For fixed \(h,\tau\), monotonicity in \(t\), continuity of the limit and its vanishing tail extend convergence to all \(t\ge0\) by a finite grid. Moreover, the difference of \(F_n\) between two parameter pairs is at most \(\sum_i|p_i-p_i'|\), itself bounded by
\[
 \int_{\mathbb R}|f_\tau(y-h)-f_{\tau'}(y-h')|\,dy
 \le K(|h-h'|+|\tau-\tau'|).
\]
The first bound uses contraction under wrapping and partitioning, and the last uses the integrable Gaussian derivatives with scale bounded away from zero. A finite parameter net gives uniform convergence in probability. Both sides are in \([0,1]\), proving (2) in mean.

Finally the exact order-statistic identity
\[
 P_m=\inf_{t\ge0}\{F_n(h,\tau,t)+(m/n)t\}
\]
follows by placing \(t\) between the \(m\)-th and \((m+1)\)-st largest scores, with the obvious extremes at \(0,N\). Replacing \(F_n\) by \(F(\tau t)\) costs at most the supremum in (2), simultaneously for every \(m\). This proves (1).

## Deterministic selection at fixed load

For \(m>0\), take sites with \(np_i>t(m/(n\tau))/\tau\). If there are too many, keep the first \(m\) by original index. If too few, fill by original index. For \(m=0\) take none. The \(p_i\) are obtained from Gaussian interval probabilities at the two neighbor midpoints, summed over wraps. The numerical cutoff depends only on \(m,n,\tau\). The rule does not require \(X\) or the limiting \(c\).

For \(m/n\) bounded above and away from zero the cutoffs range over a fixed positive compact interval. The normalized strict count \(n^{-1}\#\{i:S_i>t\}\) equals the negative right derivative of \(F_n\). Bounding it between the two negative secant slopes of step \(\delta\), using (2) and then letting \(\delta\downarrow0\), gives uniform convergence in probability there to \(\tau C(\tau t)\). Thus the excess or shortage is uniformly \(o_p(n)\). The mass of any \(k=o_p(n)\) sites is at most \(F_n(h,\tau,M)+Mk/n\), uniformly negligible by first fixing and then increasing \(M\). Before adjustment the threshold set contains a top \(m\) set or is contained in one. This proves vanishing regret on that compact range. For \(m/n\) near zero the entire optimum tends uniformly to zero by (1) and continuity. The rule attains (1) uniformly for \(0\le m\le L\) in the fixed-\(c\) regime, also in mean.

## Large \(c\) in the limiting profile

As \(x\downarrow0\), with \(\ell=\log(1/x)\),
\[
 H(x)=\frac{x}{2\sqrt{2\pi}}
 \left[\ell+\tfrac12\log\ell+\tfrac12\log(2\pi)+1+o(1)\right]. \tag{3}
\]
Thus for \(q=1\) the leading term is \(\log c/(2\sqrt{2\pi}\,c\tau)\). For \(0<q\le1\) use \(x=q/(c\tau)\) in (3). The remainder inside the brackets is uniform over that range and compact positive scales as \(c\to\infty\).

To see this, let \(a=2t/\phi(0)\to\infty\), set \(y=v/\sqrt a\), and write \(r=e^{v^2/(2a)}\). Dividing \(C(t)\) by \(\sqrt a e^{-a}\) leaves the integral of \((a^{-1}+r)e^{-a(r-1)}\). For \(F(t)\) the corresponding integrand is \(\phi(0)((ar)^{-1}+1/2)e^{-a(r-1)}\). Both are dominated for \(a\ge2\) by a constant times \(e^{-v^2/4}\), since \(a(r-1)\ge v^2/2\). Thus
\[
 x=C(t)\sim\sqrt{2\pi a}e^{-a},\qquad F(t)/C(t)\to\phi(0)/2.
\]
Taking logs gives \(a=\ell+\frac12\log\ell+\frac12\log(2\pi)+o(1)\), and \(H=F+xt\) gives (3).

## Joint limit when \(n/L\to\infty\)

The leading term also holds directly, without exchanging limits. For integers \(1\le L\le N\) with \(n/L\to\infty\),
\[
 \mathbb E\sup_{h,\tau,\,1\le m\le L}
 \left|\frac{P_m(h,\tau)}
 {f_\tau(0)m\log(n/m)/(2n)}-1\right|\longrightarrow0. \tag{4}
\]
This includes \(m=1\). The lower-order terms of (3) concern the limiting profile only.

**Upper bound.** Fix \(0<\epsilon<1/2\) and put \(d=\log(n/m)\). The scaled wrapped density is everywhere at most \((1+o(1)) f_\tau(0)\), by taking the closest copy and bounding the others by Gaussian tails. All selected sites with \(D_i\le(1+\epsilon/2)d/2\) therefore contribute together at most \(1+\epsilon\) times the denominator in (4).

Let \(A(u)\) be the supremum over \(h,\tau\) of the Gaussian mass of the union of cells with \(D_i>u\). Bound the supremum by integrating the envelope of the densities over that union. In scaled coordinates the envelope is bounded by the periodization of
\[
 g(y)=\frac{1}{\sqrt{2\pi}\tau_-}\exp\!\left(-\frac{(|y|-B)_+^2}{2\tau_+^2}\right),
\]
whose integral over one period is the finite line integral of \(g\). At any fixed location the probability of landing in such a cell is \(\mathbb E[D_1{\bf1}_{D_1>u}]\), by stationarity and summing the lengths, with site 1 here an original labeled site. Rotating about that site gives \(N\) uniform-simplex spacings, so \(2D_1/N\) is the sum of two coordinates and has density \((N-1)(N-2)v(1-v)^{N-3}\) on \((0,1)\). Hence for large \(N\)
\[
 \mathbb E A(u)\le K(1+u^2)e^{-2(1-3/N)u}.
\]
For each integer bin \(j\le d<j+1\), the remaining relative contribution is at most \(K e^{j+1}A((1+\epsilon/2)j/2)/j\). Summing expectations over \(j\ge\lfloor\log(n/L)\rfloor\) bounds the mean supremum by a tail of \(K\sum_j j e^{-\epsilon j/4}\), tending to zero.

**Lower bound.** Choose a small \(\eta>0\) so \(f_\tau(y)\ge(1-\epsilon)f_\tau(0)\) on \(|y|\le2\eta\) uniformly. Cover \([-B,B]\) by finitely many center neighborhoods, each assigned an interval of positive length on one side of zero lying within distance \(\eta\) of every center in that neighborhood. Such intervals exist even for centers near zero. In each interval use alternate indices of the corresponding spacing block whose deterministic coordinates \(\pm k/n\) lie in the interval, excluding first sites. There are at least \(a_0 n\) indices for some \(a_0>0\). Their unnormalized marks \((E_k+E_{k+1})/2\) are independent within that interval.

For the bin \(j\le d<j+1\) count marks exceeding \((1-\epsilon/2)(j+1)/2\). The expected count is at least \(a_1 n e^{-j}e^{\epsilon j/2}\), by the gamma tail. For all relevant \(j\), eventually this exceeds \(2ne^{-j}\ge2m\). Since \(j\le\lfloor\log n\rfloor\), the variance bound for independent indicators and Chebyshev's inequality give failure probability at most \(K e^{-\epsilon j/2}\) for the count to reach \(ne^{-j}\). Summing over bins and the finite cover gives probability \(o(1)\) of any failure.

With probability tending to one also \(N/R\ge1-\epsilon/2\), and both the position errors and scaled cell diameters in these blocks are below \(\eta/2\). Thus simultaneously at least \(m\) entire cells lie within \(2\eta b\) of \(w\) with \(D_i\ge(1-\epsilon)d/2\). Their combined mass is at least \((1-\epsilon)^2\) times the denominator in (4). The relative shortfall is bounded by one. Combining the two bounds and sending \(\epsilon\downarrow0\) proves (4).

An exact deterministic policy in every regime takes the \(m\) highest Gaussian interval masses, breaking ties by index. In the joint sparse limit one can also take the first \(m\) cells satisfying the last two geometric inequalities, filling by index if needed, for any fixed desired fractional tolerance \(\epsilon\).
