# The Neumann weight diverges at both endpoints

Let \(f\) have the full centered Neumann law in [leaf_persistence.md](leaf_persistence.md), fix \(2<\nu<3\), and put \(\alpha=\nu-2,\ p=2\alpha\). Then, for all sufficiently small \(x>0\),
\[
 \Pr\{f(x)=\max_{[0,1]}f\mid f'(x)=0\}\ \gtrsim_\nu\ x^\alpha,
 \qquad
 w(x)\ \gtrsim_\nu\ x^{\nu-3}.
\]
In particular the weight is not even almost everywhere constant. Reflection gives the other endpoint. This is a one-sided bound, with no assertion of a sharp exponent. The density factor is \(\asymp 1/x\) by (2) of the linked note and is bounded on interior compact sets.

We exhibit paths increasing up to \(x\), decreasing from \(x\) to a small fixed \(b\), and below \(f(x)\) on \([b,1]\). The main cost is the derivative sign on \([Ax,b]\). Its conditional correlations dominate those of normalized Brownian motion under a deterministic change of time.

## 1. A covariance kernel

Use \(H=f''\), \(D_s=f'(s)/s=\int_0^1H_{su}\,du\), \(D_0=H_0\), with the \(C^2\) version of the linked note. Write \(K(s,t)=\mathbb E D_sD_t\). On a small square at the origin,
\[
 K(s,t)=K(0,0)-cL(s,t)+R(s,t),\quad c>0,\qquad
 L(s,t)=\mathbb E|sU-tV|^p
 =\frac{(s+t)^{p+2}-|s-t|^{p+2}}{2st(p+1)(p+2)}, \tag{1}
\]
where \(U,V\) are independent uniform variables on \([-1,1]\), the axes use continuous limits, and \(R\) is \(C^2\) and even in both variables.

Indeed \(K=\mathbb E h(sU-tV)\) with \(h(z)=\sum_{n\ge1}w_n\cos(\pi nz)\) and \(w_n=2(\pi n)^4(1+(\pi n)^2)^{-\nu-1/2}\). Replacing \(w_n\) by \(2(\pi n)^{-1-p}\) incurs a \(C^2\) error by absolute summation. Up to a positive factor the resulting series equals
\(\int_0^\infty u^p\operatorname{Re}(e^{u-i\pi z}-1)^{-1}\,du\)
by the Gamma integral. On \(0<u<1\) subtract the pole \(1/(u-i\pi z)\). The remainder and the integral over \(u\ge1\) are smooth near zero. The pole's contribution minus its value at zero is
\(-\int_0^1 (\pi z)^2u^{p-1}/(u^2+(\pi z)^2)\,du\).
Extending this last integral to infinity costs a smooth term and gives \(-c'|z|^p\), proving (1).

Two useful facts are
\[
 -L_{st}(s,t)>0\quad(s,t>0),\qquad
 G(s,t):=L(s,0)+L(0,t)-L(s,t)\ \ge\ G(s,s)=g s^p
 \quad(0<s\le t), \tag{2}
\]
with \(g>0\). To see the first, expand \(L=\sum_{j\ge0}a_j s^{2j} t^{p-2j}\) for \(s<t\) with \(a_j=\binom{p+2}{2j+1}/[(p+1)(p+2)]\). Here \(a_1=p/6>0\). All subsequent coefficients are nonnegative for \(p\le1\) and negative for \(p>1\). Thus \(-L_{st}/(st^{p-3})\) is positive for \(p\le1\), and for \(p>1\) is decreasing in \(s/t\) down to its strictly positive diagonal value \(2^{p-1}(2-p)/(p+2)\), obtained directly from (1). Symmetry finishes the claim. Now \(G\) is increasing in each variable by integration from the axes, giving (2). Also \(L\) is strictly increasing in each positive variable, since \(L(s,t)\) averages the strictly increasing function \(u\mapsto\mathbb E|u-tV|^p\) over \([0,s]\) (integrate in \(V\)). In particular
\[
 0\le L(s,x)-L(s,0)\le L(0,x)=x^p/(p+1).
\]

## 2. Gluing the three events

Let \(P\) be orthogonal projection off \(D_x\) in the Gaussian linear space. The process \(Pf\) has the conditional law in the claim. Put \(m_s=\max(s,x)\), \(d_s=|s-x|/m_s\) and
\[
 Y_s=\operatorname{sgn}(s-x)PD_s/d_s\quad(s\ne x),
 \qquad Y_x=xPD'_x .
\]
This is continuous. For \(s,t,x\le b_0\) with \(b_0\) small enough, we have
\[
 \mathbb E Y_sY_t\ \asymp\ \min(m_s,m_t)^p. \tag{3}
\]
Here and below constants are independent of small \(x\).

For details, use the covariance of \(D_s-D_x,D_t-D_x\) before projection. Its singular term after multiplication by the two signs equals \(c\) times the integral of \(-L_{st}\) over the rectangle with opposite corners \((x,x),(s,t)\). Write \(m=\min(m_s,m_t)\), \(M=\max(m_s,m_t)\). If \(M\le4m\), the upper halves of both coordinate intervals give a lower bound \(c_1 m^p d_s d_t\) by (2), continuity and homogeneity. If \(M>4m\), the larger interval contains \([m,2m]\), which with the upper half of the smaller interval gives the same bound. Limits handle axes. The smooth error is \(O(m^2d_sd_t)\), using bounded mixed derivative when \(M\le4m\), and the first derivative bound \(|R_s|\lesssim s\) in the smaller coordinate when \(M>4m\) (the larger \(d\) is then at least \(3/4\)).

For projection, (1) and strict increase imply
\[
 -\operatorname{sgn}(s-x)\mathbb E[(D_s-D_x)D_x]\ \asymp\ m_s^p d_s. \tag{4}
\]
Indeed \(|L(s,x)-L(x,x)|/(m_s^p d_s)\) is bounded above and away from zero by homogeneity, compactness and the positive diagonal derivative. The smooth error is \(O(m_s^2d_s)\). Since \(K(x,x)\asymp1\), the projection correction is \(O(m^p M^p d_s d_t)\), absorbed by shrinking \(b_0\). This proves the lower bound. For the upper bound the singular rectangle integral is at most \(G(m,M)\lesssim m^p\) by (2) and monotonicity of \(L\). If both \(d\)'s exceed \(1/2\) this suffices. If both are at most \(1/2\), coordinates throughout the rectangle are comparable to \(x\) and the mixed derivative is \(O(x^{p-2})\). If only one is at most \(1/2\), integrate first over the other coordinate, using \(0\le L_s(s,t)\le L_s(s,0)\lesssim s^{p-1}\) in the short coordinate \(s\asymp x\asymp m\). This gives (3) by continuity also at \(x\).

Choose \(b\in(0,b_0)\) sufficiently small. For \(x<b,\ s\le b,\ t\ge b\),
\[
 \mathbb E[Y_s P(f(t)-f(x))]\ge0. \tag{5}
\]
For \(t\le b_0\) integrate \(uPD_u\) from \(x\) to \(t\) and use (3). For \(t\ge b_0\), the spectral series gives
\[
 |\mathbb E[(D_s-D_x)(f(t)-f(x))]|\lesssim |s^2-x^2|,
 \qquad
 \mathbb E[D_x(f(t)-f(x))]\longrightarrow
 \sum_{n\ge1}\frac{w_n}{(\pi n)^2}(1-\cos(\pi nt)).
\]
The first bound uses \(|\operatorname{sinc} a-\operatorname{sinc} b|\lesssim |a^2-b^2|\) and \(\sum w_n<\infty\). Convergence is uniform, with strictly positive limit bounded away from zero on \([b_0,1]\) by the first mode. Thus the positive projection term from (4) dominates the \(O(m_s^2d_s)\) error for small \(b\).

Consider the three events
\[
 Y_s\le0\ \ (0\le s\le Ax),\qquad
 Y_s\le0\ \ (Ax\le s\le b),\qquad
 P(f(t)-f(x))\le0\ \ (b\le t\le1),
\]
where \(A\ge2\) is fixed below and \(Ax<b\). Together they imply the desired maximum. By (3)–(5) their joint probability is at least the product of their probabilities. Indeed compare with independent copies of the three blocks on finite grids. For centered Gaussian vectors with equal coordinate variances, increasing off-diagonal covariances increases the probability of a lower orthant. This follows by linear covariance interpolation and Gaussian integration by parts applied to products of smooth decreasing approximations of the coordinate indicators, whose mixed derivatives are nonnegative. Independent tiny noise handles singular matrices, and continuous paths allow dense grids. Only cross-block signs are needed.

The first and third factors are bounded below by positive constants. For the first, the process \(x^{-\alpha}Y_s\) on \([0,Ax]\) has uniformly bounded expected supremum in absolute value. Indeed \(\mathbb E\sup_{u\le Ax}|P(H_u-H_0)|\lesssim_A x^\alpha\) by the increment bound in the linked note and dyadic chaining (level \(j\) costs \(O_A(x^\alpha 2^{-j\alpha}\sqrt{j+1})\) by the Gaussian maximum bound). This controls \(PD_s=P(D_s-D_x)\) and also \(sPD'_s=P(H_s-D_s)\), the latter removing the divisor \(d_s\) for \(x/2\le s\le 2x\) by integration. Regress \(x^{-\alpha}Y_s\) on \(Y_x/\|Y_x\|_2\). Its coefficients are uniformly bounded above and away from zero by (3). The independent remainder still has bounded expected supremum, so with uniformly positive probability it is bounded and the scalar normal is sufficiently negative.

For the third factor take a unit normal direction \(Z\) in the first two nonconstant modes such that \(\mathbb E[Z f(t)]\) equals \(-(1-\cos\pi t)^2\) up to an additive constant and a positive factor. This function has zero second derivative at zero, hence \(\mathbb E[ZD_x]\to0\). The regression coefficients of \(P(f(t)-f(x))\) on \(Z\) are therefore uniformly negative and bounded away from zero on \([b,1]\) as \(x\downarrow0\). The expected absolute supremum of the remainder is uniformly bounded by the absolutely summable field amplitudes and \(K(x,x)\asymp1\). A sufficiently positive \(Z\) works as above.

## 3. Persistence between \(Ax\) and \(b\)

For \(Ax\le s\le t\le b\), (1)–(4) give
\[
 \mathbb E[PD_s PD_t]=cG(s,t)+O(x^p+s^2+s^pt^p).
\]
Indeed replacing \(x\) by zero in the singular rectangle changes it by \(O(x^p)\) by the bound after (2). Apply the same estimate on the diagonal and use (2). For the unit-variance process \(T_s=PD_s/\|PD_s\|_2\), with \(\eta=\min(p,2-p)>0\), this yields
\[
 \mathbb E T_sT_t\ \ge\
 (s/t)^\alpha\{1-C[(x/s)^p+t^\eta]\}. \tag{6}
\]
For close points we also have \(\mathbb E T_s T_t\ge 1-C_0\log^2(t/s)\), since \(\|D'_s\|_2\lesssim s^{\alpha-1}\) by \(sD'_s=H_s-D_s\) and the increment bound, while \(\|PD_s\|_2\gtrsim s^\alpha\) by (3). Differentiating the unit vector therefore costs \(O(1/s)\) in \(L^2\). The constants work for all \(A\ge2\) and sufficiently small \(b\).

Choose \(h>0\) so that for \(\log(t/s)\le h\) the close-point bound is at least \((s/t)^\alpha\). Fix \(A\) large and shrink \(b\) so \(C(A^{-p}+b^\eta)\le1/2\). Define
\[
 \tau(u)=\alpha\log(u/(Ax))
   +J\int_{Ax}^{u}[(x/v)^p+v^\eta]\,\frac{dv}{v}.
\]
For \(\log(t/s)\ge h\) the integral from \(s\) to \(t\) is at least
\(\min\{(1-e^{-ph})/p,(1-e^{-\eta h})/\eta\}[(x/s)^p+t^\eta]\).
Hence for a sufficiently large fixed \(J\), (6) and \(1-z\ge e^{-2z}\) on \([0,1/2]\) give
\(\mathbb E T_sT_t\ge e^{-(\tau(t)-\tau(s))}\) at all separations. Crucially \(\tau(b)\le\alpha\log(b/(Ax))+O(1)\).

The right hand side is the correlation of \(e^{-\tau(u)}B(e^{2\tau(u)})\) for standard Brownian motion \(B\). By the same Gaussian comparison as above, the middle factor is at least
\[
 \Pr\{B(v)\le0,\ 1\le v\le e^{2\tau(b)}\}
 \ \gtrsim\ e^{-\tau(b)}\ \gtrsim\ x^\alpha.
\]
For the first inequality restrict \(B(1)\) to \([-2,-1]\) and apply reflection to the subsequent increments. Multiplying the three bounds proves the claim.
