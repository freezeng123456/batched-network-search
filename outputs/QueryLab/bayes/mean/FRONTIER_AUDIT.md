# Independent check of the two-dimensional frontier

The result in [FRONTIER](FRONTIER.md) survives under [SHARP](SHARP.md)'s scoring rule. Specify that \(D\) uses the best of at most \(L\) **reported** visits, and \(q_*=1\) at \(\lambda=0\). If all \(T\) visits count regardless of \(L\), continuum access with \(L=o(T)\) gives \(\inf E U=O(L/T)\to0\) by SHARP at \(L=T\), contradicting the positive constant.

**Geometry and duality.** [Fejes Tóth, p. 261](https://link.springer.com/content/pdf/10.1007/s00454-007-1337-4.pdf#page=3) allows arbitrary centers and either increasing power. Integrating in six sectors gives \(j_1=5/(18\sqrt3)\), \(j_2=14/405\). In physical coordinates the price equation is
\[
 \mu=g(x)\left(j_1c/d^2+2\theta j_2 c^2/d^3\right).
\]
Substituting \(d=ys/(4\pi\sqrt{\det\Gamma})\) gives exactly \(\mu=A_vH^2\). The pointwise infimum with this price integrates to \(F+\mu\), because the candidate has mass one. This certifies the lower bound even for nonradial and irregular allocations. The boundary mesh costs \(O(n^{3/4})\) per fixed square and adds \(O(n^{-1/4})\) to scaled distance. The same triangular lattice attains both local bounds.

**Scalar check.** Put \(x=r_0^2-1,\ J=1+x\log(1+1/x)/2\). Direct integration gives
\[
 \tau=x/(2J),\quad P=J[1+x/2-(1+x)(J-1)],\quad
 Q=J^2[(1+x)\log(1+1/x)+1/2].
\]
These give \(P=1+\tau+o(\tau)\), \(Q=\log(1/(2\tau))+1/2+o(1)\), and endpoints \(9/8,27/8\) as \(\tau\) grows. The curvature bound supplies \(E[V^{2+\eta}]<\infty\) for small \(\eta>0\), enough for both remainder estimates.

**Limits.** The conditional price can vary with the transcript. The global weight \(\theta>0\) stays fixed. The lower bound clips before TV comparison, then uses the padded list for a uniform tail bound on compact spectra. On the upper side \(p'=2+\eta\) works for \(p'\zeta>(\nu-2)\eta/(2\nu)\) in POWERS. This supplies uniform integrability for fixed safety fraction. Writing \(G(\theta)=EF(V,\theta)\), every sequence attaining the weighted optimum satisfies
\[
 \frac{G(\theta+h)-G(\theta)}h\le\liminf EU^2
 \le\limsup EU^2\le\frac{G(\theta)-G(\theta-h)}h
\]
for \(0<h<\theta\). Monotonicity of \(Q\) and integrability at \(\theta/2\) justify differentiation. Thus both coordinates are attained without exchanging a constrained infimum and a limit. The small-allowance expansion takes the horizon limit first.

I checked the use of the posterior, precision and backup bounds at the transfer steps. This audit takes those underlying lemmas as inputs and makes no finite-horizon claim.
