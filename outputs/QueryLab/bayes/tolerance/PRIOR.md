# What is known about the Gaussian coverage limit?

**Verdict.** The continuum optimization in [dense_value](DENSE.md), including its planar local shape, follows from published results. I found no explicit statement of the planar Gaussian differential equation below. It is a short specialization. The noisy search reduction, its converse for adaptive visits, and the transfer to a random cloud require separate proof.

## Direct precedent

[Dereich and Vormoor, *The High Resolution Vector Quantization Problem with Orlicz Norm Distortion* (2011)](https://arxiv.org/pdf/1010.4248) allow bounded, nondecreasing, left-continuous losses vanishing at zero (p. 3). Take
\[
 \varphi(t)=\sum_j w_j\mathbf1\{t>c_j\},\quad c_j>0,\quad w_j>0,\quad \sum_jw_j=1.
\]
For one threshold, dividing the loss by an allowed error probability gives the excess-distortion radius in their Theorem 1.1. To avoid inversion, set \(R=r^{-m}\), with radii \(rc_j\) and \(K/R\to x>0\). For any probability density \(f\), their Propositions 3.1 and 4.1 give
\[
 \lim_{R\to\infty}\left[\inf_{|P|\le K} E\varphi(R^{1/m}d(X,P))\right]
   =\inf_{u\ge0,\,\int u\le x}\int f(z)g(u(z))\,dz .
\]
The lower bound takes a vaguely convergent subsequence of point measures divided by \(R\), whose absolutely continuous part has mass at most \(x\). For achievability restrict the source to a large cube and renormalize, losing at most the tail mass. Apply Proposition 3.1 with \((1-\epsilon)u\) for budget slack, then use bounded convergence. No Gaussian moment assumption is needed. Their Theorem 5.1 gives dual allocation for the inverse problem.

For one unit threshold, their uniform-cube cost (Theorem 2.1) is \(g(s)=1-F_m(s)\). Project centers into the cube and repeat periodically for one direction. Clip a fixed periodic competitor to larger cubes for the other, losing only boundary order in coverage and excess count. For a Gaussian, the linear change of variables in this **integral** gives the factor \(1/\sqrt{\det\Gamma}\) on the budget.

[Their Lemma 2.3](https://arxiv.org/pdf/1010.4248#page=7) states the planar regular-hexagon formula without proof. [G. Fejes Tóth (2007), pp. 260–261](https://link.springer.com/content/pdf/10.1007/s00454-007-1337-4.pdf) proves the finite convex-domain inequality for at least two centers and gives the extension to every nonincreasing radial reward. A triangular lattice clipped with negligible boundary loss attains the bound asymptotically. Consequently \(C(s)=1-g(s)=\sum_jw_jF_2(c_j^2s)\). In higher dimensions the local problem uses a shared configuration. Separate threshold optima need not be simultaneously attainable.

## Two consequences

For a standard planar Gaussian set \(H(v)=\sup_{s\ge0}(C(s)-vs)\), \(d(v)=-H'(v)\) almost everywhere, \(L=C'_+(0)\). With multiplier \(\lambda/(2\pi)\), choose density \(d(\lambda e^{\|z\|^2/2})\). Polar integration gives budget and success
\[
 x=2\pi\int_\lambda^L d(v)\,dv/v,\qquad
 G(x)=\lambda\int_\lambda^L C(d(v))\,dv/v^2=H(\lambda)
\]
since \(-(H(v)/v)'=C(d(v))/v^2\). At one unit threshold, let \(a=1/(2\sqrt3)\). In the overlap range \(a<s<4a/3\), subtracting the six disk caps gives \(F_2(s)=s(\pi-6\theta)+6a\tan\theta\), \(\theta=\arccos\sqrt{a/s}\), and \(F'_2(s)=\pi-6\theta\). Thus \(H(\lambda)=\sqrt3\tan((\pi-\lambda)/6)\) on \([0,\pi]\), so
\[
 G'_2(x)=\tfrac12-\tfrac3\pi\arctan(G_2(x)/\sqrt3),\qquad G_2(0)=0.
\]
For two different radii at the same positive budget, each separate optimum uses a different support disk. Indeed the scaled unit problem has budget \(c_j^2 x\), and its support radius \(\sqrt{2\log(\pi/\lambda)}\) strictly increases with budget. Each optimizer is unique almost everywhere. The joint weighted optimum therefore falls strictly below the weighted sum of the separate optima.

More generally, the full Gaussian curve determines the local geometry. In (3) of [dense_value](DENSE.md) recover \(x(\tau)\) by maximizing \(G_m(x)-\tau x\). Set \(p=m/2\), \(b=\kappa_m\phi_m(0)\). For \(z>0\), integration gives
\[
 \int_0^\infty e^{-zt}x(be^{-t})dt=
 \kappa_m 2^p\Gamma(p+1)z^{-p-1}\int_0^{d_c}(D(s)/\kappa_m)^z ds.
\]
Positive integers give moments of a measure on \([0,1]\) of known mass \(d_c\). These determine the decreasing rearrangement \(D\) almost everywhere and hence \(F_m\).

## Nearby formulations

[Kostina and Verdú (2012)](https://arxiv.org/pdf/1102.3944) give finite-blocklength excess-distortion bounds and a growing-blocklength approximation. [Drezner and Suzuki (2010)](https://doi.org/10.1057/jors.2009.10) optimize finite polygon coverage by multistart search. [Gastner and Newman (2006)](https://doi.org/10.1103/PhysRevE.74.016117) study mean nearest-facility distance, explaining their two-thirds power allocation. [Lazos and Poovendran](https://labs.ece.uw.edu/nsl/papers/TOSN-06.pdf) analyze random sensor deployment. None of these alternatives supplies the fixed-dimensional optimized Gaussian curve as directly as Dereich and Vormoor.
