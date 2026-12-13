# One-dimensional near-critical cells

Let the circle have length one. Write \(f\) for the centered Gaussian field with covariance
\((I+\Delta)^{-(\nu+1/2)}\), \(2<\nu<3\), \(a=\nu-2\), \(b=1+a\),
\(g=f'\), \(H=g'\). In each dyadic cell \(J\) of length \(s\), let \(u_J\) be the fitted affine derivative,
\(v_J=u_J'\), with all the fits jointly Gaussian and, uniformly for \(x\in J\),
\[
  \|u_J(x)-g(x)\|_2\le Ls^b,\qquad
  \|v_J(x)-H(x)\|_2\le Ls^a.
\]
The same proof allows jointly Gaussian differentiable fits with these bounds. This is a statement about a deterministic family of fits, without conditioning on selection by a search. A subset of the counted cells is bounded by the same count.

For \(A\ge0\), let \(N_s(A)\) count cells with \(\inf_J |u_J|\le A s^b\). Then for every positive integer \(p\),
\[
  \sup_s \mathbb E N_s(A)^p\le C_{p,L,\nu}(1+A)^p.
\]
The bound also holds directly for \(u_J=g\) on every cell. In particular the total number of distinct continuum zeros of \(g\) has every finite moment. Constants here need not be uniform as \(\nu\) approaches either endpoint.

## Two facts about the field

1. \(\|H(x)-H(y)\|_2\le C |x-y|^a\). The squared norm is at most a constant times \(\sum_{k\ge1} k^{-1-2a}\min(1,k^2|x-y|^2)\), split at the reciprocal distance. Gaussian higher moments give a continuous modification of \(H\), and integrating the mean-square derivatives gives the \(C^2\) modification of \(f\).
2. For distinct sites, the conditional standard deviation of \(g(x)\) given any preceding derivatives \(g(y_j)\) is at least \(c r^b\), where \(r\) is the closest circular distance to those sites. The first standard deviation is a positive constant. In the covariance Hilbert space of \(f\), whose norm is the periodic Sobolev norm of order \(t=\nu+1/2\), take a smooth bump \(q(z)=r\psi((z-x)/r)\) supported within radius \(r/3\), with \(\psi'(0)=1\). Its derivative is one at \(x\) and zero at all earlier sites. Its norm is at most \(C r^{3/2-t}=C r^{-b}\) by Fourier scaling (the Fourier coefficients are \(r^2 e^{-2\pi ikx}\widehat\psi(rk)\)). Pairing against this bump bounds the standard deviation of every linear prediction residual from below by the reciprocal norm.

## Counting and Gaussian conditioning

Set \(B=\max(1,A)\), \(h=Bs^b\), and let \(\phi_h\) be the centered normal density with standard deviation \(h\). For any \(C^1\) function on one cell,
\[
 \mathbf 1_{\{\inf_J |u|\le h\}}
 \le C\int_J (|u'(x)|+h/s)\phi_h(u(x))\,dx .
\]
If the whole cell stays in \([-2h,2h]\), the term \(h/s\) suffices. Otherwise, from a point within \([-h,h]\) to a first exit from \([-2h,2h]\), variation inside the larger band is at least \(h\). This avoids transferring a uniform fit error across all cells.

Use two alternating colors on a nontrivial dyadic circle partition, so points from distinct cells of the same color are separated by at least \(s\). The single-cell case is immediate. Expand each color count's falling factorial of order \(n\) over ordered distinct cells. For fixed integration sites \(x_i\), set \(U_i=u_{J_i}(x_i), V_i=v_{J_i}(x_i), G_i=g(x_i)\). Introduce independent standard Gaussian variables \(Z_i\), independent of everything else, and \(Y=U+hZ\). The expected product of integrands is exactly
\[
 p_Y(0)\; \mathbb E\left[\prod_i (|V_i|+h/s)\mid Y=0\right].
\]
The noise is only an integration device. For every coefficient vector \(w\),
\[
  \operatorname{sd}(w^\top G)\le \operatorname{sd}(w^\top U)+L\sqrt n\,s^b|w|\le (1+L\sqrt n)\operatorname{sd}(w^\top Y).
\]
Thus \(\Sigma_Y\succeq c_{n,L}\Sigma_G\) and the determinant bound for \(G\) transfers to \(Y\).

For \(n\ge2\), cut at a largest empty gap and write the remaining consecutive gaps as \(d_1,\ldots,d_{n-1}\). Each newly added point has nearest preceding distance equal to the preceding gap, since the omitted gap is at least as large as any of these. Fact 2 and successive Gaussian prediction give
\[
  (\det\Sigma_Y)^{-1/2}\le C_n\prod_{j=1}^{n-1}d_j^{-b}.
\]
Write \(r_i\) for the shortest retained incident gap, using the sole one at either end. For the neighbor \(k\) at signed displacement \(\delta_i=x_k-x_i\) along this gap,
\[
 \left\|V_i-\frac{Y_k-Y_i}{\delta_i}\right\|_2
 \le Ls^a+C r_i^a+\frac{2Ls^b+\sqrt2h}{r_i}
 \le C_L B r_i^a.
\]
Fact 1 controls the true secant error and \(r_i\ge s\). At \(Y=0\) this residual equals \(V_i\), and Gaussian conditioning can only reduce the residual covariance. For centered fits, conditional Hölder and Gaussian moments now bound the conditional product by \(C_n B^n\prod_i r_i^a\), including \(h/s\). For noncentered fits put \(z=|\Sigma_Y^{-1/2}\mathbb EY|\). Gaussian regression bounds each conditional mean of a residual by \((1+z)\) times its unconditional \(L^2\) norm. The extra \((1+z)^n\) is absorbed by \(e^{-z^2/2}\) from the density. For \(n=1\) use just \(\|V_1\|_2\le C_L\) and the constant marginal density bound.

## The integrable gain

Choose a single globally shortest retained gap. For each vertex, use the incident gap on the path toward it, using the chosen gap at both its ends. Each such incident gap is at least as long as the nearest gap at its vertex. Every gap is used once, and the shortest is used twice. Hence
\[
 \prod_{i=1}^n r_i\le \min_j d_j\prod_{j=1}^{n-1}d_j .
\]
Multiplying the bounds gives \(C_n B^n(\min d)^a\prod_j d_j^{-1}\). Summing over distinct cells integrates over disjoint product interiors. Sorting costs at most a constant depending on \(n\), with one free location on the circle and the retained gaps as coordinates. Dropping restrictions on the gaps to enlarge their domain, for \(m=n-1\),
\[
  \int_{(0,1)^m}(\min d)^a\prod_{j=1}^m\frac{dd_j}{d_j}
   =m\int_0^1 t^{a-1}\log(1/t)^{m-1}\,dt
   =m!\,a^{-m}.
\]
This bounds each falling factorial moment. Expanding ordinary powers and combining colors proves the assertion. For the true derivative at threshold zero any finite collection of distinct zeros eventually occupies distinct cells, so Fatou gives the continuum count claim, including exclusion of infinitely many zeros almost surely.

One can track the order dependence. The determinant comparison costs at most \((C\sqrt n)^n\). The conditional product, after stripping the gap powers and absorbing the density exponential, costs at most \((CB\sqrt n)^n\), since \(\sup_{z\ge0}(\sqrt n+z)^n e^{-z^2/2}\le (C\sqrt n)^n\). Sorting costs at most \(n!\) and the gap integral at most \(C_a^n n!\). Thus each falling factorial moment is at most \((CB n^3)^n\). For integer counts \(k\ge2n\), \(k^n\le 2^n(k)_n\), and smaller counts cost at most \((2n)^n\). Consequently \(\|N_s(A)\|_p\le C B p^3\) for \(p\ge1\), and \(\Pr[N_s(A)>C' B t^3]\le e^{-t}\) for \(t\ge1\) by Markov with \(p=\lceil t\rceil\). These exponents are upper bounds only.

## A fixed endpoint

Suppose on an interval that \(g(0)=0\) deterministically, \(\operatorname{Var}H(0)>0\), the increment estimate holds up to the endpoint, and interior derivative bumps give Fact 2 with radius also limited by distance to the boundary. These hypotheses hold for the Neumann interval field with the same spectral power. Its cosine expansion gives Fact 1 and a nonzero variance at the endpoint for the second derivative. Even periodic reflection of the interior bump gives the same norm bound. They also hold on either side of a circle pinned by conditioning on \(g(0)=0\), since bumps away from zero respect that constraint and \(g(0),H(0)\) are uncorrelated before conditioning.

Treat the two halves separately for two fixed ends. Drop the cell touching the fixed endpoint at a cost of one. In the left half order sites from zero and put \(d_1=x_1\), \(d_i=x_i-x_{i-1}\) thereafter. Now \(\operatorname{sd}(g(x_1))\gtrsim d_1\) by \(g(x)/x\to H(0)\) in \(L^2\) near zero and the interior bump bound away from zero. The determinant bound becomes
\[
 C_n d_1^{-1}\prod_{i=2}^n d_i^{-b}.
\]
Use the endpoint as an available known zero in the secant estimate. The shortest incident gaps at the sampled sites satisfy \(\prod_{i=1}^n r_i\le (\min_i d_i)\prod_{i=2}^n d_i\) by the same assignment toward a shortest gap, with no vertex to assign at zero. This includes \(n=1\). The same finite integral now has \(m=n\). A regular unpinned opposite end requires the usual nondegenerate marginal and interior prediction bounds up to that end.

The deterministic zero alone is insufficient. For example, condition the original field on both \(g(0)=H(0)=0\). Then \(\operatorname{sd}g(2x)\lesssim x^b\) by Fact 1 and integration, while \(\operatorname{sd}(g(2x)\mid g(x))\gtrsim x^b\) by a bump at \(2x\) away from both constrained sites. Thus the correlation of \(g(x),g(2x)\) stays bounded away from one for small \(x>0\). Centered Gaussian sign disagreement has probability bounded below by a positive constant. Each dyadic annulus \([x,2x]\) down to \(x=s\) has such a chance of a zero in its interior. The annuli are unions of disjoint dyadic cell interiors up to endpoints, which are almost surely nonzeros. The expected true zero-cell count therefore grows at least as \(c\log(1/s)\).
