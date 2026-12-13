# An explicit optimal slope design at smoothness 5/2

For the [unit-circle variance problem](SLOPE.md), the candidate sharp coefficient has the following closed algebraic construction:
\[
 0.39666899020<C_{5/2}<0.39666899023 .
\]
This is the deterministic extremal design of [V. V. Arestov (1972), Theorem 5 and equations (27)–(31), (49)–(53)](https://acta.bibl.u-szeged.hu/14362/1/math_033_fasc_003_004_243-267.pdf#page=18) at p=2, in the normalization of the Bayesian slope problem. The derivation below uses the dual equality of SLOPE and a quintic spline with contact points at geometrically increasing spacings. It gives a signed measure for the derivative estimator and positive probabilities for choosing where to sample. These weights serve different purposes. This calculation concerns the known Fourier normalization and unit observation variance. Arestov's work supplies the inequality, extremizer and differentiation operator. Here they determine a sampling law for noisy Matérn measurements.

[Sampling implementation](quintic.py) · [Symbolic and interval checks](check_quintic.py) · [Use in the exact-hit problem](ALLOCATION.md)

## A useful finite design

For n localization observations write \(h=n^{-1/5}\). Each positive position below is paired with its reflection around the estimated center. Signs are reversed for the derivative coefficients upon reflection. The fractions are **per side**. Multiply offsets by h and divide derivative coefficients by h.

| Positive offset | Derivative coefficient | Sampling fraction |
|---:|---:|---:|
| 2.199673 | .242098 | .493675 |
| 10.489345 | −.003102 | .006325 |

Use full-precision values and reimpose the low-order moments when sites shift. Posterior regression can be used directly on the actual observations. The table gives an asymptotic design and can be poor at small n. In particular the second offset may wrap around the circle, and even an individual reading there can exceed its continuous allocation. The limiting normalized mean-square errors of the specified linear estimators at the unperturbed center are as follows.

| Pairs retained | Variance coefficient | Relative excess over optimum |
|---:|---:|---:|
| 1 | .4481890654 | 12.99% |
| 2 | .4008201936 | 1.05% |
| 3 | .3967664297 | .0246% |
| 4 | .3966707956 | .00046% |

The posterior variance can only be smaller than these estimator errors. Two or more pairs permit the target displacement correction of SLOPE. A single pair loses this robustness. This is especially relevant if the objective has a nonzero second derivative at the maximum.

## Algebraic construction

Here \(s=\nu+1/2=3\), so by Plancherel the squared homogeneous norm in the denominator of the slope supremum is \(\int |g'''|^2\). We construct a bounded odd function F with a nonzero slope and contacts of alternating sign away from zero. Set
\[
 z=1+\sqrt3,\qquad r=(z+\sqrt{z^2-4})/2,\qquad
 t=r^4-r^3,\quad d=t+4r^2-r+1,
 \quad U=t+r^2,\quad V=-2t+r^2,\quad W=t-r^2-r+1 .
\]
Define \(P(0)=1\) by specifying the derivative
\[
 P'(x)=40x(x-1)(U+Vx+Wx^2)/d,\qquad 0\le x\le1 .
\]
Write \(P(x)=1+\sum_{j=2}^5 p_j x^j\). Then \(P(1)=-1\) and \(r^jP^{(j)}(1)=-P^{(j)}(0)\) for \(j=1,\ldots,4\). Expand and use \(r^4-2r^3-2r+1=0\). Since \(U,W>0,\ V^2<4UW\), P strictly decreases in the interior. Its fifth derivative is positive.

Take a root \(\ell\) in \([3.76859321810393,3.76859321810396]\) of
\[
 20\ell^4+18p_2\ell^2-14p_3\ell+8p_4=0 .
\]
The endpoint signs are opposite. Put \(d_j=p_j/\ell^j\) for \(j=2,3,4\) and \(d_5=1+d_2-d_3+d_4\). Define
\[
 Q(x)=1+\sum_{j=2}^5d_j(x-1)^j .
\]
Then \(Q(0)=Q''(0)=0\) and \(Q'(1)=0\). Its derivatives through order four match the first P segment at unit position with interval length \(\ell\). Here \(d_2<0,d_3>0,d_4<0,d_5<0\) and \(-2d_2+5d_5>0\). Expanding \(Q'(1-u)\) shows \(Q'>0\) on \([0,1)\). Exact polynomial identities and the strict numerical inequalities can be reproduced with [the interval script](check_quintic.py) using SymPy and python-flint.

On \([0,1]\) put \(F=Q\). For \(j\ge0\) let \(x_j=1+\ell(r^j-1)/(r-1)\) and on \([x_j,x_{j+1}]\) put
\[
 F(x)=(-1)^j P((x-x_j)/(\ell r^j)).
\]
Extend by oddness. The pieces match through order four at every nonzero knot. At zero F has continuous derivatives through order three, fourth-derivative jump \(J=2Q^{(4)}(0)>0\) and no fifth-derivative jump. Its sup norm is one. Its third derivative lies in \(L^2\) because the segment energies form a geometric series of ratio \(r^{-5}\).

Let \(\gamma_j\) be the fifth-derivative jumps at the positive knots. With \(p=P^{(5)}/\ell^5\), they are
\[
 \gamma_0=p-Q^{(5)}>0,\qquad
 \gamma_j=(-1)^j p(1+r^{-5})r^{-5(j-1)},\quad j\ge1 .
\]
Each jump has the sign of the value there, and the jumps at negative knots have the opposite signs. Set \(S=2\sum_j|\gamma_j|\) and \(a=S^{1/5}\). For \(G(x)=F(x/a)\) the total absolute fifth-derivative jump is one, and the fourth-derivative jump at zero is \(J_a=J/a^4\).

## Certificate of optimality

Write \(\lambda\) for the signed measure with weights \(a^{-5}\gamma_j\) at \(a x_j\) and their negatives at \(-a x_j\). Integration by parts on the intervals, or the distributional sixth derivative, gives for every smooth compactly supported g
\[
 J_a g'(0)=\int G'''g'''\,dx+\int g\,d\lambda.
\]
Indeed \(G^{(6)}=J_a\delta'_0+\lambda\). Since \(\|\lambda\|_{\rm TV}=1\), Cauchy–Schwarz gives
\[
 \frac{|g'(0)|^2}{\|g\|_\infty^2+\|g'''\|_2^2}
 \le \frac{1+\|G'''\|_2^2}{J_a^2}.
\]
The function G itself attains equality by approximation. Multiply it by a smooth cutoff equal to one up to distance R and zero beyond \(2R\), valued in \([0,1]\). On that annulus derivatives of orders zero through two are \(O(R^{-j})\) at order j by geometric spacing. The third derivatives converge in \(L^2\) by the product rule and the integrable tail. Smooth mollification of each cutoff then approximates its slope at zero and its third derivative with sup norm at most one. Against \(\lambda\) these approximations converge to the signed contacts, so \(\int G\,d\lambda=1\). Consequently \(J_aG'(0)=1+\|G'''\|_2^2\). By [the variational formula](SLOPE.md),
\[
 C_{5/2}=\frac{G'(0)}{J_a}=\frac{a^3 Q'(0)}{J}.
\]
The same identity represents the minimizing signed measure by \(\lambda/J_a\) since the residual acts by \(\int G'''g'''/J_a\), of dual norm at most \(\|G'''\|_2/J_a\). The lower bound forces equality. Its infinitely many contacts explain why two or three finite pairs can be close to optimal without attaining the exact constant.

## Computing a finite approximation

Truncate the positive weights at the desired number of knots, restore oddness and rescale all coefficients by a common scalar so \(2\sum c_i x_i=1\). For these unscaled offsets put
\[
 A=(2\sum_i|c_i|)^2,\qquad
 B=\tfrac12\sum_{i,j} c_i c_j
  \left(d^5/5+e d^4/2+e^2d^3/3\right),
 \quad d=\min(x_i,x_j),\quad e=|x_i-x_j| .
\]
This B is the squared negative-order norm of the derivative residual. A third antiderivative on the positive half-line is \(\tfrac12\sum_{x_i>x}c_i(x_i-x)^2\), extended evenly. Its jump in first derivative at zero is \(-1\) and its third distributional derivative is \(-\delta'_0-\mu\). Integrating the square gives the stated expression. Dilate the knots by \(u=(2A/(3B))^{1/5}\), divide the weights by u and use fractions \(|c_i|/\sqrt A\). The resulting coefficient is \(A/u^2+B u^3\), giving the table. Absolute third moments of the full signed measure are finite by the geometric tail, so Taylor subtraction and dominated convergence justify the finite approximations as the number of pairs tends to infinity.
