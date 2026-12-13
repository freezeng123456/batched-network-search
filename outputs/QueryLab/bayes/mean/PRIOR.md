# Prior art for the planar Gaussian tradeoff

**Assessment.** The weighted allocation, tail constant and endpoint ratio have strong precedents. The most distinctive results I could isolate in [FRONTIER](FRONTIER.md) are the explicit interior curve, the additive constant in the small-allowance logarithm, and their transfer through noisy adaptive search with random curvature. I found no matching statement of these in the primary sources checked. Priority remains open. I reviewed the quantization step only.

## Direct overlap

* [Lee and Neuhoff (1996)](https://doi.org/10.1109/18.485715), Example 3.1 and [appendix, manuscript p. 22](https://citeseerx.ist.psu.edu/document?doi=ad779f1ed86dc540fa795a18ad84c5a32214315f&repid=rep1&type=pdf#page=23), give the error-length density for iid standard planar Gaussian observations, assuming hexagonal cells and the squared-error optimal point density. Beyond the outer transition their predicted density of \(W=\sqrt n\,d\) is \(896\pi^2/(405w^5)\). Integration gives \(\Pr(W^2>x)=224\pi^2/(405x^2)=(4\pi)^2j_2/x^2\), exactly the conditional tail coefficient in [mismatch_audit](LAW.md) after removing search scaling. [Neuhoff’s rigorous companion](https://doi.org/10.1109/18.485716) describes conditions on convergence of point densities and cell shape profiles. The stronger quantifier here is convergence for *every* asymptotically sharp sequence without assuming shape convergence.
* [Graf, Luschgy and Pagès (2008), Theorem 1, (2.7)–(2.8)](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=5) already imply divergence at design/test distance orders \((r,s)=(2,4)\) in two dimensions. Reversing the orders gives the lower bound \(9/8\) times optimal mean directly. Indeed, writing \(g\) for the standard Gaussian density, the ratio is
  \[
  \frac{\int g^{1/3}\int g^{2/3}}{(\int g^{1/2})^2}=\frac{6\pi\cdot3\pi}{(4\pi)^2}.
  \]
  Covariance factors cancel. Their lower bound alone does not establish equality for every sharp sequence.

## Short deductions from existing results

[Dereich and Vormoor, Theorems 1.1, 1.3 and Lemma 2.3](https://arxiv.org/pdf/1010.4248#page=4) imply the fixed-parameter weighted high-resolution problem (4). For \(c=L/(2n)\) fixed take \(\phi(t)=(ct^2+\theta c^2t^4)/F\), with \(F\) the optimal value in (4). The local cost at density \(d\) is \((cj_1/d+\theta c^2j_2/d^2)/F\). The minimal allocation mass at cost at most one equals one by rescaling. Their norm limit therefore gives the desired expectation limit by squeezing the scale between \(1\pm\delta\) in units of \(n^{-1/2}\). Gaussian tails satisfy their moment condition for this polynomial gauge. Their result already includes the simultaneous hexagonal optimum.

For any sharp order-\(r\) list the point density tends weakly to \(\rho\propto g^{2/(2+r)}\). [Proposition 4.1](https://arxiv.org/pdf/1010.4248#page=13) with the allowed left-continuous function \(\phi(t)=1_{\{t>z\}}\) and Lemma 2.3 give the tail lower bound (3) of mismatch_audit directly. Equality of the limiting design moment forces the law of \(|U|/\sqrt{\rho(Y)}\), with \(U\) independent uniform on the unit-area hexagon. For planar Gaussians the random factor in \(1/\rho(Y)\) is Pareto of index \(1+r/2\) from the exponential law of \(\chi^2_2/2\). Lower moments converge, giving equality at \(9/8\).

This also yields the [Graf–Luschgy–Pagès conjectured equality, p. 132](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=6) for **exact** Gaussian planar optimizers at every \(s<r+2\). Their [Theorem 2 and Example 1](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=16) bound a higher scaled moment of order \(s'\in(\max(s,r),r+2)\), supplying uniform integrability. This inference for \(s>r\) need not extend to arbitrary sharp lists.

## Neighboring questions

[Zeger, Bist and Linder](https://mast.queensu.ca/~linder/pdf/ZeBiLi94.pdf#page=3) consider minimax lattice quantization across source densities on bounded support. [Kochman and Wornell, §IV](https://sia.mit.edu/dev_site/wp-content/uploads/2015/04/2014-kochman-wornell-ieeei.pdf#page=4) consider distortion variance among mean-optimal scalar quantizers of fixed size as the averaging block grows. Here the source is Gaussian, resolution grows first, and the constraint permits excess mean. A minimax objective over the two normalized losses would be a direct optimization along the resulting frontier. The sharper comparison is the explicit constrained expansion including its constant term, with one common multiplier across curvature states.
