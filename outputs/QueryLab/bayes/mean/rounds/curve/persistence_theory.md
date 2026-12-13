# Persistence of twice-integrated sub-fractional Brownian motion

## Results

For standard two-sided fBm with index \(H\in(0,1)\), write
\(S(t)=(B_H(t)+B_H(-t))/\sqrt 2\), \(Z(t)=\int_0^t(t-u)S(u)\,du\).
The harmless positive factor gives the same exponent for \(Y=\sqrt 2Z\).
Define \(\theta(H)=-\lim_{L\to\infty}L^{-1}\log P(Z\le0\text{ on }[1,e^L])\).
The following are deductions from the covariance and Gaussian comparison.

\[
\boxed{\frac{3}{16}\min(2H,1)\le\theta(H)\le
\min\left(H,\frac38\sqrt{H(2-H)}\right).}
\]
For \(H\ge1/2\) another upper bound is \(H\sqrt{15}/8\). In particular
\[
 \boxed{3/16\le\theta(1/2)\le\sqrt{15}/16=0.242061\ldots<1/4.}
\]
The exponent is continuous on \((0,1)\), satisfies \(\theta(H)\sim H\) at zero, and tends to a **positive** limit in \([3/16,3/8]\) at one. The normalized limiting process at one is essential because the unnormalized sum cancels at \(H=1\).

There is also a transfer result. For real \(\beta\ge 7/4\), the Brownian integral \(I_\beta(t)=\int_0^t(t-s)^\beta\,dW_s\) has exponent
\[
 \boxed{\frac3{16}\le b_\beta\le\frac3{16}\sqrt{\frac{2\beta+1}{2\beta-1}}.}
\]
Thus \(b_\beta-3/16=O(1/\beta)\). The bound gives no matching positive lower bound on this difference. The Brownian order is measured from Brownian motion, so that \(b_1=1/4\) and \(b_2=\theta(1/2)\).

## Comparison with primary work

* [Bojdecki, Gorostiza and Talarczyk, 2004](https://www.sciencedirect.com/science/article/abs/pii/S0167715204001932), eq. (2.1), identify \(S\) as sub-fractional Brownian motion with their parameter \(h=2H\). This identification assumes the standard fBm covariance across the two half-lines. Taking independent left and right fBm copies changes the problem except at \(H=1/2\).
* [Aurzada and Dereich, 2013](https://www.numdam.org/articles/10.1214/11-AIHP427/) prove a nonincreasing exponent in the Brownian integration order and universality under hypotheses on the driving process. [Aurzada and Kilian, 2022](https://arxiv.org/pdf/2007.01254#page=3) give the Riemann–Liouville parameter convention \(H_{RL}=\beta+1/2\), explain the limiting exponent and state the continuity criterion used below. [Molchan, 2025 preprint](https://arxiv.org/pdf/2509.10265#page=5), Statements 1.3 and 1.5, studies fractional integrals of **one-sided** fractional noise. Its parameters for the Brownian specialization here are \((3,1/2)\). The \(1/4\) result for \((2,1/2)\) concerns one fewer integration. The small exponent near \(H=1\) for that one-sided family does not transfer to the symmetric sum.
* [Poplavskyi and Schehr, 2018](https://arxiv.org/abs/1806.11275) obtained the sech exponent. The rigorous input here is [FitzGerald, Tribe and Zaboronski, Annals of Probability 2022, §3.1, eqs. (20)–(21)](https://arxiv.org/pdf/2107.14504#page=15), giving \(3/16\) for stationary unit-variance Gaussian correlation \(\operatorname{sech}(t/2)\). The rate scales linearly under time dilation. This is the infinite-order endpoint, with no identification of the order-two value.
* The sources checked did not establish an exact order-two value or the finite-order upper bound displayed here. This is a scoped literature check, not a priority claim. A [conference abstract](https://www.ma.huji.ac.il/~conferences/CGF/) mentions work in progress on higher-order integrated Brownian motion.

## Finite Brownian order

The Lamperti transform is \(e^{-(\beta+1/2)t}I_\beta(e^t)\), normalized to variance one. Its correlation at lag \(t\ge0\) is
\[
 D_\beta(t)=(2\beta+1)e^{-t/2}\int_0^1[(1-u)(1-e^{-t}u)]^\beta du.
\]
Put \(x=t/2, q=\tanh x, w=(1+e^{-t})u/2\). The first root of the quadratic below is \(1/(1+q)\), which is the new endpoint. Hence
\[
 D_\beta(t)\cosh x=(2\beta+1)\int_0^1[(1-w)^2-q^2 w^2]_+^\beta\,dw\le1.
\]
For \(\beta\ge1\), use the supporting line of \(z\mapsto(z_+)^\beta\) at \((1-w)^2\). The integrated deficit is at most
\((2\beta+1)\beta q^2\int_0^1 w^2(1-w)^{2\beta-2}dw=q^2/(2\beta-1)\).
Let \(a=(2\beta-1)^{-1}\) and \(G(x)=\cosh x/(1-aq^2)\). For \(a\le2/5\),
\[
 G''/G=1+2a\frac{(1-q^2)^2(1+3a q^2)}{(1-a q^2)^2}\le 1+2a,
\]
because \((1-u)\sqrt{1+3au}\le(1-u)(1+3au/2)\le1-au\) on \([0,1]\).
Since \(G(0)=1,G'(0)=0\), comparison for the scalar linear ODE gives
\[
 \operatorname{sech}(\sqrt{1+2a}\,t/2)\le D_\beta(t)\le \operatorname{sech}(t/2).
\]
Slepian comparison with the sech process proves both exponent bounds. The faster time dilation cannot be decreased for this covariance comparison because \(-D_\beta''(0)=(1+2a)/4\). The slower one cannot be increased because the tail decays as \(e^{-t/2}\). For \(H=1/2\), \(S\) is standard Brownian motion and stochastic Fubini gives \(Z=I_2/2\). In particular \(D_2(t)=(10e^{-t/2}-5e^{-3t/2}+e^{-5t/2})/6\).

## Covariance for general H

Write \(p=2H\), \(d=(p+1)(p+2)(p+3)(p+4)\).
The input covariance is \(s^p+t^p-((s+t)^p+|s-t|^p)/2\). Two integrations in each variable give
\[
 C(s,t)=\frac{s^{p+2}t^2+t^{p+2}s^2}{2(p+1)(p+2)}
 -\frac{(s+t)^{p+4}+|s-t|^{p+4}-2s^{p+4}-2t^{p+4}}{2d}.
\]
This can be checked by differentiating twice in each argument and checking zero value and first derivative on the axes. Put \(V=C(1,1)=((p+3)(p+4)+2-2^{p+3})/d\).
The normalized Lamperti correlation at lag \(t\ge0\) is \(R_H(t)=e^{(H+2)t}C(1,e^{-t})/V\).
Write \(E_b(t)=e^{-b|t|}\). The binomial series gives
\[
 V R_H=\frac{E_H}{2(p+1)(p+2)}-\frac{E_{2-H}}{24}
 +\frac{E_{2+H}}{d}-\frac1d\sum_{k\ge3}\binom{p+4}{2k}E_{2k-2-H}.
 \tag{1}
\]
For \(H<1/2\) the tail coefficients **including the minus sign** are positive. For \(H>1/2\) they are negative. For \(H=1/2\) they vanish. The ordered rates are distinct.

### A positive mixture

Denote by \(K_{a_1,\dots,a_m}\) the convolution on the line of the \(E_{a_j}\), normalized to value one at zero. It is a Gaussian correlation by its nonnegative Fourier transform. For \(H<1/2\), \(R_H\) is a convex mixture of
\[
 K_{H,2-H,b},\qquad b\in\{2+H,4-H,6-H,\ldots\}.
\]
For \(H>1/2\) it is a convex mixture of
\[
 K_{H,2-H,2+H,b},\qquad b\in\{4-H,6-H,\ldots\}.
\]
For \(H=1/2\) it equals \(K_{1/2,3/2,5/2}\).

To prove this, let \(m=3\) or \(4\), let \(a_1,\ldots,a_{m-1}\) be the fixed rates, and write (1) after normalization as \(\sum c_r E_r\). The odd derivatives at zero through order \(2m-3\) vanish by evenness and the term \(|s-t|^{p+4}\) in \(C\). Termwise differentiation is valid since the tail is \(O(k^{-p-5})\) and \(2m-3<p+4\). Thus \(\sum c_r r^{2j+1}=0\) for \(0\le j\le m-2\).
In the Fourier transform with variable \(z=\omega^2\), collect each term \(2bc_b/(z+b^2)\) for a variable rate \(b\) into
\[
 \frac{2bc_b\prod_i(a_i^2-b^2)}{(z+b^2)\prod_i(z+a_i^2)}.
\]
The numerator is positive by the sign pattern above. This rational function has the desired residue at \(-b^2\), and the coefficients at the fixed rates are absolutely summable over \(b\) because they are \(O(|c_b|b^{2m-3})\). Each rational function decays as \(O(z^{-m})\), imposing the same vanishing moments on its partial fractions. After summing, the fixed-rate coefficients agree with the original ones by the Vandermonde system for \(a_i^2\). Inverting gives a positive combination of the convolutions. Evaluation at zero normalizes it to a convex mixture.

### Ordering the convolutions

If the ratio of two positive even functions \(f/g\) increases on \([0,\infty)\), convolution with \(E_a\) preserves this order. Indeed on the half-line its kernel is
\(2e^{-a\max(t,u)}\cosh(a\min(t,u))\). For \(t_2>t_1\) the ratio of the corresponding rows increases with \(u\), as seen on the three intervals cut by \(t_1,t_2\). The convolved ratio is an average of \(f/g\) under the row weighted by \(g\), so increases by the covariance inequality for two increasing functions. Normalization at zero then gives pointwise order. In particular **increasing any rate decreases the normalized convolution**. Sending one rate to infinity removes that factor by the approximate identity limit. Also \(K_{ca_1,\dots,ca_m}(t)=K_{a_1,\dots,a_m}(ct)\).

For a fixed mean rate \(a\), increasing the spread \(x\in[0,a)\) of a pair increases the normalized convolution, even in the presence of other factors. Indeed
\[
 K_{a-x,a+x}(t)=e^{-at}\Big(\cosh(xt)+a\sinh(xt)/x\Big).
\]
The parenthesis has power series coefficients \(x^{2j}/(2j)!\) and \(a x^{2j}/(2j+1)!\) for degrees \(2j,2j+1\). Increasing \(x\) makes the coefficient ratios nondecreasing in the degree, hence the ratio of series increases in \(t\) by cross-multiplication of the derivatives. Use continuity at \(x=0\), then convolve with the remaining factors.

For integers \(n\ge0\), \(D_n=K_{1/2,3/2,\ldots,n+1/2}\). Indeed the Lamperti Brownian correlation is \(E_{1/2}\), and each additional integration convolves the stationary process with the one-sided exponential of rate \(n+1/2\), up to a constant. The correlation is convolved with its autocorrelation, proportional to \(E_{n+1/2}\).

Combining these facts gives the required upper comparisons on the covariance.
* For \(H\le1/2\), \(R_H\le K_{H,2-H,2+H}\le D_2(2Ht)\le\operatorname{sech}(Ht)\), since \(2-H\ge3H\) and \(2+H\ge5H\).
* For \(H>1/2\), \(R_H\le K_{H,2-H,2+H,4-H}\le D_3(t)\le\operatorname{sech}(t/2)\). The two pairs have means 1 and 3 with common spread \(1-H\le1/2\).
* Conversely, for \(H\ge1/2\), removing the last factor if present gives \(R_H\ge K_{H,2-H,2+H}\ge D_2(2Ht)\).

For every \(H\), \(R_H\ge K_{H,2-H}\ge E_H\). The OU correlation \(E_H\) has exponent \(H\) by Brownian time change and the reflection principle. There is a second useful lower comparison. Set \(K=K_{H,2-H}\), \(h=-K'/K\), \(v=H(2-H)\). On \(t>0\), \(K''+2K'+vK=0\) and \(0\le h\le H\) by the explicit pair formula. Hence \((1/K)''/(1/K)=h'+h^2=v-2h+2h^2\le v\), with initial data \((1,0)\). This gives \(R_H\ge\operatorname{sech}(\sqrt v\, t)\).

The rate exists by nonnegative correlations and subadditivity of minus the log survival probability. The OU comparison gives positivity of the probability on every compact interval. Slepian's inequality now yields all stated bounds.

### Endpoints and continuity

Use [Aurzada and Kilian, Lemma 1(a)](https://arxiv.org/pdf/2007.01254#page=6). The strict and weak signs agree on compact intervals by conditioning on the starting Gaussian variable, whose regression coefficient is continuous and everywhere positive. The same argument applies to the limits.

As \(H\downarrow0\), the rescaled correlation \(R_H(t/H)\) lies between \(E_1(t)\) and \(K_{1,(2-H)/H,(2+H)/H}(t)\). The latter tends to \(E_1\) by the approximate identity. The uniform upper envelope \(\operatorname{sech}(t)\) ensures the summable tail test, and \(1-R_H(t/H)\le t\) ensures the local condition. The limit is OU with rate one. The lemma gives \(\theta(H)/H\to1\), including the joint limit of normalized log survival if \(HL\to\infty\).

As \(H\uparrow1\), both numerator and denominator of the normalized correlation vanish simply at \(p=2\) for fixed lag, with denominator derivative \((11-32\log 2)/360\ne0\). The pointwise limit is the ratio of the \(p\)-derivatives of \(e^{(p/2+2)t} C(1,e^{-t})\) and \(V\) at two. Positivity follows already from the lower comparison. The bounds \(E_1(t)\le R_H(t)\le\operatorname{sech}(t/2)\) for \(H\ge1/2\) ensure a continuous Gaussian version of the limit by the fourth-moment criterion, uniform local regularity and summable tails. The same lemma gives convergence of the rates. For interior continuity use the identical argument on compact parameter intervals with the corresponding uniform exponential envelope.
