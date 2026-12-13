# Inverse curvature at an interior global maximum of a Neumann field

**Claim.** For each fixed \(2<\nu<3\), let \(f\) be the continuous centered Gaussian field on \([0,1]\) with covariance operator \((I-\Delta_N)^{-\nu-1/2}\), with \(-\Delta_N\) positive. For any measurable choice \(X\) of a global maximizer there is an \(\varepsilon=\varepsilon(\nu)>0\) such that
\[
\mathbb E\big[{\bf1}_{\{0<X<1\}} |f''(X)|^{-1-\varepsilon}\big]<\infty.
\]
The same holds for the expected sum over all interior global maximizers. No uniformity in \(\nu\) is asserted.

The key is that, given a critical point close to the left endpoint, beating the values at a geometric sequence of larger distances has probability at most a positive power of the distance to the endpoint. We prove this using only Gaussian covariance estimates. Reflection handles the other endpoint.

## 1. Spectral bounds

Write \(\alpha=\nu-2\in(0,1)\), \(k_n=\pi n\) and
\(w_n=2 k_n^4(1+k_n^2)^{-\nu-1/2}\asymp n^{-1-2\alpha}\).
With independent standard normals \(Z_n\), a version of the field is
\[
 f(t)=Z_0+\sum_{n\ge1}\sqrt{w_n}\,k_n^{-2} Z_n\cos(k_n t).
\]
Constants below may depend on \(\nu\). For \(0<u\le1\), splitting at \(n=1/u\) gives
\[
 \sum_n w_n\min\{(k_n u)^2,1\}\lesssim u^{2\alpha}. \tag{1}
\]
The mean-square second derivative \(H_t=-\sum_n\sqrt{w_n}Z_n\cos(k_n t)\) has increment variance \(O(|t-s|^{2\alpha})\) by (1). Gaussian moments of order \(p>1/\alpha\) give a continuous version by Kolmogorov's criterion. Integrating this version twice with initial data \(f(0),f'(0)=0\) recovers the displayed field in mean square at each point, hence yields \(C^2\) sample paths.

Put \(B=H_0\), \(D_x=f'(x)/x\) for \(x>0\), and \(\operatorname{sinc}z=\sin(z)/z\) with its value at zero supplied by continuity. We have
\[
 D_x=-\sum_n\sqrt{w_n}Z_n\operatorname{sinc}(k_n x),\qquad
 \|D_x-B\|_2\lesssim x^\alpha,\quad \|D_x\|_2\asymp1\quad (x\downarrow0).
\]
Here \(\|\cdot\|_2\) is the probability-space \(L^2\) norm. Both \(1-\operatorname{sinc}z\) and \(\operatorname{sinc}z-\cos z\) are bounded in absolute value by \(C\min(z^2,1)\). The latter is bounded away from zero for \(1\le z\le2\), since \(\sin z-z\cos z\) is strictly increasing there and positive. Using (1) and \(\sum_{1\le k_n x\le 2}w_n\asymp x^{2\alpha}\) for small \(x\) gives
\[
 \|H_x-D_x\|_2^2\asymp x^{2\alpha},\qquad
 |\mathbb E[(H_x-D_x)D_x]|\lesssim x^{2\alpha}.
\]
Subtracting the squared projection onto \(D_x\), of order \(O(x^{4\alpha})\), proves
\[
 p_{f'(x)}(0)\asymp x^{-1},\qquad
 \sigma_x^2:=\operatorname{Var}(H_x\mid f'(x))\asymp x^{2\alpha}. \tag{2}
\]
Both the derivative variance and \(\sigma_x^2\) are continuous and strictly positive throughout the open interval. Indeed the first two nonconstant modes have linearly independent coefficient pairs for \(f'(x),H_x\), since \(2\sin(\pi x)\cos(2\pi x)-\sin(2\pi x)\cos(\pi x)=-2\sin^3(\pi x)\ne0\).

## 2. Conditional probability of beating larger scales

Let
\[
 V_t=t^{-\nu}\big(f(t)-f(0)-t^2B/2\big)
     =t^{-\alpha}\sum_n\sqrt{w_n}Z_n b(k_n t),\qquad
 b(z)=\tfrac12-(1-\cos z)/z^2 .
\]
The function \(b\) is bounded by \(C\min(z^2,1)\) and strictly positive on \([1,2]\). Thus \(\|V_t\|_2\asymp1\) for all sufficiently small \(t\). For \(0<s\le t\), bounding the factor \(b(k_n t)\) by a constant and applying (1) to the other factor gives
\[
 |\mathbb E[V_sV_t]|\lesssim(s/t)^\alpha,\qquad
 |\mathbb E[V_tD_x]|\lesssim t^\alpha. \tag{3}
\]
In the second estimate we used \(|\operatorname{sinc}|\le1\).

Write \(P_x^\perp\) for the orthogonal projection off the span of \(D_x\) in the Gaussian linear space. Given \(D_x=0\), the joint law of the normalized contrasts \(t^{-\nu}(f(t)-f(x))\) equals the unconditional law of
\[
 W_{t,x}=P_x^\perp\left(V_t-(x/t)^\nu V_x
                 +\frac{t^2-x^2}{2t^\nu}(B-D_x)\right).
\]
This follows by subtracting a multiple of the conditioned variable before Gaussian regression. By (3) and the bound on \(B-D_x\),
\[
 \|W_{t,x}-V_t\|_2\lesssim t^\alpha+(x/t)^\alpha
 \lesssim x^{\alpha/4}\qquad(x^{3/4}\le t\le x^{1/4}). \tag{4}
\]
Choose a fixed \(A>1\) and \(t_j=x^{3/4}A^j\) for \(j=0,\ldots,N-1\), where
\[
 N=1+\left\lfloor \frac{\log(1/x)}{2\log A}\right\rfloor .
\]
These distances satisfy (4). Normalize each \(W_{t_j,x}\) by its own standard deviation, bounded above and below by positive constants for small \(x\). Equations (3)–(4) bound the absolute off-diagonal correlation of entries \(i,j\) by
\[
 C A^{-\alpha|i-j|}+C x^{\alpha/4}.
\]
Choose \(A\) large enough that \(2C/(A^\alpha-1)<1/8\), then \(x_0\) small enough that \(CN x^{\alpha/4}<1/8\) for \(0<x<x_0\). The correlation matrix has eigenvalues in \([3/4,5/4]\) by the row-sum bound. Its density is therefore bounded above by \((5/3)^{N/2}\) times the density of \(N\) independent \(N(0,5/4)\) variables, by bounding the determinant from below and the inverse quadratic form from below. Integrating over the negative orthant yields
\[
 \Pr\!\left(f(t_j)\le f(x)\ \forall j\mid f'(x)=0\right)
 \le q^N\le x^\beta,\qquad
 q=\tfrac12\sqrt{5/3}<1,\quad
 \beta=\frac{\log(1/q)}{2\log A}>0. \tag{5}
\]
The use of scales strictly between \(x\) and 1 makes the total projection error in the row sums vanish even as \(N\) grows.

## 3. Counting global maximizers

Here is a direct justification of the required one-sided Rice bound. Almost surely all interior zeros of \(f'\) are simple. To see this, on any compact interval in \((0,1)\) the densities of \(f'\) are uniformly bounded. If \(f'=H=0\) somewhere and the oscillation of \(H\) on distances at most \(h\) is at most \(\eta\), some mesh point at distance at most \(h\) has \(|f'|\le\eta h\). A union bound over a mesh gives probability \(O(\eta)\), plus the probability of larger oscillation. Send \(h\downarrow0\) and then \(\eta\downarrow0\), and exhaust the open interval by compacts.

Fix \(0<a<b<1\) and write \(M=\max f\). For \(0<\varepsilon<1/2\), define
\[
 I_h=\frac1{2h}\int_a^b {\bf1}_{\{|f'(x)|<h\}}
      |H_x|^{-\varepsilon}{\bf1}_{\{M-f(x)\le h\}}\,dx.
\]
Each interior global maximum in \((a,b)\) contributes \(|H_x|^{-1-\varepsilon}\) to the lower limit as \(h\downarrow0\). Indeed, locally change variables from position to \(u=f'\) at the simple zero. The height deficit is \(O(u^2)\) there, so the height indicator is one throughout \(|u|<h\) for sufficiently small \(h\). The Jacobian supplies \(1/|H|\). Disjoint neighborhoods of any finite set of maxima suffice for the sum bound. Fatou's lemma gives the expected sum at most \(\liminf_{h\downarrow0}\mathbb E I_h\).

For \(x<x_0\), replace the height indicator by the weaker finite event \(E_{x,h}=\{f(t_j)-f(x)\le h\ \forall j\}\). Near the right endpoint use its reflection, since the law is invariant under \(t\mapsto1-t\). In the remaining middle interval take the sure event. Given \(f'(x)=u\), conditional Cauchy–Schwarz gives
\[
 \mathbb E[|H_x|^{-\varepsilon}{\bf1}_{E_{x,h}}\mid f'(x)=u]
 \le C_\varepsilon \sigma_x^{-\varepsilon}
       \Pr(E_{x,h}\mid f'(x)=u)^{1/2}.
\]
The Gaussian negative moment bound is uniform in the conditional mean, by scaling to unit variance and bounding the density on \([-1,1]\), since \(2\varepsilon<1\). For each fixed \(x\), the conditional probability converges as \((u,h)\to(0,0)\) to its value at \((0,0)\) by Gaussian regression and nonzero conditional variances of the contrasts. Average the upper bound against \(p_{f'(x)}(u)\,du/(2h)\) over \(|u|<h\), then use dominated convergence on \([a,b]\), where the density and \(\sigma_x^{-\varepsilon}\) are uniformly bounded. The expected sum is at most
\[
 C_\varepsilon\int_a^b p_{f'(x)}(0)\sigma_x^{-\varepsilon}
                 \Pr(E_{x,0}\mid f'(x)=0)^{1/2}\,dx .
\]
By (2) and (5) the integrand is \(O(x^{-1-\alpha\varepsilon+\beta/2})\) at zero, and the reflected bound holds at one. Choose
\[
 0<\varepsilon<\min\{1/2,\ \beta/(2\alpha)\}.
\]
The integral remains bounded as the compact intervals exhaust \((0,1)\). Monotone convergence proves the claim. In fact the expected sum restricted to maximizers within distance \(d\) of either endpoint is \(O(d^{\beta/2-\alpha\varepsilon})\) for small \(d\).
