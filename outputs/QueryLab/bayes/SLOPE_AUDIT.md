# Independent stress test of the circle slope design

I found no gap in the fixed-fraction theorem of `SLOPE.md` for fixed \(2<\nu<3\). The model needs a real Gaussian prior with covariance diagonal **in the indicated Fourier basis**, independent unit Gaussian observation errors, and sites chosen without access to the latent path or fresh noise except through past observations. A list of covariance eigenvalues alone would leave the basis and distribution unspecified. Below \(W_n\) denotes the posterior variance for a particular realized list at a specified kernel argument, \(\alpha=(\nu-1)/\nu\), \(h=n^{-1/(2\nu)}\), and \(b^2=n^{-\alpha}\). The first failure is a possible extrapolation to a vanishing local fraction. Two further deductions give a strict restriction on weights and a converse to the limiting design law.

## Checks of the main proof

* The Fourier transform of the slope functional is \(-i\xi\). Periodizing \(\phi(x/h)\) gives a factor \(h^2 h^{-2s}/n=h\) in its scaled squared prior norm. The estimator with weights \(c_i/h\) has factor \(h^{2s-2}/b^2=h\) in the scaled prior error. In both cases the mesh is \(2\pi h\), giving \(d\xi/(2\pi)\). The noise contribution is \(n\sum_i c_i^2\). For fixed distinct nodes with weights \(c_k\), integer counts differing by at most one from \(n|c_k|/\sum|c_k|\) are eventually positive after discarding zeros. Averaging within groups retains the exact moments independently of rounding.
* On real compact tests the Fourier pairing with the conjugate-symmetric Hilbert component represents a tempered distribution with transform \(|\xi|^s v\). Equality on all compact tests identifies this distribution exactly with \(D-\mu\), including frequency zero. The residual norm is strictly convex after squaring since the transform of a nonzero finite measure cannot vanish almost everywhere.
* Under compression by \(R\), the residual norm is multiplied by \(R^{-\nu}\). The three cutoff corrections match the Taylor polynomial through degree two. Near zero the corrected Fourier transform is bounded by \(C\|r\|_{\dot H^{-s}}|\xi|^3\) at unit scale. At high frequencies convolution by the smooth cutoff is bounded in inhomogeneous \(H^{-s}\), whose norm is bounded by the homogeneous one. Thus the operators are uniformly bounded. On inverse transforms of smooth functions supported in compact frequency annuli the cutoff defects, including their third absolute moments, decay faster than any power. These functions are dense by weighted Fourier approximation. This proves strong convergence and also gives the useful refinement
\[
             R^\nu d_{k,R}(r)\longrightarrow 0
\]
by the same density argument, since the scaled coefficient functionals are uniformly bounded. Compact mesh approximation with exact moment repair has squared integrable majorants with powers \(6-2s>-1\) at zero and \(-2s<-1\) at infinity. The slope residual itself has high-frequency power \(2-2s<-1\).
* For a fixed stencil with three distinct active nodes, moving sites and target by \(o(h)\) changes the columns of the averaged moment matrix by \(o(1)\). A fixed invertible minor repairs all three moments with \(o(1)\) changes uniformly. This repair matters because a nonzero quadratic defect has nonintegrable low-frequency power \(4-2s\). The bounds prove a kernel inequality simultaneously in the target. They alone give no conditioning rule for the slope at a latent, path-selected target.

## Local fractions and the first failed extrapolation

For any \(\eta\in(0,C_\nu)\) and floor \(\varepsilon\in(0,1]\) there are \(0<\delta<R\) and \(N\) such that for every list, target and \(n\ge N\),
\[
 q=\max\{\varepsilon,n^{-1}\#\{i:\delta h\le d_i\le Rh\}\}
 \quad\Longrightarrow\quad
 W_n/b^2\ge (C_\nu-\eta)q^{-\alpha},
\]
where \(d_i\) denotes circular distance to the target. Choose one near-optimal odd test (taking the odd part preserves the slope and contracts both norms). Dilate it by \(a=q^{-1/(2\nu)}\). The prior energy and squared slope acquire factors \(q\) and \(q^{1/\nu}\), respectively. Fourier sum convergence is uniform on this compact interval of dilations by uniform Schwartz tails and compact equicontinuity. Choose \(R\) to cover all supports and \(\delta\) small enough that the central site term divided by \(n\) is at most \(\delta^2\|\phi'\|_\infty^2\), arbitrarily small compared with \(q\). This proves the inequality, allowing the fraction to depend on the observed transcript. Under uniform \(o(h)\) site and target moves one may use the original count on \([\delta h/2,2Rh]\). The fixed-fraction result follows, including divergence for fraction zero.

**Counterexample to dropping the floor.** Take \(p_n\downarrow0\), \(np_n\to\infty\), \(H=(np_n)^{-1/(2\nu)}\), and split the sites equally up to rounding at \(\pm d\), \(d=Hp_n^{1/4}=o(h)\). Every fixed annulus on the scale \(h\) or \(H\) has count zero eventually. The centered secant has variance contribution \(O(1/(nd^2))\) from noise and prior error \(O(d^{2\nu-2})\) by the same Fourier power bounds with mesh \(2\pi d\). Hence
\[
       p_n^\alpha W_n/b^2=W_n/H^{2\nu-2}
       \le O(p_n^{1/2}+p_n^{(\nu-1)/2})\to0 .
\]
This respects the original divergence conclusion. A sufficient condition for the relative bound at \(p_n\) is that for each fixed \(R,L>0\),
\[
  \sum_{d_i\le RH}\min\{1,L^2(d_i/H)^2\}\le(1+o(1))np_n .
\]
Use the odd test at scale \(H\), with support in \([-R,R]\) and \(L=\|\phi'\|_\infty/\|\phi\|_\infty\), dividing the denominator by \(np_n\). This gives \(\liminf W_n/H^{2\nu-2}\ge C_\nu\).

## A strict gap for mixtures of centered secants

Write \(\mu_*\) for the unique odd minimizer and \(r=D-\mu_*\). The restriction of \(\mu_*\) to the positive half-line has **both signs**. Indeed, if it had a single sign, take an even nonnegative cutoff decreasing in radius. The coefficient bound for \(k=1\) gives
\[
       2\int_{x>0} x\chi(x/R)\,d\mu_*(x)=1+O(R^{1-\nu}).
\]
Thus the sign must be positive and monotone convergence gives first moment one on the line. For \(u>0\), set
\[
       A(u)=u-\int\sin(xu)\,d\mu_*(x)
       =2\int_{x>0}(xu-\sin(xu))\,d\mu_*(x) .
\]
This is nonnegative and at least \(c u^3\) near zero by restricting to a compact positive interval of nonzero mass. For \(\lambda_t=(\delta_t-\delta_{-t})/(2t)\) and \(r_t=D-\lambda_t\), the cross energy is
\[
 \langle r,r_t\rangle_{\dot H^{-s}}=
 \frac1\pi\int_0^\infty A(u)(u-\sin(tu)/t)u^{-1-2\nu}\,du
 \ge c' t^{2\nu-4}
\]
for large \(t\), by integrating over \([1/t,2/t]\). Consider \((1+e)\mu_*-e\lambda_t\) for \(e>0\). Its residual is \(r+e(r-r_t)\). With \(m=\|\mu_*\|_{\rm TV}\), the upper right derivative of the objective at zero is at most
\[
       2m(m+1/t)+2\|r\|^2_{\dot H^{-s}}-2\langle r,r_t\rangle_{\dot H^{-s}} .
\]
For fixed sufficiently large \(t\) this is negative, a contradiction. In particular there are at least four distinct support points. The objective infimum among odd measures nonnegative on the positive side is strictly larger. A sequence approaching the global optimum would have bounded variation and bounded residual norms. Extract a weak-star measure limit and a weak Hilbert residual limit. Testing on compact smooth functions identifies the latter with the residual of the former, so lower semicontinuity and uniqueness force the limit to equal \(\mu_*\), while oddness and the sign constraint are closed. This gap concerns estimators with restricted weights. The unrestricted posterior can choose its own signed weights.

## The limiting sampling law is also sufficient

Let \(\rho=|\mu_*|/m\). Suppose the empirical probability measures \(P_n\) of the signed scaled site offsets converge weakly to \(\rho\). Then \(W_n/b^2\to C_\nu\). Here is a proof that handles measures of unbounded support and arbitrarily slow weak convergence.

Choose three continuous compactly supported functions \(\psi_k\), \(0\le k\le2\), satisfying \(\int x^j\psi_k\,d\rho=\delta_{jk}\) for \(0\le j\le2\). Normalized bumps in sufficiently small neighborhoods of three distinct support points yield an invertible moment matrix by the Vandermonde determinant. Invert that matrix to get the functions. Replace \(\beta_{k,R}\) in the truncation by \(\gamma_{k,R}=R^k\psi_k\rho\), matching the same three scaled moments. Then
\[
       \|\beta_{k,R}-\gamma_{k,R}\|_{\dot H^{-s}}\le C R^\nu,\qquad R\ge1 .
\]
Indeed after compression by \(R\), the transform of the difference is \(O(|u|^3)\) near zero by moment cancellation and bounded scaled third absolute moments. For \(|u|\ge1\) it is \(O(1+|u|^k)\) by subtracting the exponential Taylor terms of orders less than \(k\) in the integral for \(\gamma\). The squared high-frequency power is at most \(4-2s<-1\). The refined coefficient bound above now proves that replacing the corrections costs \(o(1)\) in residual norm.

Consequently \(\chi(x/R)\mu_*+\sum_k d_{k,R}(r)\gamma_{k,R}=w_R\rho\) has exact moments, its residual tends to \(r\), and \(w_R\to d\mu_*/d\rho\) in \(L^2(\rho)\) since \(k\le2<\nu\). Its limiting squared noise cost is \(m^2\). For fixed \(R\), approximate \(w_R\) in \(L^2(\rho)\) by continuous weights on a common compact support, repairing moments by vanishing multiples of \(\psi_k\). The residual converges in norm by exact moment cancellation and vanishing variation of the compactly supported difference. Thus one fixed continuous compactly supported weight \(w\) with exact moments can approach the full optimal objective arbitrarily closely.

Finally replace \(\rho\) by \(P_n\). The moment matrix of \(\psi_k\) tends to the identity. Repair \(w\) by \(o(1)\) multiples of these functions to get \(w_n\) satisfying the moment constraints against \(P_n\). Assign estimator weights \(w_n(t_i)/(nh)\) at offsets \(t_i\). The scaled noise cost tends to \(\int w^2\,d\rho\). The transforms of \(w_nP_n\) converge uniformly on compact frequency sets by weak convergence and common bounded support. The exact moment and high-frequency power estimates apply uniformly, so the scaled prior cost tends to \(\|D-w\rho\|_{\dot H^{-s}}^2\). Let the approximation error decrease to zero. Together with necessity, this proves the equivalence and gives stability of every asymptotically optimal list under uniform \(o(h)\) displacements and replacement of \(o(n)\) sites.
