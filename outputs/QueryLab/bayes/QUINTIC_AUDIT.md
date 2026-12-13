# Independent review of the geometric quintic

**Verdict.** Taking [SLOPE](SLOPE.md) as given, I found no error in the spline certificate or the tabulated truncations in [QUINTIC](QUINTIC.md). The deterministic sharp inequality, extremal function and signed differentiation operator were covered by Arestov in 1972. The next section derives a separate consequence for the periodic statistical problem. Its priority is open.

## A second term for the circle

For the unit circle, eigenvalues \((1+4\pi^2j^2)^{-3}\), independent unit observation noise and a fixed slope target, let \(V_n\) be the minimum posterior variance. Use the full extremal function \(G\), \(J_*=J_a\), \(C=C_{5/2}\), and \(E_j=\|G^{(j)}\|_2^2\) from QUINTIC. Then
\[
 V_n=Cn^{-3/5}-\frac{3E_2}{J_*^2}n^{-1}+O(n^{-7/5}).
\]
Numerically \(C=0.396668990214700873\ldots\), \(E_2=0.91322842448101196\ldots\), \(J_*=2.04979415071243827\ldots\), and \(3E_2/J_*^2=0.652048914553641410\ldots\). These are numerical digits. The shorter interval in QUINTIC for \(C\) was also verified by its interval script. For the derivative energies one can use
\[
 E_j=2a^{1-2j}\left(\int_0^1 |Q^{(j)}|^2+
 \frac{\ell^{1-2j}}{1-r^{1-2j}}\int_0^1 |P^{(j)}|^2\right),\qquad j=1,2,3.
\]

**Lower bound.** Put \(h=n^{-1/5}\), \(I_h=[-1/(2h),1/(2h)]\). For a smooth cutoff \(0\le\chi\le1\) supported inside \((-1/2,1/2)\) and equal to one near zero, take \(g_h(t)=\chi(ht)G(t)\). Use the periodization of \(g_h(x/h)\) in SLOPE's lower bound. It is in \(H^3\), which suffices by Fourier Cauchy–Schwarz or smooth approximation. The bound, valid for every list of sites, is
\[
 \frac{V_n}{h^3}\ge
 \frac{G'(0)^2}{1+\|g_h'''\|_2^2+3h^2\|g_h''\|_2^2+
 3h^4\|g_h'\|_2^2+h^6\|g_h\|_2^2}.
\]
Geometric spacing gives \(|G^{(j)}(t)|=O((1+|t|)^{-j})\) through order three. Hence \(\|g_h^{(j)}\|_2^2=E_j+O(h^{2j-1})\) for \(1\le j\le3\), and \(\|g_h\|_2^2=O(h^{-1})\). Expand the denominator using \(J_*G'(0)=1+E_3\) to obtain \(C-3h^2E_2/J_*^2+O(h^4)\).

**Truncation.** Write the optimal odd measure as \(\mu=\sum_{j\ge0}c_j(\delta_{t_j}-\delta_{-t_j})\) with \(t_j=ax_j\). Keep the first \(k\) pairs, with \(k\) maximal such that \(ht_{k-1}<1/2\). This implies \(r^k\asymp1/h\) and \(k=O(\log(1/h))\). Keep their full scale, without redilating the knots. Multiply the retained coefficients by \((2\sum_{j<k}t_j c_j)^{-1}=1+O(h^4)\), producing \(\mu_k\). Indeed \(t_j\asymp r^j\), \(|c_j|\asymp r^{-5j}\), and \(2\sum_jt_jc_j=1\) by the certificate tested against cutoff linear functions. Put \(M=\|\mu\|_{\rm TV}=1/J_*\), \(M_k=\|\mu_k\|_{\rm TV}\), so \(M_k-M=O(h^4)\).

Let \(H_k(t)=\tfrac12\sum_{j<k}c_{j,k}(t_j-|t|)_+^2\), using the corrected coefficients. Then \(H_k'''=D-\mu_k\) and \(H_k\) is supported inside \(I_h\). The full sum \(H\) equals \(-G'''/J_*\) since both have third derivative \(D-\mu\) and decay to zero. The missing tail costs \(O(\sum_{j\ge k}|c_j|t_j^2)=O(h^3)\) uniformly. The normalization costs \(O(h^4)\). Thus
\[
 \|H_k-H\|_\infty=O(h^3),\qquad \|H_k-H\|_2^2=O(h^5)
\]
by integrating on \(I_h\) and using \(H=O(|t|^{-3})\) outside it. The signs match the contacts of \(G\). Pairing \(H_k'''-H'''=\mu-\mu_k\) with \(G\) gives \(J_*\langle H_k-H,H\rangle=M-M_k\), justified by the same cutoffs as in QUINTIC. Consequently
\[
 M_k^2+\|H_k\|_2^2-C=(M_k-M)^2+\|H_k-H\|_2^2=O(h^5).
\]
The same argument gives \(O(r^{-5k})\) excess for ordinary \(k\)-pair truncations, including those which are subsequently optimized in scale.

**Sampling and periodic correction.** Use \(2k\) sites at \(\pm ht_j\) with per-site mass \(p_i=|c_{i,k}|/M_k\), where here \(i\) ranges over both signs. Allocate \(1+\lfloor(n-2k)p_i\rfloor\) observations and distribute the remainder. The scaled noise is at most \(M_k^2 n/(n-2k)=M_k^2+O(h^5\log(1/h))\). The SLOPE prior term divided by \(h^3\) is exactly
\[
 h\sum_{m\ne0}(1+h^2/\xi_m^2)^{-3}|\widehat H_k(\xi_m)|^2,\qquad \xi_m=2\pi mh.
\]
The omitted mode has zero original amplitude. Set \(K=-G''/J_*\), \(L=-G'/J_*\), and \(\overline H_k=h\int_{I_h}H_k\). Since \(\int_{\mathbb R} H=0\), the uniform approximation and the integrable tail give \(\overline H_k=O(h^3)\). On \(I_h\) take periodic primitives
\[
 K_k(t)=\int_0^t(H_k(s)-\overline H_k)\,ds,\qquad
 L_k(t)=L(0)+\int_0^tK_k(s)\,ds.
\]
The first is odd with equal endpoint values, so the second is periodic too. As \(K(0)=0\), the uniform errors on \(I_h\) are \(O(h^2)\) for \(K_k\) and \(O(h)\) for \(L_k\). Thus \(\int_{I_h}|K_k|^2=E_2/J_*^2+O(h^2)\) by \(K\in L^1\), the bound on its squared tail, and the length of \(I_h\). Also \(\int_{I_h}|L_k|^2=O(1)\) by \(L\in L^2\).

For \(x\ge0\), \((1+x)^{-3}\le1-3x+6x^2\). Parseval on \(I_h\) therefore bounds the scaled prior term by
\[
 \|H_k\|_2^2-3h^2\int_{I_h}|K_k|^2+6h^4\int_{I_h}|L_k|^2.
\]
The omitted zero mode can only enlarge the bound when inserted into the positive terms, and \(K_k\) has zero mean. Combining this with noise and truncation proves the matching upper bound. This construction is mathematical and uses growing precision as \(n\) increases.

**Numerical check.** I separately evaluated the explicit estimator's MSE at 75 decimal digits using the periodization of \(e^{-|x|}(3+3|x|+x^2)/16\), its derivative and its second derivative. For \(h=10^{-3},10^{-4},10^{-5}\), the retained pair counts were \(6,9,11\), and \((C-\mathrm{MSE}/h^3)/h^2\) was \(0.651999878,0.652048884,0.652048912\), respectively. For \(h=10^{-2}\) it was only \(0.378970849\). These are numerical checks of an upper bound at large theoretical observation counts. They do not measure practical gains or give the exact finite-\(n\) optimal design.

## Prior art and independent reconstruction

[V. V. Arestov, Acta Sci. Math. (Szeged) 33 (1972), 243–267](https://acta.bibl.u-szeged.hu/14362/1/math_033_fasc_003_004_243-267.pdf#page=10), equations (27)–(38), (49)–(53), (62) and [Theorem 5, pp. 260–261](https://acta.bibl.u-szeged.hu/14362/1/math_033_fasc_003_004_243-267.pdf#page=18), treats the whole-line problem with \(n=3,k=1,q=r=\infty,1<p<\infty\) in his notation. See also the classification in [Arestov and Akopyan (2020), §2.3](https://journal.imm.uran.ru/sites/default/files/content/26_4/TrIMMUrORAN_2020_4_p7_L.pdf#page=6). [Gabushin (1968)](https://www.mathnet.ru/eng/mzm6764) treats second derivatives with a bound in the uniform norm. [Taikov (1968)](https://www.mathnet.ru/eng/mzm6765) uses an \(L^2\) input norm. The direct overlap is Arestov.

At \(p=2\), his base polynomial and scalar equation reduce to
\[
 \varphi(t)=t^2-\frac{2\alpha^4t}{1+\alpha^4}+
 \frac{\alpha^3(\alpha^4-1)}{(1+\alpha^3)(1+\alpha^4)},\qquad
 \int_0^1(t-(1+\alpha^2)^{-1})\varphi(t)\,dt
 =\frac{(\alpha^2-1)(\alpha^2+\alpha+1)(\alpha^4-2\alpha^3-2\alpha+1)}
 {12(1+\alpha^2)(1+\alpha^4)(\alpha^2-\alpha+1)}.
\]
The root above one is exactly \(r\) of QUINTIC. Arestov's successive third derivatives are copies of \(\varphi\) with widths \(r^j\) and factors \((-1)^j r^{-3j}\). At the first positive contact take local coordinate \(t=0\) and set
\[
 e=-\frac{\int_0^1\varphi(t)\,dt}{1+r^{-2}},\quad
 A=-\tfrac14\left(e+\int_0^1(1-t)^2\varphi(t)\,dt\right).
\]
The opening piece, before that contact, is
\[
 v_b(t)=A+et^2/2+\tfrac12\int_0^t(t-s)^2(\varphi(s)+bs^2)\,ds.
\]
Solving \(v_b(c)=v_b''(c)=0\) at 75 digits gave \(c=-0.26535100556783386404\ldots\) and \(b=-79.27052573491380428\ldots\). The coordinate and amplitude conversion is \(\ell=-1/c,\ Q(x)=v_b(c(1-x))/A\), with \(P(t)=v_0(t)/A\) for \(0\le t\le1\). The signed positive-side weights before first-moment normalization are proportional to
\[
 -b,\qquad (-1)^j(1+r^{-5})r^{-5(j-1)}\quad (j\ge1).
\]
These follow by taking jumps of the second derivative of the piecewise quadratic in (31), (49), (62). The searchable PDF extraction is inconsistent about some superscripts and derivative orders. I could read the extracted text but the scan did not render through the available viewer. I derived the factors directly from the pieces, without relying on the extracted expanded operator.

The full energy in Arestov's coordinates is
\[
 E=2\left[\int_c^0(\varphi(t)+bt^2)^2dt+\frac{\int_0^1\varphi(t)^2dt}{1-r^{-5}}\right].
\]
Consequently the sharp multiplicative constant for \(\|f'\|_\infty\le K\|f\|_\infty^{3/5}\|f'''\|_2^{2/5}\) is \(K=v_b'(c)/(A^{3/5}E^{1/5})=0.881772909425054017\ldots\). Optimizing the dilation converts to \(C=K^2(3/5)^{3/5}(2/5)^{2/5}\), reproducing the value above. There is strong direct evidence for the prior deterministic solution. This search does not resolve priority for the circle limit, design necessity, its second-order correction or the particular algebraic simplification.

## Signs and implementation checks

* Odd reflection preserves the fifth derivative at zero and reverses the fourth. Thus the singular term is \(+J_*\delta'_0\) in \(G^{(6)}\), and \(D=-\delta'_0\). The identity \(\int G'''g'''=J_*g'(0)-\int g\,d\lambda\) has the stated sign. The slope jump of the even positive-side ramp sum is \(-2\sum c_i t_i=-1\), so its third derivative is indeed \(D-\mu\).
* I ran both Python scripts in the project environment. The residual energy interval containing zero in the check script is a consistency check. The analytic identity follows from the cutoff argument. Positive propagation of the first-moment normalization for finite truncations also follows from the alternating series after the first contact. Consecutive tail terms \(t_j|c_j|\) decrease geometrically and \(t_1|c_1|<t_0c_0\).
* As a separate computation for the finite stencils, the Green kernel of \(-\partial^6\) is \(-|x|^5/240\). Pairing it with \(D-\mu\) twice, with both signs included and the three moments exact, gives \(B=-\sum_{ij}c_ic_j|t_i-t_j|^5/240-\sum_i c_i\,\mathrm{sgn}(t_i)t_i^4/24\). Using the independently recovered \(b,c,r\), this gives optimized one- to four-pair coefficients \(0.448189065388571,\ 0.400820193585323,\ 0.396766429690015,\ 0.396670795640730\). Both two-pair locations, coefficients and allocation fractions agree at the displayed precision.
* The [implementation](quintic.py) is suitable for the stated few-pair approximations. An adversarially large call with 171 pairs overflowed the fifth powers in double precision. This has no effect on the tabulated results. The analytic growing-\(k\) construction above uses full-scale knots and exact normalization. It cannot be verified at arbitrary \(n\) by fixed-precision site placement.
