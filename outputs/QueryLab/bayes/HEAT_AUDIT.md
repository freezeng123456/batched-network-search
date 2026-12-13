# Independent audit of the sharp local gradient bound

I checked [HEAT](HEAT.md), [GRADIENT](GRADIENT.md) and their use through §3 of [LIMIT](LIMIT.md). I found no material obstruction under the fixed-manifold assumptions. I did not assess later sections. My first qualification concerns the quantifier on the attainable side.

## Scope of uniformity

* LIMIT §3's “any transcript” upper bound requires the good geometry event in §2. For example, on a cloud entirely in a ball of radius \(T^{-2}\), the full-rank or approximation checks can fail. Even if they pass a rank check alone, a smooth test with unit directional derivative at the center, linear in the chart and zero at the center, has bounded RKHS norm and total squared reading cost \(O(T^{-3})\). The posterior gradient variance in that direction is then bounded below by a constant. The event has positive probability for any finite \(T\) and vanishing probability in the regime studied. Restrict the deterministic upper bound to the good event, then take probability over the cloud. The general precision bound needs no such restriction.
* In §3 discard the event that \(X\) is **outside** the selected chart. Its expected posterior mass equals its probability. Likewise “given any transcript” for consistency means convergence in joint probability for every adaptive policy sequence.
* Fixed accuracy permits a fixed stencil with bounded radius, variation, inverse minor and positive minimum allocation. Those bounds may depend on accuracy. No rate uniform over all stencils or arbitrary vanishing errors at a given finite horizon follows. The order of limits in LIMIT is sufficient.

## Spectral normalization and actual derivatives

[Kim, Sanz-Alonso and Yang (2.10)](https://arxiv.org/pdf/2210.10962#page=7) gives covariance eigenvalues \(\kappa^{2\nu}(\kappa^2+\lambda_j)^{-s}\), \(s=m/2+\nu\), in the positive Laplacian convention. At \(\kappa=1\) and volume one this agrees exactly. HEAT's optional general \(\kappa\) has the scalar amplitude removed. A change to normalized volume at geometric volume \(V\) multiplies the point covariance by \(V\) and divides the squared RKHS norm by \(V\).

[Ludewig, Theorem 1.1, (1.2)–(1.3)](https://arxiv.org/pdf/1607.05152#page=2) bounds mixed derivatives of the heat kernel **ratio** away from the cut locus. Order zero, no time derivatives, suffices. Covariant bounds convert to chart partial derivatives using the uniform smooth bounds. Writing \(z=(v-w)/\sqrt t\), the scaled derivatives \(\sqrt t\,\partial\) of the quadratic form coefficients and amplitude of positive order \(j\) cost \(O((h\sqrt t)^j)\). Their zeroth order errors are \(O(\delta+h+h^2 t)\). For \(t\le1\) polynomial factors in z absorb into the Gaussian and for \(1\le t\le h^{-2}\) z is bounded. This proves the mixed derivative estimates used, including order \((3,3)\).

For the energy, \((h^2 A)^q\) is local for integer \(q>s\). The \(q\)-fold integration supplies \(t^q\) before the singular \(t^{-s-1}\) integration. The same positive finite scalar integral divides both energy formulas, including for integer \(s\). The exact prefactor \(h^{-m}h^{2s}=h^{2\nu}\) and Plancherel measure \(d\xi/(2\pi)^m\) agree with the flat lattice of spacing \(2\pi h\).

For the prior error, the two **physical** derivative factors give \(h^{-2}\), the rescaled heat integral gives \(h^{2s-m}\) and \(b^{-2}\) cancels their product. Evaluations carry no Jacobians. Differentiating in both variables through first order near time zero costs \(t^{\nu-2}\) after weighting. Exact reproduction through degree two permits two third-order remainders at large times. The remaining error integrates as
\[
 \int_1^{h^{-2}}(\delta+h\sqrt t)t^{\nu-4}\,dt
 +O(h^{6-2\nu}),
\]
giving the stated transition at \(5/2\). A shift \(o(h)\) alone would fail for arbitrary uncorrected weights. Correcting the moments at the actual offsets preserves the integrable low-frequency cubic bound. Shifted targets require recentering in the same projected coordinates. With \(g=(E^\top P_T E)^{-1}\) the intrinsic conversion multiplies the full residual by \(g^{-1/2}\). Comparing an intrinsic derivative with unconverted values would introduce a bias of order the metric error.

For a direct Hessian check, the heat increment estimate in HEAT yields \(\|D^2 f(z)-D^2 f(0)\|_2\lesssim |z|^{\nu-2}\) in each admissible chart. Taylor's formula with this modulus gives \(O(h^\nu)\) in \(L^2\) for the remainder at every fixed scaled node. Applying bounded interpolation coefficients times \(h^{-2}\) gives \(O(h^{\nu-2})\), as does the averaged noise. This avoids invoking an exact equivalence constant for a Sobolev norm. The Hessian is the ordinary coordinate Hessian at the pilot. At a stationary point the connection term vanishes.

## Duality and the finite-accuracy implication

The real Hahn–Banach extension gives the full tempered residual on every compact test. The transform is \(|\xi|^s v\), excluding an invisible point distribution at zero. The finite approximation works because the cutoff operator corrects moments through degree two. Its low-frequency bound integrates against \(r^{5-2\nu}dr\), its high-frequency bound follows by weighted convolution, and the conjugate rescaling cancels \(R^{\pm\nu}\). Dense annulus-supported transforms justify norm convergence even without moments of the original measure. The extra unisolvent nodes with third-difference weights have arbitrarily small fixed cost, so full rank costs no loss in the infimum.

The signed-permutation average preserves divergence \(md\) and yields derivative \(dI\). Dilation by \(p^{-1/(2\nu)}\) therefore gives the coefficient \(m^2/(mC)=m/C\) on \(p^{1-1/\nu}\) in the trace precision bound. At \(p=0\) take a positive fixed upper bound and then decrease it. This order is important because test supports grow under dilation. Optimizing the allocation at a fixed stencil gives \(n\sum_k |c_k|^2/n_k\to(\sum_k|c_k|)^2\).

If there are n stencil readings, \(O(n)\) total readings and at most \((1+o(1))n\) outside the shrinking inner ball, the eigenvalues \(\ell_i\) of \(S/b_n^2\) satisfy
\[
 \sum_i\frac{(\ell_i-C)^2}{\ell_i}
 =\sum_i\ell_i+C^2\sum_i\ell_i^{-1}-2mC
 \le\eta+o(1).
\]
In particular the Frobenius distance from \(CI\) is at most \(\sqrt{(mC+\eta)\eta}+o(1)\). For \(D_0 T\) arbitrary extra observations only comparability follows. These are kernel statements. For an adaptive target the unconditional error of a linear estimator still needs its own selection argument.

## Independent constant check

Take \(m=2,\nu=5/2\), using a centered pair at \(\pm \rho h e_i\) with vector coefficients \(\pm e_i/(2\rho)\) in each coordinate. At \(\rho=1\), direct integration over the transverse frequency gives the limiting prior variance per coordinate
\[
 \frac{8}{15\pi^2}\int_0^\infty\frac{(t-\sin t)^2}{t^6}\,dt
 =\frac1{75\pi}.
\]
Indeed \(t-\sin t=t^2\int_0^1(1-u)\sin(ut)\,du\). The sine product integral with weight \(t^{-2}\) equals \((\pi/2)\min(u,v)\), giving \(\pi/40\) for the displayed integral before its prefactor.

Independently, the Euclidean unit-shift kernel is \(k(r)=(1+r+r^2/3)e^{-r}/(10\pi)\), obtained by the heat integral. The physical residual variance equals
\[
 -k''(0)+2k'(h)/h+\{k(0)-k(2h)\}/(2h^2)
 = h^3/(75\pi)+O(h^4).
\]
Smooth periodized image terms contribute \(O(h^4)\) by the two cancellations. Evaluating the Euclidean expression at \(h=10^{-6}\) with 48-digit arithmetic gives \(0.0042441274\) after division by \(h^3\), versus \(0.0042441318\) in the limit. Scaling by \(\rho\) and adding equal-allocation noise gives
\[
 C\le \inf_{\rho>0}\left\{\frac2{\rho^2}+\frac{\rho^3}{75\pi}\right\}
 =\frac{10}{3}(100\pi)^{-2/5}\simeq0.3342095 .
\]
This is a sanity bound only. The pair stencil alone lacks a full quadratic minor. The third-difference augmentation permits arbitrary fixed accuracy relative to this bound.
