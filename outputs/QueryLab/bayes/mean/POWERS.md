# Optimizing higher moments of the best-visit loss

Use the model and symbols of [SHARP](SHARP.md) with a known flat torus, \(\alpha=\nu-2\), and \(T^\zeta\le L\le T\). The policy can target a fixed \(p\in[1,2m)\). For the upper bound suppose that for each \(1\le j<m\) with \(2j<p\),
\[
            2p\zeta(1/j-1/m)>\frac{\alpha}{2\nu}(p-2j).              \tag{1}
\]
This is vacuous when \(p\le2\), and sufficient for every \(p<2m\) if \(\zeta\ge (m-1)\alpha/(4\nu)\), by \(1-2j/p<1-j/m\). In particular it holds for \(m=2,L=T,1\le p<4\). This is a sufficient range. It does not assert a phase transition at its boundary.

For the \(2p\)-power quantization coefficient \(J_{2p,m}\) of the unit cube (defined using expected \(2p\)-th power error), put
\[
 Z_{m,p}=2\pi J_{2p,m}^{1/p}(1+2p/m)^{1+m/(2p)}.
\]
Then the proposed equivalent is
\[
 \boxed{\displaystyle
 \lim_T\inf_\pi\frac{\|D_\pi\|_p}{r^2}
    =\frac{Z_{m,p} C}{2}\,
      q_*^{-2/m}(1-\lambda q_*)^{-2a}
      \|(\det A)^{-1/m}\|_p .}                                      \tag{2}
\]
The allocation of visits is the same for these problems. The conditional quantizers have different objectives. The result at \(p=2\) controls root-mean-square loss at the same order as mean loss, for a policy designed for that objective.

## 1. Determinant moment

For every \(s<2\), \(s>0\), \(E(\det A)^{-s}<\infty\). Use the gradient change of variables from [INSURANCE](INSURANCE.md), replacing the integrand after the gradient cutoff by \(|\det D^2 f|^{1-s}\). For \(s\le1\) polynomial growth suffices. For \(1<s<2\) integrate the Hessian against a Gaussian density upper bound \(C e^{-c\|H\|^2}\). Condition by integration on all entries except the first diagonal one. The determinant is affine in that entry with slope equal to the complementary principal determinant. Its negative moment of order \(s-1<1\) after integration is bounded by a constant times that of the slope, uniformly in the root of the affine function. The exceptional set of zero slopes has Lebesgue measure zero by induction. Iteration proves the integral finite. Thus the norm in (2) exists. This is a bound at the *global maximum*, obtained without assuming it is an independent Gaussian jet.

## 2. Keeping the anisotropy of the backup region

Write \(\lambda_1\le\cdots\le\lambda_m\) for the positive eigenvalues of A. For \(j\le m\), \(E(\prod_{i\le j}\lambda_i)^{-s}<\infty\) for \(s<2\), by §1, the remaining eigenvalue product bounded by a power of the Hessian sup norm, and Hölder with slack.

In the backup construction of INSURANCE keep the enclosing rectangle in coordinates diagonalizing M, instead of replacing it with a ball. Order its side bounds \(w_i=C s_0 v/\sqrt{v+\sigma_i(H)}\) decreasingly, where \(s_0\asymp h(\log T)^P\) is the terminal scale, \(v=A_0s_0^\alpha\), \(\sigma_i\) are increasing singular values of the fitted Hessian H and \(A_0=(\log T)^2\). These are bounds **after** transforming by \(M^{1/2}\). In the winning cube,
\(v+\sigma_i(H)\ge c(v+\lambda_i)\) by (2) of INSURANCE and singular-value perturbation. This does not require identifying the winning cube.

For a rectangle with ordered side bounds \(w_i\), k centers give radius at most
\[
       C_m d_*,\qquad
       d_*=\max_{1\le j\le m} k^{-1/j}(\prod_{i=1}^j w_i)^{1/j}.
\]
In direction i use \(\max(1,\lfloor w_i/d_*\rfloor)\) subintervals. The product is at most k by applying the defining inequality with j the number of ratios at least one, and every subinterval has length at most \(2d_*\). Pick a feasible point per occupied subrectangle. Undo the transformation and use the segment bound as before.

For \(k=\lfloor L/(\log T)^{4m+9}\rfloor\), the normalized gap on the backup good event before snapping is therefore at most a fixed power of \(\log T\) times
\[
      \sum_{j=1}^m L^{-2(1/j-1/m)}
                    \left[\prod_{i=1}^j(v+\lambda_i)\right]^{-1/j}.      \tag{3}
\]
At \(j=m\) the p-th moment is bounded by §1. For \(j<m\), take \(0<t<\min(2,p/j)\) arbitrarily close to that minimum. The p-th moment of the summand is bounded by
\[
            C_t L^{-2p(1/j-1/m)} v^{-(p-jt)}.
\]
Since \(v\ge c T^{-\alpha/(2\nu)}\), strict slack in (1) or \(p\le 2j\) gives boundedness. A finite number of indices is involved. This remains true for some \(p'>p\) that is still below \(2m\). On the superpolynomial exceptions and for snapping, use the original backup estimates, which are valid at all fixed orders. We have proved the required polylogarithmic norm bound at \(p'\).

## 3. Main placement and the sharp constant

In the upper bound of SHARP keep the pilot and fixed positive safety fraction. Choose \(\kappa\) even smaller if necessary so that \(\kappa<\zeta/m\). Minimize \(2p\)-th power error in the Gaussian placement, to additive error \(L^{-2p-2}\). Modify safety centers as follows. For \(0\le j\le \lceil\log_2(1+\log^2 T)\rceil\), cover the image under \(\Gamma^{1/2}\) of the ball \(|z|\le 2^j\) by a grid in its principal rectangle with side lengths \(2^{j+1}\sqrt{\lambda_i(\Gamma)}\). Allocate \(\lfloor \delta K 2^{-j-2}\rfloor\) centers, and include zero. On the good event, (5)–(6) of SHARP give the eigenvalue ratio \(O(T^\kappa(\log T)^2)\), while each allocated count is \(\gtrsim_\delta T^\zeta/(\log T)^2\). Hence the smallest side divided by the geometric-mean side times the count to power \(1/m\) tends to infinity. All directions admit subdivision at the common spacing equal to the geometric-mean side times count to power \(-1/m\). Taking floors as in §2 gives
\[
 W\le C_\delta (\det\Gamma)^{1/m}(1+|\Gamma^{-1/2}Y|)^4
 \le C'_\delta (\det A)^{-1/m}(1+|Z|)^4
\]
on the good event with \(|Z|\le\log T\). Here W, Y and Z are as in SHARP. The grid levels cover this range by (7) there, and the constants are uniform in the successive accuracy limits. The upper bound is no larger in order than the old bound using \(l^{-1}\), so the geometric localization of the ideal witness still holds. Its \(p'\)-moment is bounded by §1 with Hölder slack. The backup estimate in §2 charges the bad event. The square-root snapping argument works in \(L^{2p'}\). Thus the normalized p-th powers are uniformly integrable at fixed safety fraction in the successive limits.

Apply [Zador's theorem](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=4) at order \(2p\). For a Gaussian the limiting coefficient for k centers times \(k^{2p/m}\) is \(Z_{m,p}^p(\det\Gamma)^{p/m}\), by evaluating the Gaussian density integral with exponent \(m/(m+2p)\). Transport between nearby covariance matrices gives the same uniformity as in SHARP. Repeat the bounded conditional comparison with the variable \(W^p\) clipped at M, followed by \(M\to\infty\) then \(\delta\to0\). This proves the upper bound after taking the p-th root.

In the converse append safety centers for the standard Gaussian transformed by \(\Gamma^{1/2}\) as in SHARP (3), on compact positive spectral ranges. The excess over the clipped old \(W^p\) is bounded in expectation by the tail above M of \(C_\delta(1+|Z|)^{4p}\) under a standard Gaussian. Apply the same higher-order Zador theorem to the enlarged list. All remaining lower-bound steps are unchanged with powers raised to p, including the maximization yielding \(q_*\). For the cloud benchmark the extra gap has \(L^p\) norm \(O(N^{-2/m})\) by independent nearest-site moments and Hölder, so both benchmarks agree on the normalized scale.
