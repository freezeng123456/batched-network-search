# Fixed-round sharp constants on the circle

## Scope and verdict

Take the unit circle of length one, Fourier variances \((1+4\pi^2 k^2)^{-s}\) with \(s=\nu+1/2\), fixed \(2<\nu<3\), independent unit Gaussian noise and the best true value of all visits as the score. Batches may have adaptive lengths. Write \(X=\arg\max f\), \(A=-f''(X)\), and
\[
 t=1/(2\nu),\quad a=(\nu-1)t,\quad \alpha=(\nu-1)/(2\nu+1),\qquad
 a_0=0,\quad a_j=\min\{a,\alpha(1+a_{j-1})\},\qquad
 \gamma_R=2+2a_{R-1}.
\]
For each fixed R under consideration assume an R-batch policy at budget n with \(\sup_n E[(n^{\gamma_R} D_n)^p]<\infty\) for some \(p>1\). This assumption is used only to remove clipping in physical upper bounds. This note does not prove it.

* For \(R=1\), the sharp constant is \(E A/24\) without that assumption.
* For \(R=m+1\ge2\), the three regimes in [MULTISTAGE](../MULTISTAGE.md), [BOUNDARY](../BOUNDARY.md) and [SATURATION](../SATURATION.md) transfer at \(d=1\), with the repairs below. The boundary is a variational value strictly above the unrestricted constant. This supplies no closed-form optimizer for that value.
* Two qualifications matter. The inverse-determinant proof in MULTISTAGE line 33 fails as written, but a one-dimensional density bound suffices. The shared-first-grid backup in [twobatch_constant](../twobatch_constant.md) §5 cannot be invoked. A general backup gives the exact infimum and fixed first-count result, with possibly \(o(T)\) changes to the first grid. Attainment with the entire unmodified grid needs a compatible backup or a separate tail proof.

## Regularity and the moment that is actually needed

The Fourier sums in [compact_lower](../compact_lower.md) §1 give a \(C^2\) version. Splitting \(\sum k^4(1+4\pi^2 k^2)^{-s}\min(1,k^2 u^2)\) at \(1/|u|\) gives \(O(|u|^{2\nu-4})\), sufficient also for the rms quadratic Taylor remainder \(O(|u|^\nu)\). All fixed positive moments of the Hessian supremum are finite by Gaussian continuity on the compact circle. Smooth periodic jet tests belong to the Cameron–Martin space, so every needed independent collection of jets has a nonsingular Gaussian law.

For completeness, a zero of \(f'\) with \(f''=0\) would force \(|f'|\le\epsilon/n\) at a nearest grid point of the n-grid once the modulus of continuity of \(f''\) on mesh \(1/n\) is below \(\epsilon\). The union bound costs \(O(\epsilon)\). For distinct critical points of equal height, fix a minimum separation and bound the path's \(C^2\) norm by M. At the nearest grid pair both first derivatives and the height difference are \(O(M/n)\). Their joint density is uniformly bounded on the separated pairs by compactness and nonsingularity. Summing over \(n^2\) pairs costs \(O_M(1/n)\). Exhaust the restrictions to get uniqueness and positive curvature almost surely. Stationarity makes X Haar independent of the entire path recentered at X, including A.

Write \(p_0\) for the density of \(f'(0)\) at zero and \(p_2\) for the density of \(-f''(0)\) given \(f'(0)=0\). For \(0\le u<2\),
\[
 E A^{-u}\le p_0\int_0^\infty x^{1-u}p_2(x)\,dx <\infty .
\]
Indeed take a bounded continuous nonnegative weight supported inside \((0,\infty)\), and integrate it at \(-f''(z)\) times \(|f''(z)|\mathbf1_{|f'(z)|<\epsilon}/(2\epsilon)\) over z. Local change of variables around X yields its weight in the lower limit. Fatou and the fixed-point Gaussian density give the bound, then increase the weights to \(x^{-u}\). The absolute Jacobian contributes one power of x. In the spread-out formula the exponent is \(u=1+2a_{m-1}<1+1/\nu<3/2\), and even equality in the first comparison is harmless. A bound only for \(u\le1\) would be insufficient.

For one batch the distance to the list from independent Haar X has tail at least \((1-2Tz)_+\). Conditional on the recentered path this still holds. For any \(\epsilon>0\) there is a positive path-dependent radius l such that the gap at every site is at least \((A-\epsilon)_+\min(\rho^2,l^2)/2\), by Taylor and global separation. Integrating the distance tail up to l, applying Fatou, then letting \(\epsilon\downarrow0\) gives \(EA/24\). Equal spacing attains it because the nearest distance has this exact tail, and the Taylor error after scaling is dominated by an integrable multiple of the Hessian supremum.

## Spread-out case and two batches

If \(a_{m-1}<t\), put \(e_j=\alpha^{m-j},\ w_j=2\alpha e_j\) for \(1\le j\le m\), \(w_{m+1}=2\), \(L(w)=(2\pi)^{w/2}(1+w)^{(1+w)/2}\), and \(C=\csc(3\pi/(2\nu+1))/(2\nu+1)\). The scalar normal quantization coefficient is \(Z_1=\pi\sqrt3/2\), since the interval coefficient is \(1/12\). The limit of \(T^{\gamma_R}\inf ED_T\) is
\[
 \frac{Z_1}{2}\, C^{\sum_{j=1}^m e_j}
 \left(\prod_{j=2}^m L(w_j)\right)
 E A^{-1-2a_{m-1}}
 \prod_{j=1}^{m+1}(\gamma_R/w_j)^{w_j}.
\]
The indicated fractions \(w_j/\gamma_R\) attain the limit. For \(R=2\) with fixed first count \(n/T\to p_0'\in(0,1)\), replace the last product by \((p_0')^{-2\alpha}(1-p_0')^{-2}\). Either endpoint diverges.

Checks on the proof follow.

1. The bump, posterior-density and first-exit bounds of compact_lower use interval length \(2h\), with the positive-mass path neighborhood centered at \(\cos(2\pi x)\). All constants remain finite. The likelihood is conditioned on the full transcript including policy seeds. The precision bound is for the realized design, and each current covariance field is known before the corresponding answers. The true X is never treated as a fixed conditioning point for Gaussian regression.
2. The Fourier tests and grid argument of twobatch_constant §§1–3 use \(mh\to\infty\) for an m-point grid, \(j<\nu\) for derivatives through order two and \(b/h\to0\). Signed directions become \(\pm1\). The local density estimator in §7 reproduces \(1,x,x^2\), with low and high frequency error integrals bounded by constants times \(\delta^{6-2\nu}\) and \(R_0^{2-2\nu}\) outside the annulus \([\delta,R_0]\). The critical-point map in §3 is monotone on each bounded rescaled interval on the compact restrictions because its derivative is close to a positive scalar. This gives conditional total variation before quantizing. In one dimension \(k^2 V_k(\Gamma)=\Gamma k^2V_k(1)\), and the appended safety net of [SHARP](../../SHARP.md) §1 has the same integrable polynomial tail. The \(T^{-3}\) additive Gaussian quantization error is still negligible.
3. In MULTISTAGE §§1–4 the box estimates are interval estimates. With \(b_j=T^{-a_j}\), \(h_j=b_j^{1/(\nu-1)}\), the identities \(T h_j^{2\nu+1}=b_{j-1}\) and \(h_j/b_{j-1}\to0\) hold. The interpolation pattern can be three distinct nodes with small disjoint neighborhoods. Gaussian tails on fixed windows and counts of order \(h_j^{-2\nu}\) give the same simultaneous variance bound. Old locations disappear in the new window by \(b_{j-1}/b_{j-2}\to0\) and the previous conditional location law. In the microscopic estimate truncate the old nonnegative contribution at one before TV replacement. In the converse use the fitted previous curvature before responses, clip the new variance on fixed protected windows, then pass to the limit. Recursion uses \(V=U/A^2\) and replaces a power e by \(\alpha e\). The last fraction is known before stage m responds after padding to T. Earlier merged fractions depend only on previously known expenditures. No inverse-curvature moment beyond the one proved above is used.
4. For the physically attained upper bound combine a main policy and a backup on \(\lfloor\rho T\rfloor\) visits on the same field with independent observation errors. Ignore the other policy's feedback in each stream. At fixed \(\rho>0\), the combined normalized expected tail above M costs \(O_\rho(M^{1-p})\), uniformly in T, whether or not the losses are dependent. Send M to infinity before sending \(\rho\downarrow0\). For a prescribed two-batch count n reserve \(\lfloor\rho T\rfloor\) slots **in each batch**, padding any unused backup slots. The main fractions tend to \(p_0'-\rho,1-p_0'-\rho\), restoring the formula as \(\rho\downarrow0\). The §5 shared-grid calculation instead requires \(q u\gamma_R<v<2\) with \(q,u>1\), impossible here. For the §7 sufficiency claim thin two disjoint groups of \(\lfloor\rho T\rfloor\) first sites uniformly without replacement. Replace one by a grid for the main posterior and the other by the backup's first slots. The retained-plus-grid main list has the same bandwidth uniformity at fraction \(p_0'-\rho\) by the integrated variance bound \(O((Th)^{-1})\). A slow diagonal modifies \(o(T)\) sites. The necessity proof, repeated coarse grid and shrinking-hole counterexamples rely only on the converse and remain valid.

## Saturation and the strict penalty

Let \(k=R-2\). For \(k\ge1\) there is one transition \(\nu_k\in(2,3)\) given by
\[
 \sum_{j=1}^{k}\alpha^j=1/(2\nu)
 \quad\Longleftrightarrow\quad
 \nu-2=2\nu\alpha^{k+1}.
\]
The uncapped sum strictly increases with \(\nu\) and crosses the decreasing right side of the first equality. Once the recursion caps, \(a>t\) persists, so the comparison has the same sign for the capped sequence. Thus \(\nu<\nu_k\) is spread out and \(\nu>\nu_k\) is strict saturation. In particular \(\nu_1=1+\sqrt{3/2}\), and \(\nu_k-2\sim 4\cdot 5^{-k-1}\). Indeed the second equality first gives \(O((2/7)^k)\) for the difference, hence \((5\alpha(\nu_k))^{k+1}\to1\). These are fixed-parameter comparisons, with no uniform-in-smoothness risk assertion.

When \(a_k>t\), the limit is the unrestricted constant
\[
 C_* = \frac{Z_1 c_{1,\nu}}2 E A^{-1}
 \min_{0<q<1} q^{-2}(1-q)^{-2a},\qquad q_*=1/(1+a).
\]
Here \(c_{1,\nu}\) is the local derivative variance constant in [GRADIENT](../../../GRADIENT.md) (3), distinct from C. Its precision and finite-stencil arguments through “Finite approximation” work for one real derivative. Averaging over signed permutations takes the odd part, the dual atoms use \(0,1,2\), and compact odd tests have vanishing contribution from an \(o(h)\) neighborhood. The frequency powers at zero and infinity are \(5-2\nu\) and \(1-2\nu\) for a quadratic-reproducing stencil. The cutoff proof uses the first power and bounded variation of the correcting atoms. Neither the shape nor uniqueness of an exactly optimal stencil is needed.

To avoid relying on a higher-dimensional pilot, let j be the first index with \(a_j>t\). Use \(N=\lfloor T^\omega\rfloor\) with \(t/a_j<\omega<1\). At this pilot horizon use j fixed positive fractions, a regular first grid and further Gaussian batches at the previous location scale about the previous posterior mean maximizer. MULTISTAGE (5) applies through the first j steps, using BOUNDARY §4 at the last step if \(a_{j-1}=t\). This only uses the posterior bounds, without the moment backup. The pilot gives a \(C^2\)-consistent posterior and center \(u-X=O_P(N^{-a_j})=o_P(h)\), where \(h=T^{-t}\). There are at most k pilot rounds in strict saturation. For the unrestricted analyst augmentation the same pilot can use any fixed number of preliminary rounds needed, even when the original policy has fewer.

Use the near-optimal finite stencil of SATURATION in the penultimate main batch. In the augmented converse it suffices to use a fixed positive stencil fraction of the extra readings. In either case the full posterior derivative error at u has conditional rms \(O(T^{-a})\) and \(f'(u)=o_P(h)\), so its fitted maximizer is \(o_P(h)\) from u by consistency and invertible curvature. Apply stencil stability there, then posterior stationarity and Taylor to obtain \(O_P(T^{-a})\) displacement from X. The global inverse variance bound gives inverse tightness. These are all the hypotheses for the same posterior TV argument. The scalar count penalty of GRADIENT (2) and the clipped quantization lower bound now yield \(C_*\) for any policy. Upper attainment uses the pilot, near-optimal stencil, Gaussian placement and parallel backup in strict saturation.

When \(a_k=t\) the strict liminf argument of SATURATION still works. On the regular positive-mass event, for any fixed K the number of visits through batch k within \(Kh\) of X, divided by T, tends to zero in probability since \(a_{k-1}<t\). Truncating before a batch that would exceed \(\delta T\) bounds the expected fraction of penultimate visits within \(Kh\) on the regular small-early-budget branch by \(\epsilon+C_\epsilon K\delta^t\). These are estimates of event frequencies only. A shortage of near visits raises the scalar variance by the dilated compact test, while a positive fraction of distant early visits reduces the useful measurement budget. In either case the gain is imposed on transcript-measurable conditions after augmentation, with a fixed regular range for the fitted curvature. It survives the clipping and augmentation limits. The regular latent event is never inserted into the conditional Gaussian quantization law.

## Boundary value and a direct finiteness check

At \(a_{m-1}=t\) use BOUNDARY §2 at \(d=1\). Its limit is \(\lim_{\epsilon\downarrow0}J_\epsilon>C_*\), with terminal cost \(Z_1 U_m/[2A(\tau_{m+1}+\epsilon)^2]\) and bracket factor \((1+(m+1)\epsilon)^{\gamma_R}\). Substituting equality in the spread-out formula would use \(h_m/b_{m-1}\to0\) where the ratio is identically one.

* In [local_energy](../local_energy.md) the squared Taylor-subtracted kernel bounds have powers \(5-2\nu\) at zero and \(3-2\nu\) at infinity. Compact Gram control requires three distinct support points, supplied by the positive density guard. At the last stage a few fixed cells each have order T observations on every compact previous-window restriction. The normalized precision is bounded using the total mass. Transport still uses \(T^{-a}/h\to0\).
* In [tile_check](../tile_check.md), intervals replace cubes. With tile length l, the variance cost is \(O(l)\) and the deviation probability \(O(l^{3/4})=o(l^{1/2})\) fits the count slack. This applies only before the last measurement, which translates a single finite measure. Vague limits use centered lifts. The compact-window predictive law uses fitted curvature. Reweighting, state couplings and hard-budget truncation involve bounded tests and tight spectra, with no dimension-dependent moment step. Upper recovery passes first to clipped loss and uses the assumed parallel policy to remove clipping.

There is an independent finite-cost witness for the limiting decision problem. Fix positive nominal fractions. Use homogeneous intensity \(\tau_1\) initially. At every later measurement let \(V=U_{j-1}/A^2\), \(W=\max(1,\sqrt V)\) and
\[
 p_j(y)=\frac{\tau_j}{\pi W(1+(y/W)^2)}.
\]
Use the stationary deterministic measure \(p_j(y)\,du\) at intermediate targets, and the single measure \(p_m(u)\,du\) for the last measurement. These choices spend exactly the specified nominal budgets. Guards can only reduce U at a given state. Write \(y=\sqrt V Z_j\) with fresh standard normals. At intermediate stages \(U_j\le C p_j(y)^{-2\alpha}\). At the last stage put \(l=W^{1/(2\nu+1)}\le W\). On \(|z|\le l\), \(p_m(y+z)\ge c/[W(1+Z_m^2)]\). For every compact smooth g,
\[
 |g'(0)|^2\le C'\left(l^{2\nu-2}\|g\|_{\dot H^s}^2
              +l^{-3}\int_{-l}^l |g(z)|^2dz\right).
\]
This follows by scaling the unit-interval Gram and Taylor-remainder estimate of local_energy §2. Since \(W l^{-3}=l^{2\nu-2}=W^{2\alpha}\), all later steps satisfy
\[
 U_j\le C''(1+Z_j^2)\max(1,U_{j-1}^{\alpha}A^{-2\alpha}).
\]
Iterating from bounded \(U_1\) gives \(E[A^{-1}U_m]\le C'''(1+E A^{-1-2a_{m-1}})<\infty\) uniformly in the guard size. This calculation certifies finiteness of the variational cost. It gives no uniform tail estimate for a finite-horizon implementation.
