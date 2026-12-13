# Fixed batches on the known unit torus

**Claim.** Let \(d\ge 2\), \(2<\nu<3\) and the integer \(R\ge1\) be fixed. Observe \(f(x)\) with independent standard Gaussian errors, for the centered periodic Gaussian field of covariance \((I+\Delta)^{-(\nu+d/2)}\). For the gap \(D_T=\max_x f(x)-\max_{1\le t\le T} f(x_t)\) over all T visits, repeats allowed, an R-batch policy has
\[
 \mathbf E D_T\le C (\log T)^C T^{-2/d-2a_{R-1}},\qquad
 a_0=0,\qquad a_j=\min\left\{\frac{\nu-1}{2\nu},
         \frac{(\nu-1)(1+d a_{j-1})}{2\nu+d}\right\}.
\]
This is an upper rate only. It does not identify the leading constant. Design computation is unrestricted. The policy never needs a lower bound on curvature or a gap between peaks.

## A random bound for the cost of refinement

Write \(\alpha=\nu-2\) and \(A=(\log T)^2\). Use dyadic cubes from a fixed small side down through the last side at least \(T^{-1}\), working in periodic lifts. We use two estimates from [PATCHES](../PATCHES.md). Outside a set of probability \(O_D(T^{-D})\) for every fixed D,

* the Hessian has norm at most \(CA\) and oscillation at most \(CA s^\alpha\) on every cube of side s,
* at each scale at most \(P=(\log T)^{4d+5}\) cubes have \(\|\nabla f\|\le C_0 A s^{\nu-1}\) somewhere.

Here \(C_0\) is a fixed large constant specified by the fitting tolerance below. Call any cube satisfying the gradient test eligible. Denote the joint good event by G. For a cube Q of side s let \(\sigma_i\) be the singular values of the true Hessian at its center z. Define
\[
 w_Q=\prod_{i=1}^d \min(1,\sigma_i+s^\alpha)^{-1},\qquad
 W=1\vee \max_{Q\ \mathrm{eligible}} w_Q
\]
on G, taking \(W=1\) otherwise. This quantity is for analysis only. We have
\[
 \mathbf E W^p\le C_p(1+A^d\log T),\qquad 1<p<2. \tag{1}
\]
Indeed, on G and eligibility, Taylor expansion from z to a witness shows in an eigenbasis of \(H=D^2f(z)\) that
\[
 |(\nabla f(z))_i|\le C A s(\sigma_i+s^\alpha).
\]
The gradient and symmetric Hessian have a joint density bounded by \(C e^{-c\|H\|^2}\), uniformly in z and the gradient, since smooth local jet tests in the Cameron–Martin space imply nonsingularity. At fixed H the rotated gradient box has volume bounded by \(C A^d s^d\prod_i (\sigma_i+s^\alpha)\). Thus the expectation of \(w_Q^p\) restricted to G and eligibility is at most
\[
 C A^d s^d\int_{\mathrm{Sym}_d}
 e^{-c\|H\|^2}(1+\|H\|)^{pd}|\det H|^{1-p}\,dH .
\]
For \(t=\sigma_i+s^\alpha\), use \(t\min(1,t)^{-p}=t^{1-p}\max(1,t)^p\). The integral is finite. Absorb the polynomial in a weaker Gaussian, expand the determinant as an affine function of the last diagonal entry, and integrate that entry using \(\sup_b\int e^{-cx^2}|x-b|^{1-p}dx<\infty\). This leaves the determinant of the leading principal minor to power \(1-p\), up to a constant, off a null set of singular minors. Integrate the remaining last-column variables and induct. Summing over cubes and scales proves (1). No conditioning on an adaptively chosen cube is used.

## A batch transition

For R at least two, reserve \(n=\lfloor T/R\rfloor\) readings for each of the first \(R-1\) batches and at least n visits for the last one. At side s, fit a quadratic in normalized coordinates in each selected cube using a fixed unisolvent pattern and \(\lceil s^{-2\nu}\rceil\) readings per node. Call the cost per cube \(c(s)\le C s^{-2\nu}\). Taylor's formula and stability of the fixed interpolation map give simultaneous errors at most
\[
 C_1 A s^{\nu-i}\quad (i=0,1,2)
\]
for the function and first two derivatives throughout the fitted cubes, on G except for an additional event of superpolynomially small probability. Indeed the averaged errors at all chosen nodes obey the value tolerance by Gaussian tails conditional on preceding batches and a union bound. Write \(G'\) for the resulting good event.

Retain in each fitted cube Q the closed feasible set
\[
 F_Q=\{x\in Q:\|\nabla \widehat f_Q(x)\|\le C_1 A s^{\nu-1}\}.
\]
Drop empty sets and cap the number of nonempty ones at P, using any legal fallback on overflow or an empty family. On \(G'\) each retained cube is eligible with \(C_0=2C_1\), and the union contains a maximizer X whenever the fitted cubes covered X.

Suppose these sets were produced at side s. Write \(e=A s^{\nu-1}\). In each eigen-direction of the fitted Hessian with eigenvalue \(\hat\lambda_i\), the width of \(F_Q\) is at most
\[
 C_2\min\{s,e/|\hat\lambda_i|\}
 \le C e/(|\hat\lambda_i|+A s^\alpha)
 \le C'e/(\sigma_i+s^\alpha),
\]
where singular values are paired in order by perturbation of the Hessian. Zero denominators in the minimum mean infinite width before the cube restriction. For any finer dyadic side h let \(N(h)\) count all h-cubes intersecting the union. Enclose each feasible set in its rotated bounding box, thicken by the diameters of h-cubes and use disjoint cube interiors. Then on \(G'\)
\[
 N(h)\le C\sum_Q\prod_i\left(1+\frac{e}{h(\sigma_i+s^\alpha)}\right)
 \le C P W(1+e/h)^d. \tag{2}
\]
Counting each direction separately avoids raising the inverse of the smallest curvature to the d-th power.

The first batch fits **all** cubes at the finest affordable common side, giving \(s_1\le C T^{-1/(2\nu+d)}\) for large T. In each later fitting batch enumerate the finer sides and choose the finest with \(c(h)N(h)\le n\), fitting exactly those intersecting cubes. If no finer side fits, keep the previous sets and side. All decisions precede the batch, using only already observed data. Dummy readings at a fixed point can fill unused budget. The invariant that the union contains X holds on \(G'\) by induction. These choices may be made measurably since all tests involve finitely many intersections of compact sets defined by affine gradient inequalities and boxes.

Let \(s_j\) denote the resulting side after batch j and \(e_j=A s_j^{\nu-1}\). On \(G'\), for \(j\ge2\),
\[
 s_j\le C\max\left\{
 (PW/T)^{1/(2\nu)},\ 
 (PW e_{j-1}^d/T)^{1/(2\nu+d)}
 \right\}. \tag{3}
\]
In fact a sufficiently large fixed multiple of the maximum rounded up to a dyadic side is affordable by (2) if finer than the previous side. Otherwise simply use \(s_j\le s_{j-1}\) and the factor of two for rounding. The smallest side allowed in the search is immaterial since the maximum is at least \(T^{-1/(2\nu)}\).

For \(W/T\le1\), induction from the first batch and (3) gives
\[
 e_j\le C(\log T)^C (W/T)^{a_j}. \tag{4}
\]
Here the two terms in (3) yield powers \((\nu-1)/(2\nu)\) and \((\nu-1)(1+d a_{j-1})/(2\nu+d)\) respectively. For \(W/T>1\) the same inequality holds trivially since \(e_j\le A\). No truncation of expected risk at a typical value of W is necessary.

## Last batch and expectation

Use the final metric cover from [INSURANCE](../INSURANCE.md) with \(s=s_{R-1}\), \(v=A s^\alpha\), \(e=sv\). In every nonempty fitted cube put \(M=|D^2\widehat f_Q|+v I\). In the metric \(M^{1/2}\) the feasible set is contained in a ball of radius \(C e/(\sigma_{\min}(D^2\widehat f_Q)+v)^{1/2}\), by the fitted widths above. Cover with at most \(k=\lfloor n/P\rfloor\) points of the set, losing a dimensional constant and gaining a factor \(k^{-1/d}\) in radius by subdividing a containing box. Visit these points without further feedback. In the retained cube covering X on \(G'\), we have \(-D^2 f\preceq C M\) throughout. The regularized inverse curvature is already covered by (1), since singular value perturbation gives
\[
 \frac{1}{\sigma_{\min}(D^2\widehat f_Q)+v}
 \le \frac{C}{\sigma_{\min}(D^2 f(z))+s^\alpha}
 \le C w_Q\le C W.
\]
Taylor expansion at the stationary X and (4) now give, with \(a=a_{R-1}\),
\[
 D_T\le C e^2 W k^{-2/d}
 \le C(\log T)^C T^{-2/d-2a}\,W^{1+2a}.
\]
The exponent \(1+2a\) belongs to \((1,2)\), so (1) gives the claimed expectation on \(G'\). This includes spurious flat candidates far from X and requires neither uniqueness nor nondegeneracy of the maximizer. The contribution off \(G'\) is negligible by \(D_T\le2\|f\|_\infty\), its finite second moment and Cauchy–Schwarz. For \(R=1\), a deterministic uniform grid of at most T points and the finite expected Hessian sup norm give the bound directly.
