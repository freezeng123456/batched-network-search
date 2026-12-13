# Sharp placement using observed sites and readings

Use the unknown embedded manifold, independent iid sites, prior and noise in [LIMIT](../LIMIT.md), with the dense scaling of [SHARP](SHARP.md). Thus \(m\ge2,\ 2<\nu<3,\ T^\zeta\le L\le T\le N\) for fixed \(\zeta>0,\ L/T\to\lambda,\ Nb^m/L\to\infty\). Use [the geometric pilot and backup](GEOMETRY.md), including its notation \(U=\log T,\ \alpha=\nu-2,\ b=T^{-a}=h^{1+\alpha},\ r=bL^{-1/m},\ d=b^\beta,\ \ell=\lambda_{\min}(A)\). Here \(A=-\nabla^2 f(X)\) in an orthonormal tangent frame at the continuous maximizer. For \(p=1\) or \(2\), use the corresponding quantization constant \(Z_{m,p}\) of [POWERS](POWERS.md), so \(Z_{m,1}=Z_m\). Write \(D\) for the gap below the continuous maximum of the best true value reported.

The observation-only upper bound is
\[
 \limsup_T\inf_\pi \frac{\|D_\pi\|_p}{r^2}
 \le \frac{Z_{m,p}C}{2}\,
 q_*^{-2/m}(1-\lambda q_*)^{-2a}\|(\det A)^{-1/m}\|_p,\qquad
 q_*=\min\{1,[\lambda(1+am)]^{-1}\}.
 \tag{1}
\]
Use \(q_*=1\) at \(\lambda=0\). The gradient variance constant \(C=c_{m,\nu}\) is a design constant. The learner uses neither an atlas nor the prior covariance on this manifold. The \(p=2\) rule optimizes fourth-power quantization error and uses the anisotropic backup in §5. No efficiency claim is made. The cloud benchmark has the same leading term since the \(L^p\) norm of its difference from the continuous benchmark is \(O(N^{-2/m})=o(r^2)\) by conditioning on the path, the nearest-site tail, and Taylor expansion at X. This note gives the attainment argument only.

## 1. Preplacement observations

Split the randomly ordered cloud into independent training and reserve tuples as in the geometric pilot. Discard the ranks and sorting permutation. Keep the reserve hidden through all placement decisions in coordinates. Use deterministic caps for the pilot and backup, including fallback, costing \(o(T/U)\) visits and \(o(L/U)\) reports. Reserve
\[
 K=\lfloor q_*(L/T)L\rfloor-\lceil 2L/U\rceil,\qquad
 n=T-K-\text{the deterministic caps},\quad
 n/T\to p_0=1-\lambda q_*>0,
\]
where \(q_*(x)=\min(1,1/[x(1+am)])\). All counts are feasible for large T. Pad unused readings as needed. The pilot returns a point u of the precomputed d-net. At each potential net point z the training tuple determines the frame at scale \(h_n=n^{-1/(2\nu)}\), the projection \(x_z(y)=E_z^\top(y-z)\), and the actual nodes for a fixed stencil of accuracy \(\xi>0\) in LIMIT §1. Use the moment corrections and count rounding there. Take the n fresh readings at the nodes of the stencil centered at u. Put \(b_n=n^{-a}\), \(x=x_u\), and let F denote the local inverse of x for analysis.

Use the linear stencil gradient \(\widehat g\) and the negative fitted Hessian \(\widehat B\) from the stable quadratic minor of these same readings in x coordinates. The learner can compute
\[
  \widehat v=\widehat B^{-1}\widehat g,\qquad
  \widehat\Gamma=C\widehat B^{-1}.
 \tag{2}
\]
On rank or positivity failure use legal fillers alongside the backup. For a failed fit define \(\widehat B=I,\ \widehat v=0,\ \widehat\Gamma=CI\) and still define the ideal list of §4 for analysis. Fix \(\xi\), then take \(T\to\infty\), then \(\xi\downarrow0\). Write \(o_*(1)\) for convergence in probability in this order. Constants in bounds below can be uniform for small fixed \(\xi\) once T is sufficiently large depending on \(\xi\).

Let \(\mathcal E\) include the training geometry, path modulus and localization events of the geometric pilot, so \(|x(X)|\le6d,\ H=1+\|f\|_{C^2}\le C_1 U,\ \ell\ge T^{-\kappa}\). Use its choices of parameters, reducing \(\kappa\) also to satisfy \(\kappa<\zeta/m\). Require each fresh stencil group noise average at u to have absolute value at most \(C_\xi U h_n^\nu\). Conditional Gaussian tails give a negligible additional failure probability. All these events are defined before the reserve is seen. They have joint failure probability \(O_\xi(T^{-c})\) for some \(c>0\). On them,
\[
 \|\widehat B+D^2(f\circ F)(0)\|\le C_\xi U h_n^\alpha,\qquad
 \sup_{|z|\le 3h_n}\|{-D^2(f\circ F)(z)}-\widehat B\|
       \le C_\xi U h_n^\alpha=o(\ell).
 \tag{3}
\]
Use Taylor interpolation at the actual nodes, the bounded normalized minor and the uniform Hessian modulus. The congruence at X gives \(\widehat B=J^\top A J+o(\ell)\) in operator norm with \(J=DF(x(X))\) in a tangent frame, \(J^\top J=I+o(1)\). In particular \(\widehat B\succeq c_1\ell I,\ \|\widehat B\|\le C_2 H\) and \(\det\widehat B=(1+o(1))\det A\). Integrating the gradient from zero to \(x(X)\) yields, for \(g_u=\nabla(f\circ F)(0)\),
\[
       |\widehat B x(X)-g_u|\le C_\xi U d h_n^\alpha=o(b_n).
 \tag{4}
\]
The last step uses \(d/h_n\) polynomially small. All little-oh bounds in (3)–(4) hold deterministically on these events at fixed accuracy.

## 2. Moment control at the selected point

Define, with arbitrary measurable fallbacks,
\[
 \widehat Y=\widehat B^{1/2}(x(X)-\widehat v)/b_n,\qquad
 \widehat Z=\widehat\Gamma^{-1/2}\widehat Y.
\]
By (2) and (4), on \(\mathcal E\),
\[
        \widehat Z=-(\widehat g-g_u)/(\sqrt C\,b_n)+o(1).
 \tag{5}
\]
The key bound is
\[
 \sup_{\text{small fixed }\xi}\limsup_T
     E[\mathbf1_{\mathcal E}|\widehat Z|^s]<\infty
                  \quad\text{for every fixed }s>0.                    \tag{6}
\]

Condition on a training tuple with good geometry. At each potential z assign fresh hypothetical stencil noises, independent of the pilot. Their selected block realizes the actual experiment. Before conditioning on any readings, the true gradient \(g_z\) and normalized error \(e_z=(\widehat g_z-g_z)/b_n\) are jointly centered Gaussian. By LIMIT (3), \(\operatorname{tr}\operatorname{Cov}(e_z)\le mC+\xi+o(1)\) simultaneously over these cloud-fixed designs. The covariance of \(g_z\) has eigenvalues uniformly above zero and below infinity by compactness, uniform charts and cutoff linear tests. Thus the density of \(g_z\) is uniformly bounded, and given \(g_z=v\) the mean of \(e_z\) has norm at most \(C_3 |v|\) and its covariance is uniformly bounded.

On \(\mathcal E\), \(|g_u|\le C_4 H d\). For \(t\ge1\) first exclude \(H>1+t\). On \(|g_z|\le C_4(1+t)d\), the conditional mean of \(e_z\) has norm at most \(t/2\) for large T, simultaneously in t. Integrating the Gaussian tail against the gradient density and summing over at most \(C_5 d^{-m}\) candidate points yields
\[
 \Pr(\mathcal E,\ |e_u|>t)
 \le \Pr(H>1+t)+C_6(1+t)^m\exp(-c_2t^2).
 \tag{7}
\]
The factor \(d^m\) from the small gradient cancels the net size. We did not condition the Gaussian law on selection or on the modulus event. Since H has every fixed moment, (5)–(7) prove (6). Also \(\Pr(\mathcal E,|\widehat Z|>U)=O_{\xi,J}(T^{-J})\) for every J by (5) and the unconditional Gaussian tail for each \(e_z\) summed over the polynomial net. Henceforth write \(\mathcal G=\mathcal E\cap\{|\widehat Z|\le U\}\).

## 3. Where the posterior enters the proof

Let \(\mathcal D\) include the training tuple, independent coins used after the split and all readings so far, excluding reserve and placement observations. For an analyst given M let \(w=\arg\max\bar f\), \(B=-D^2(\bar f\circ F)(x(w))\), and S the posterior coordinate gradient covariance at w. The continuous-location result of [DENSE §3](../tolerance/DENSE.md) gives
\[
 \mathcal L(x(X)\mid\mathcal D)
       =N(x(w),B^{-1}SB^{-1})+o_p(1)\quad\text{in TV}
 \tag{8}
\]
at each fixed accuracy. Indeed the geometric pilot gives global posterior consistency, \(u-X=O_p(d)\) in ambient distance, and \(d=o(h_n)\). LIMIT §§1,3 give \(w-X=O_p(b_n)\) and tight spectra and inverse spectra for B and \(S/b_n^2\). The deterministic shifted-target stencil bound applies since \(x(w)=O_p(d)\). The projection charts have uniform margins and derivatives. Off-chart posterior mass tends to zero by the tower property. The adaptive Gaussian likelihood here is conditioned on the full recorded history.

LIMIT §4 applies with this pilot. It uses only a cloud-fixed net of size \(O(d^{-m})\), \(g_u=O_p(d)\), a fresh stencil fixed at each potential point given the training tuple, and \(n+o(T)\) preplacement readings. In particular the extra global and refinement fits are included in the hypothetical histories there. The posterior risk decomposition conditional on the *observable* hypothetical stencil gradient, LIMIT (6), gives
\[
 \widehat g-\nabla(\bar f\circ F)(0)=o_*(b_n).
\]
The posterior Hessian error at zero is \(O_{p,\xi}(h_n^\alpha)\) by the stencil minor covariance bound. Expanding the posterior gradient from zero to \(x(w)\) gives
\[
 \widehat B x(w)=\nabla(\bar f\circ F)(0)+o_p(b_n),\qquad
 \widehat B-B=o_p(1).
\]
For the remainder use a tight posterior \(C^{2,\alpha'}\) norm as in LIMIT §4, with \((\nu-1)(1-\beta)<\alpha'<\alpha\), so \(d^{1+\alpha'}=o(b_n)\), and use (3). Tightness of the inverse gives \((x(w)-\widehat v)/b_n=o_*(1)\). The upper trace and upper inverse trace bounds in LIMIT §§1,4 also give \(S/b_n^2=CI+o_*(1)\).

Transform (8) by the observed affine map defining \(\widehat Y\). The resulting Gaussian mean is \(o_*(1)\), and its covariance
\(\widehat B^{1/2}B^{-1}(S/b_n^2)B^{-1}\widehat B^{1/2}\)
differs from \(\widehat\Gamma\) by \(o_*(1)\). On compact positive spectral ranges Gaussian TV is continuous in these parameters. Exhausting the ranges and using boundedness proves
\[
 \lim_{\xi\downarrow0}\limsup_T E\,
   \|\mathcal L(\widehat Y\mid\mathcal D)-N(0,\widehat\Gamma)\|_{\rm TV}=0 .
 \tag{9}
\]
The location error need only vanish on scale \(b_n\). The finer scale r enters through a bounded test of the entire conditional density. We use (9) solely after clipping. Equation (7) supplies the moment control needed to remove the clip.

## 4. Constructing and visiting the list

Fix \(0<\delta<1/2\), \(k=K-\lfloor\delta K\rfloor\). For \(G\sim N(0,\Gamma)\) let \(V_{k,p}(\Gamma)\) be the infimum of \(E\,\operatorname{dist}(G,P)^{2p}\) over lists of at most k centers, in Euclidean distance. Take k centers for \(\Gamma=\widehat\Gamma\) with error at most \(V_{k,p}(\widehat\Gamma)+L^{-2p-2}\). Enumeration of rational tuples and a countable infimum give a measurable rule.

Use the remaining \(\lfloor\delta K\rfloor\) slots for zero and safety grids, using the principal axes of \(\widehat\Gamma\) with deterministic ties. At levels \(0\le j\le\lceil\log_2(1+U)\rceil\) assign \(k_j=\lfloor\delta K 2^{-j-2}\rfloor\) slots to the rectangle of side lengths
\(w_{ij}=2^{j+1}\sqrt{\lambda_i(\widehat\Gamma)}\)
centered at zero. These totals fit for large T. With \(s_j=(\prod_i w_{ij}/k_j)^{1/m}\), subdivide each side into \(\lfloor w_{ij}/s_j\rfloor\) intervals and take the box midpoints. Skip a level if a count vanishes. On \(\mathcal G\), \(k_j\gtrsim_\delta T^\zeta/U\) and the ratio of longest to shortest side is \(O(U^{1/2} T^{\kappa/2})\) by (3). Thus all ratios \(w_{ij}/s_j\) diverge uniformly by the choice of \(\kappa\), and the product of the counts is at most \(k_j\).

Call the combined list P, and write \(W=L^{2/m}\operatorname{dist}(\widehat Y,P)^2\) with transcript-based fallbacks for the list and matrices. Taking the first level with \(|\widehat Z|\le2^j\), the distance is at most \(C_m s_j\). Since \(2+2/m\le4\), on \(\mathcal G\)
\[
 W\le C_\delta(\det\widehat\Gamma)^{1/m}(1+|\widehat Z|)^4
    \le C'_\delta(\det A)^{-1/m}(1+|\widehat Z|)^4.                   \tag{10}
\]
By §5 and (6), Hölder gives a bounded moment of \(W\mathbf1_{\mathcal G}\) at every fixed order \(q<2m\), uniformly in the successive limits at fixed \(\delta\).

For \(y\in P\) form the coordinate target \(v(y)=\widehat v+b_n\widehat B^{-1/2}y\). If \(|v(y)|\le h_n\), use the reserve site minimizing \(|x(z)-v(y)|\) among sites within ambient distance \(8h_n\) of u. Omitted targets or empty searches can use arbitrary fillers. Deduplicate, visit and report the resulting sites together with the backup. Neither F nor an ambient estimate of its values is needed.

On \(\mathcal G\) let \(y_*\) minimize the distance to \(\widehat Y\) **in the full list** before revealing the reserve. For this witness, (10) and \((\det A)^{-1/m}\le\ell^{-1}\) imply
\[
 |v(y_*)-x(X)|\le C_\delta b_n L^{-1/m}\ell^{-1}(1+U)^2=o(h_n).
\]
Here \(\kappa<\alpha/(2\nu)\) suffices. Thus \(|v(y_*)|=o(h_n)\), so this target is retained. Conditional on the path and all training variables, the lift \(F(v(y_*))\) is fixed and within \(2h_n\) of u. For \(0<t\le h_n\), a reserve site within ambient t of that lift is eligible with projected error at most t. Consequently the selected error \(\Delta\) (infinite for an empty search) satisfies
\[
 \Pr(\Delta>t\mid f,\text{training variables})\le \exp(-c_3 Nt^m)
 \quad\text{on }\mathcal G.
\]
Failure at \(h_n\) is negligible since \(Nh_n^m\) grows polynomially or faster. The bound is for one preselected witness even if the same reserve serves the backup.

On \(\mathcal G\cap\{\Delta\le h_n\}\) the snapped site and X are joined by a coordinate segment inside \(|z|\le3h_n\). Taylor at X, (3), and the triangle inequality in the fitted metric give
\[
 \frac{\sqrt{2D}}r\le(1+o(1))\left[
     (b_n/b)\sqrt W + C_7\sqrt H\,\Delta/r\right].                    \tag{11}
\]
Restricted to this event the second term tends to zero in every fixed \(L^s,\ s\ge1\), by conditional tail integration, \(E H^{s/2}<\infty\), and \(N^{-1/m}/r\to0\). This avoids multiplying a possibly slowly vanishing mesh ratio by a logarithm. On its complement the normalized backup has a polylogarithmic \(L^q\) bound for some \(q>p\) by §5, while the probability is polynomially small. Hölder makes this contribution to \(E(D/r^2)^p\) vanish, without any independence assumption about the backup.

For \(M>0\), (9) applied conditionally to \(\min(M,W^p)\) gives
\[
 E[\mathbf1_{\mathcal G}\min(M,W^p)]
 \le E\min\{M,L^{2p/m}(V_{k,p}(\widehat\Gamma)+L^{-2p-2})\}
        +o_*(1).
\]
The error here is deterministic and vanishes in the successive limits. First drop the event indicator for this upper bound. Given \(\mathcal D\), the ideal list is fixed. Jensen bounds the clipped Gaussian expectation by clipping the full Gaussian moment. The uniform Gaussian quantization limit in SHARP §1 and POWERS §3, (3), and spectral tightness give the limit of the displayed main term as
\[
  E\min\left\{M,
    \left[Z_{m,p} C\,((1-\delta)q_*)^{-2/m}
                    (\det A)^{-1/m}\right]^p\right\}.
\]
Equation (10) permits \(M\to\infty\) at fixed \(\delta\). Taking \(L^{2p}\) norms in (11), accounting for the complement, and using \(b_n/b\to p_0^{-a}\) gives (1) after \(\delta\downarrow0\). For fixed safety fraction and stencil accuracy the same bounds give \(\|D\|_p=O(r^2)\). When \(L=T\) the best visit in the whole transcript is at least as good as the reported witness.

## 5. Determinant integrability and the stronger backup

For \(0<t<2\), \(E(\det A)^{-t}<\infty\). In the geometric pilot §1 gradient change of variables on each fixed inner chart use the absolute Hessian determinant to power \(1-t\), as in POWERS §1. At a critical point the coordinate Hessian is a congruence by a uniformly nonsingular matrix, so the chart bound controls the orthonormal determinant at X. The uniform conditional Gaussian density bound of that pilot makes the matrix integral finite. For \(1<t<2\) integrate the first diagonal entry of the determinant affine in it, with slope the complementary principal determinant. The singularity at the affine root has exponent \(t-1<1\) and a uniformly bounded integral against a Gaussian. Repeat on the minor. Vanishing slopes occur on a null set. With the other eigenvalues bounded by a power of H, Hölder with slack then gives
\[
 E\left(\prod_{i=1}^j\lambda_i(A)\right)^{-t}<\infty
 \quad(1\le j\le m,\ 0<t<2),
\]
where the eigenvalues are in increasing order.

For \(p=1\) the backup of the geometric pilot already suffices. For \(p=2\) keep its feasible sets, transformations, caps, snapping and order of decisions. Replace only the enclosing-ball grid in §5 of that pilot by a rectangular grid as in POWERS §2. At terminal scale s put \(v_0=U^2 s^\alpha\), \(M_z=|H_z|+v_0I\) with \(H_z\) the fitted quadratic Hessian. In its principal coordinates the transformed feasible set \(M_z^{1/2}S_z\) fits a rectangle with decreasing side bounds
\[
       w_i=8 s v_0/\sqrt{v_0+\sigma_i(H_z)},
\]
by the affine gradient test and the \(2s\) radius constraint. Order singular values increasingly. The learner can use the coordinate minima as lower endpoints. On the winning patch, outside the pilot's superpolynomially rare fit and modulus failures, the congruence at X and singular-value perturbation give \(v_0+\sigma_i(H_z)\ge c_4(v_0+\lambda_i(A))\) for every i. Indeed the fit error is \(O(U s^\alpha)=o(v_0)\), and the projection inverse has uniformly bounded inverse derivative. No lower cutoff on \(\ell\) is used here.

For \(k_b=\lfloor L/U^{4m+9}\rfloor\) put \(d_*=\max_{1\le j\le m} k_b^{-1/j}(\prod_{i=1}^j w_i)^{1/j}\). In direction i take \(\max(1,\lfloor w_i/d_*\rfloor)\) subdivisions. Their product is at most \(k_b\) by the inequality for the number of ratios at least one. Pick a feasible representative per occupied closed subbox. The resulting covering radius is at most \(2\sqrt m\,d_*\) in the transformed coordinates. Using the same Hessian domination on the winning segment as in the geometric pilot, the normalized ideal backup gap is bounded, up to a fixed power of U, by
\[
 \sum_{j=1}^m L^{-2(1/j-1/m)}
       \left[\prod_{i=1}^j(v_0+\lambda_i(A))\right]^{-1/j}.           \tag{12}
\]
Here \(s v_0\) is b times a polylogarithmic factor. The pilot's snapping estimate at every fixed order still applies, and on the superpolynomial exceptions the observed singleton and \(2\|f\|_\infty/r^2\) suffice.

Choose \(2<q<4\) close enough to 2 and \(0<t<2\) close enough to 2 that
\[
        2q\zeta(1-1/m)>\frac{\alpha}{2\nu}(q-t).
\]
This is possible for each \(\zeta>0,\ m\ge2\). For \(j\ge2\), \(q/j<2\), so the j-th summand of (12) has bounded q-th moment by the product estimate. For \(j=1\) this moment is at most
\(C_t L^{-2q(1-1/m)}v_0^{-(q-t)}\)
using \(E\ell^{-t}<\infty\). It is bounded by the strict inequality and \(v_0\ge h^\alpha\). This proves the polylogarithmic normalized backup bound at an order strictly above 2, completing the required exceptional-event estimate.
