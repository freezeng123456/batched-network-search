# Sharp local Matérn limits on a closed manifold

The two local inputs in [the flat gradient argument](GRADIENT.md) hold with the same constants on a fixed smooth compact boundaryless embedded manifold \(M^m\) with induced Riemannian volume \(\operatorname{vol}(M)=1\). Take the positive Laplacian \(\Delta\), \(\kappa>0\) fixed, \(s=m/2+\nu\), \(2<\nu<3\), and covariance operator \(A^{-s}\) on \(L^2(d\operatorname{vol})\), \(A=\kappa^2+\Delta\). All modes are included. The RKHS squared norm is \(\langle g,A^s g\rangle\) on smooth tests, directly by the spectral expansion. Use \(d\lambda=d\xi/(2\pi)^m\), \(\widehat G(\xi)=\int e^{-iv\cdot\xi}G(v)\,dv\). Norms of vector tests sum component energies. All rates below are upper bounds.

**Normalization matters.** On a manifold of geometric volume \(V\) the same formulas hold with unnormalized Riemannian measure. If the covariance *operator* acts on \(L^2(d\operatorname{vol}/V)\), its pointwise kernel is \(V\) times as large. Divide the RKHS squared norm below by \(V\) and multiply the prior covariance by \(V\). Any further scalar amplitude has the same reciprocal effects.

## Statements

Use local parametrizations \(F:B(0,r)\to M\), \(F(0)=u\), with uniformly bounded derivatives of each required order, uniformly elliptic metrics \(g\), and
\(\delta=\|g(0)-I\|=o(1)\). Take \(r\) uniform and small. Normal coordinates in any orthonormal frame have \(\delta=0\). The projection charts described below also qualify. The uniformity is over this family on the fixed manifold, with each fixed rescaled support radius.

For \(G\in C_c^\infty(\mathbb R^m)\) put \(G_h(F(hv))=G(v)\), extended by zero elsewhere. Then
\[
 h^{2\nu}\|G_h\|_{\mathcal H}^2
   =\int |\xi|^{2s}|\widehat G(\xi)|^2\,d\lambda
      +O_G(\delta+h).                                               \tag{1}
\]
This includes integer and noninteger \(s\).

Let \(\mu_h\) be a real vector measure supported in \(|v|\le R\) with uniformly bounded total variation. Suppose for all scalar quadratics, including lower degrees,
\[
 \int P(v)\,d\mu_h(v)=\nabla P(0).
\]
Write \(r_h=-\nabla\delta_0-\mu_h\), acting on scalar tests by \(r_h(\varphi)=\nabla\varphi(0)-\int\varphi\,d\mu_h\). Set
\[
 L_h f=\partial(f\circ F)(0)-h^{-1}\int f(F(hv))\,d\mu_h(v),
 \qquad a_h(\xi)=-i\xi-\widehat\mu_h(\xi).
\]
Here \(\partial\) is the column of coordinate partial derivatives. With \(b=h^{\nu-1}\),
\[
 b^{-2}\operatorname{Cov}(L_h f)
  =\int a_h(\xi)a_h(\xi)^*|\xi|^{-2s}\,d\lambda
      +O(\delta+\omega_\nu(h)),                                     \tag{2}
\]
in matrix norm, where
\[
 \omega_\nu(h)=
 \begin{cases}
 h,&2<\nu<5/2,\\
 h\log(2/h),&\nu=5/2,\\
 h^{6-2\nu},&5/2<\nu<3 .
 \end{cases}
\]
The integral is real by symmetry. If \(\mu_h\Rightarrow\mu\) on this compact set, replace \(a_h\) by \(a=-i\xi-\widehat\mu\) with an additional \(o(1)\). Indeed the moment identities and variation bound give \(|a_h|\le C\min(|\xi|^3,1+|\xi|)\) uniformly. The squared bound times the spectral weight is integrable by \(1<\nu<3\). The estimate allows arbitrarily many atoms, grouped perturbations, and the compactly supported weighted designs used for weak-limit sufficiency.

## Local heat estimates

The analytic input is [Ludewig, *Strong Short Time Asymptotics and Convolution Approximation of the Heat Kernel*, Theorem 1.1, equations (1.2)–(1.3)](https://arxiv.org/pdf/1607.05152#page=2), also [published here](https://doi.org/10.1007/s10455-018-9630-4). Its order-zero expansion applies to the scalar Laplacian on a compact subset away from the cut locus, with **any fixed number of mixed spatial derivatives of the ratio** to the leading Gaussian. We only use pairs in a uniform neighborhood of the diagonal. For the kernel \(p_\tau\) of \(e^{-\tau A}\) it gives
\[
 p_\tau(x,y)=(4\pi\tau)^{-m/2}e^{-d(x,y)^2/(4\tau)}U_\tau(x,y),
 \quad U_\tau=U_0+O_{C^k}(\tau),\quad U_0(x,x)=1,\quad 0<\tau\le1 .
\]
The factor \(e^{-\kappa^2\tau}\) is absorbed in \(U_\tau\). The diagonal value follows by integrating against a smooth cutoff supported in a normal ball and equal to one near \(x\), using the initial condition and Gaussian rescaling. Smoothness of \(d^2\) there and its first-order vanishing of the gradient on the diagonal give
\[
 |\partial_x^i\partial_y^j p_\tau|\le C_{ij}\tau^{-(m+i+j)/2}.
\]
For \(\tau\ge1\) the same derivatives are \(O(e^{-\kappa^2\tau})\) globally. Factor the semigroup at times \(1/2,\tau-1,1/2\), differentiate the two smooth outer kernels, and use the middle \(L^2\) operator norm. These estimates justify differentiating the covariance integral \(\Gamma(s)^{-1}\int_0^\infty\tau^{s-1}p_\tau\,d\tau\) through two derivatives in each argument near the diagonal, since \(\nu>2\). In particular the gradient functionals exist in mean square.

For completeness, if \((\lambda_j,\varphi_j)\) are the eigenpairs of \(A\), Parseval applied to \(p_{\tau/2}(x,\cdot)\) gives \(\sum_j e^{-\tau\lambda_j}|\varphi_j(x)|^2=p_\tau(x,x)\). Integration shows that \(x\mapsto(\lambda_j^{-s/2}\varphi_j(x))_j\) is an \(\ell^2\) feature map for the covariance. Its span is dense by orthogonality of the eigenfunctions in \(L^2\), proving the claimed exact RKHS norm. Also, the variance of an increment of a coordinate second derivative at chart distance \(d\le1\) is bounded by
\[
 C\int_0^1\tau^{\nu-3}\min(1,d^2/\tau)\,d\tau+C d^2
   =O(d^{2\nu-4}).
\]
Use the fourth derivative bound directly or difference in each argument with the sixth derivative bound. Arbitrarily high Gaussian moments give continuous versions by Kolmogorov, and integrating mean-square derivatives along coordinate lines gives a \(C^2\) version.

For the scaled kernels let
\[
 H_h(t,v,w)=h^m p_{h^2t}(F(hv),F(hw)),\qquad
 H(t,v,w)=(4\pi t)^{-m/2}e^{-|v-w|^2/(4t)}.
\]
On any fixed bounded \(v,w\) set, for any mixed derivative of total order \(k\le6\),
\[
 \begin{aligned}
 |\partial^k(H_h-H)| &\le C t^{-(m+k)/2}(\delta+h)
                       e^{-c|v-w|^2/t}, && 0<t\le1,\\
 |\partial^k(H_h-H)| &\le C t^{-(m+k)/2}(\delta+h\sqrt t),
                              && 1\le t\le h^{-2}.                 \tag{3}
 \end{aligned}
\]
To see the first bound put \(q_h=h^{-2}d(F(hv),F(hw))^2\). Taylor expansion across the diagonal writes \(q_h=(v-w)^\top B(hv,hw)(v-w)\) with smooth bounded \(B\), \(B(0,0)=g(0)\). The matrix is uniformly positive definite on the scaled set for small \(h\), differs from identity by \(O(\delta+h)\), and order \(j\ge1\) derivatives in scaled variables are \(O(h^j)\). In the Gaussian use scaled derivatives \(\sqrt t\,\partial\) and interpolate \(B\) to identity. All polynomial factors in \((v-w)/\sqrt t\) are absorbed by reducing the exponent. The amplitude \(U_{h^2t}(F(hv),F(hw))\) differs from one by \(O(h+h^2t)\) and its derivatives of order \(j\ge1\) are \(O(h^j)\). For the second bound the same scaled derivatives work since \(h\sqrt t\le1\) and \(|v-w|/\sqrt t\) is bounded. Each positive-order scaled derivative of \(B\) or the amplitude is \(O(h\sqrt t)\). This proves (3) including derivatives mixed between the two points.

## Proof of (1)

Fix an integer \(q>s\), write \(A_h=h^2 A\), \(A_0=-\sum_i\partial_i^2\) on Euclidean space, and let \(J(z)=\sqrt{\det g(z)}\). Under the rescaling, \(A_h\) acts locally as
\[
 h^2\kappa^2-J(hv)^{-1}\partial_{v_i}
      \big[J(hv)g^{ij}(hv)\partial_{v_j}\big]
\]
with repeated indices summed. The coefficients and \(J(hv)\) differ from their Euclidean versions by \(O(\delta+h)\) in every fixed \(C^k\) on the support. Thus \(A_h^qG_h\) pulls back to \(A_0^qG+O_G(\delta+h)\) with common compact support.

Define \(B_h(t)=h^{-m}\langle G_h,(1-e^{-tA_h})^q G_h\rangle\) and \(B_0(t)=\langle G,(1-e^{-tA_0})^q G\rangle\). For \(t\le1/q\) use
\[
 (1-e^{-tA_h})^q G_h
   =\int_{[0,t]^q}e^{-(t_1+\cdots+t_q)A_h} A_h^qG_h\,dt_1\cdots dt_q.
\]
The comparison of each rescaled pairing on the right with the Euclidean one costs \(O_G(\delta+h)\). Indeed its double integral uses \(G(v)\), the pulled-back \(A_h^qG_h(w)\), \(H_h(\sum t_i,v,w)\), and both Jacobians \(J(hv)J(hw)\). The Gaussian bound in (3) has bounded spatial integral uniformly at zero time. Hence \(|B_h-B_0|\le C_G(\delta+h)t^q\).

For \(1/q\le t\le h^{-2}/q\) expand the binomial and compare at times \(jt\), \(0\le j\le q\). The identity contribution uses just one Jacobian. Formula (3) gives \(|B_h-B_0|\le C_G(\delta+h+h\sqrt t)\). Above this range both terms are bounded by contraction. Integrate against \(t^{-s-1}dt\), obtaining error \(O_G(\delta+h+h^{2s})=O_G(\delta+h)\) since \(q>s>1/2\). The scalar identity
\[
 \int_0^\infty(1-e^{-tx})^q t^{-s-1}dt
    =x^s\int_0^\infty(1-e^{-t})^q t^{-s-1}dt\quad(x\ge0)
\]
has a finite positive coefficient. Spectral calculus and Plancherel now give (1), since \(h^{-m}A_h^s=h^{2\nu}A^s\).

## Proof of (2)

Apply \(r_h\) separately in the two variables, writing the resulting matrix as \(\mathcal R_h K=(r_{h,v}\otimes r_{h,w})K\). For \(L_h\) there is an extra factor \(h^{-1}\) in each variable. Changing \(\tau=h^2t\) in the covariance representation gives exactly
\[
 b^{-2}\operatorname{Cov}(L_h f)
   =\Gamma(s)^{-1}\int_0^\infty t^{s-1}\mathcal R_h H_h(t)\,dt.
\]
No coordinate volume factor enters a point evaluation. For \(0<t\le1\) bound \(\mathcal R_h\) by the derivatives through one in each argument and apply (3). The weighted error is bounded by \(C(\delta+h)t^{\nu-2}\). For \(t\ge1\), subtract the quadratic Taylor polynomials separately in each variable. Each remainder has zero derivative at its origin and is paired only with the bounded measure. The two Taylor integral remainders give
\[
 \|\mathcal R_h K\|\le C_R\max_{|i|=|j|=3}
    \|\partial_v^i\partial_w^j K\|_\infty
\]
on the supporting ball squared, with the variation bound included in \(C_R\). Thus up to \(h^{-2}\) the weighted error is bounded by \(C(\delta+h\sqrt t)t^{\nu-4}\). Its integral is \(O(\delta+\omega_\nu(h))\). Above \(h^{-2}\) the Euclidean tail integrates to \(O(h^{6-2\nu})\), and the manifold tail is bounded by
\[
 C h^{m+6}\int_{h^{-2}}^\infty t^{s-1}e^{-\kappa^2 h^2t}dt
    =O(h^{6-2\nu}).
\]
This reduces the limit to \(H\). Its Fourier multiplier \(e^{-t|\xi|^2}\) gives the integral in (2) by the Gamma identity, using nonnegativity on every real scalar contraction and symmetry under frequency reversal. The logarithm in the bound at \(\nu=5/2\) is only a bound on a remainder.

## Tilts, displacements and exact moment correction

For an ambient orthonormal \(D\times m\) frame \(E\) let \(F\) invert the local projection \(x\mapsto E^\top(x-u)\) on \(M\). If the plane projector differs from \(P_{T_uM}\) by \(\theta=o(1)\) in operator norm, the inverse function theorem and compactness of the orthonormal frame bundle give the common chart radius and smooth bounds above. In fact \(g(0)=(E^\top P_{T_uM}E)^{-1}\), so \(\delta=O(\theta^2)\). The same chart can be recentered at a nearby target by translating the projected coordinates and reducing the common radius. The tilt is then measured at the new target. In the orthonormal tangent frame \(DF(0)g(0)^{-1/2}\), the intrinsic gradient components are \(g(0)^{-1/2}\partial(f\circ F)(0)\). Apply this matrix to the **entire** residual in (2), including the stencil. This changes the scaled covariance by \(O(\delta)\). Replacing only the derivative term by the intrinsic gradient could leave an error larger than \(b\). For a covariance comparison the conversion may use the true metric.

Take fixed nodes \(t_k\) and nonzero vector weights \(c_k\) reproducing gradients of scalar quadratics. Suppose the matrix of monomial values through degree two has full row rank, as can be arranged to arbitrary accuracy in [the flat construction](GRADIENT.md). If sites within group \(k\) and the target shift by \(o(h)\), the actual projected offsets \(v_{ki}=E^\top(x_{ki}-u)/h\) satisfy \(\max_{ki}|v_{ki}-t_k|=\epsilon=o(1)\) for a stencil placed in the projected chart. The same holds for nodes specified in the corresponding orthonormal tangent frame by Taylor expansion, with an added \(O(\delta+h)\) in the offset bound. A rotation of the chosen frame rotates the limiting stencil accordingly.

Replace each monomial column by its group average at \(v_{ki}\). A fixed invertible minor stays invertible. Correct the corresponding weights by \(O(\epsilon)\) so the moment equations hold exactly, obtaining \(\mu_h=\sum_k c_{k,h} n_k^{-1}\sum_i\delta_{v_{ki}}\). The change from the original stencil in the Euclidean integral of (2) is \(O(\epsilon)\). Indeed the Fourier amplitude difference is \(O(\epsilon|\xi|^3)\) for \(|\xi|\le1\) by subtracting the common quadratic expansion and using the spatial Lipschitz bound of its remainder on the support. For \(|\xi|\ge1\) it is \(O(\epsilon(1+|\xi|))\) by the exponential difference bound. With group proportions converging to positive limits, the normalized unit-noise covariance \(n\sum_k c_{k,h}c_{k,h}^{\top}/n_k\) has the same limit as for the fixed stencil when \(n=h^{-2\nu}\).

Uniform qualitative \(o(1)\) in (1)–(2) suffices for a fixed-accuracy comparison, followed by optimization or a diagonal sequence with delayed stencil changes. No polynomial rate on the tilt or relative displacement is needed. The bounds do not give uniform control over unrestricted growing stencil radii, variation, inverse minors or test derivatives. These are deterministic kernel estimates, simultaneous over admissible configurations. Using the estimates for a posterior after adaptive queries requires conditioning on the full transcript. They do not assign an unconditional Gaussian law to a residual evaluated at a point selected from the latent path.
