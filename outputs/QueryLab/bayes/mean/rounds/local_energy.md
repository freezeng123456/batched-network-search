# Local gradient variance for fixed designs

## Result

On the unit flat torus take positive Laplacian $\Delta$, Haar volume one, and a Gaussian field of covariance $(I+\Delta)^{-s}$ with $s=d/2+\nu$ and $2<\nu<3$. Observe function values on a fixed finite design (repetitions allowed) with independent unit Gaussian errors independent of the field. Write $V_h$ for the posterior covariance of $\nabla f(x_h)$. Both the target and the design may depend on $h\downarrow0$. Use lifts $y_i=(x_i-x_h)/h$ in the centered fundamental cube $D_h=[-1/(2h),1/(2h))^d$. Periodizing the lifted design gives the same vague limit.

Suppose $\mu_h=h^{2\nu}\sum_i\delta_{y_i}$ converges vaguely to a positive locally finite measure $\mu$ on $\mathbb R^d$, and the only polynomial of degree at most two vanishing on $\operatorname{supp}\mu$ is zero. Then
\[
 h^{2-2\nu} V_h\longrightarrow U(\mu),\qquad
 u^\top U(\mu)u=
 \sup_{0\ne g\in C_c^\infty(\mathbb R^d;\mathbb R)}
 \frac{|u\cdot\nabla g(0)|^2}{\int |\xi|^{2s}|\widehat g(\xi)|^2\,d\lambda(\xi)+\int g^2\,d\mu},
\]
where $\widehat g(\xi)=\int e^{-i\xi\cdot y}g(y)\,dy$ and $d\lambda=(2\pi)^{-d}d\xi$. The matrix is finite, positive definite and continuous for vague convergence at every such $\mu$. No bound on the mass escaping compact sets is needed.

### 1. Rescaling the posterior

In the prior RKHS let $A$ evaluate at the design and $r$ represent the directional derivative at the target. These functionals are bounded by Fourier Cauchy–Schwarz. Gaussian conditioning gives the variance
$\langle r,(I-A^*(I+AA^*)^{-1}A)r\rangle=\langle r,(I+A^*A)^{-1}r\rangle$.
Equivalently it is the squared dual norm for the RKHS energy plus squared data norm.

Put $G(y)=f(x_h+hy)=\sum_{k\in\mathbb Z^d}c_k e^{i\xi_k\cdot y}$ with $\xi_k=2\pi hk$. It follows that
\[
 h^{2-2\nu}u^\top V_hu
 =\sup_{G\ne0}
 \frac{|u\cdot\nabla G(0)|^2}{E_h(G)+\int G^2\,d\mu_h},\qquad
 E_h(G)=h^{-d}\sum_k(h^2+|\xi_k|^2)^s |c_k|^2 .
\]
The supremum runs over periodic functions of finite energy. Here $E_h$ is the original RKHS norm squared times $h^{2\nu}$ and $\nabla G(0)=h\nabla f(x_h)$.

For fixed compact smooth $g$ supported inside $D_h$, use its periodization. Then $c_k=h^d\widehat g(\xi_k)$, and the energy tends to $\|g\|_{\dot H^s}^2$ by Riemann sums and rapid decay. The data term tends to $\int g^2\,d\mu$. Taking the supremum after the limit proves the lower bound.

### 2. Compactness modulo the quadratic Taylor polynomial

Write $P_2G$ for the Taylor polynomial at zero. Introduce
\[
 K(\xi,y)=|\xi|^{-s}\big(e^{i\xi\cdot y}-1-i\xi\cdot y+(\xi\cdot y)^2/2\big),
 \qquad Jb(y)=\int b(\xi)K(\xi,y)\,d\lambda(\xi).
\]
Set $K(0,y)=0$. Use conjugate-symmetric $b\in L^2(d\lambda)$ so $Jb$ is real. For $y$ in any fixed compact set, $K$ and its $y$ derivatives through order two are bounded by a constant times
\[
 |\xi|^{3-s}\mathbf 1_{|\xi|\le1}+|\xi|^{2-s}\mathbf 1_{|\xi|>1}.
\]
This is square integrable exactly in the indicated open range of $\nu$. Thus $Jb$ is $C^2$ and $P_2Jb=0$. Every compact smooth $g$ decomposes as $P_2g+Jb$ with $b=|\xi|^s\widehat g$.

Partition frequency space into boxes of side $2\pi h$ centered at $\xi_k$. On box $k$ set $b_h=h^{-d}|\xi_k|^s c_k$ and $K_h(\xi,y)=K(\xi_k,y)$. Each box has $\lambda$-mass $h^d$. Consequently
\[
 \|b_h\|_2^2\le E_h(G_h),\qquad
 G_h(y)=P_2G_h(y)+\int b_h(\xi)K_h(\xi,y)\,d\lambda(\xi).
\]
The central box contributes zero to the remainder. Termwise differentiation through order two is justified by $s>d/2+2$. Outside the central box $|\xi_k|$ and $|\xi|$ are comparable up to dimension constants. The same integrable square bound works uniformly for $K_h$. Dominated convergence, taking the supremum over each compact set of $y$ inside the integral, gives $K_h\to K$ in $L^2(d\lambda)$ uniformly on that compact, also for the derivatives. If $b_h\rightharpoonup b$, the remainders converge in $C^2_{\mathrm{loc}}$ to $Jb$. Indeed weak convergence is uniform on compact sets of test vectors, and each derivative of $K(\cdot,y)$ is continuous in $y$ in $L^2$.

To bound $q_h=P_2G_h$, let $p(y)$ be the vector of monomials through degree two. A finite subset of $\operatorname{supp}\mu$ has spanning evaluation vectors, by the hypothesis and finite dimensionality. Choose $0\le\eta\le1$ continuous of compact support equal to one near those points. The Gram matrix $\int\eta pp^\top d\mu$ is positive definite. By vague convergence the corresponding matrices for $\mu_h$ have uniformly positive minimum eigenvalue for small $h$. When the total energy is at most one, the remainders $G_h-q_h$ are uniformly bounded on $\operatorname{supp}\eta$, so
\[
 \int\eta q_h^2\,d\mu_h\le 2+2\sup_{\operatorname{supp}\eta}|G_h-q_h|^2\int\eta\,d\mu_h.
\]
This bounds all coefficients of $q_h$. The identical argument for a single $\mu$ and compact smooth tests bounds the gradient functional by the energy norm in the definition of $U$. The squared dual norm is a quadratic form by Hilbert space completion, strictly positive for $u\ne0$ by testing a cutoff of $u\cdot y$.

Pass to a subsequence along which $q_h\to q$ coefficientwise and $b_h\rightharpoonup b$ in $L^2$. Then $G_h\to G=q+Jb$ in $C^2_{\rm loc}$ and
\[
 \|b\|_2^2+\int G^2\,d\mu
 \le\liminf_h\left(E_h(G_h)+\int G_h^2\,d\mu_h\right).
\]
For the observation term first insert any continuous compactly supported weight between zero and one. Local uniform convergence and vague convergence give convergence of that integral since masses on compacts are uniformly bounded. Exhaust space by such weights.

### 3. Recovery by compact tests

For every $G=q+Jb$ above of finite data norm we can approximate the gradient and recover the energy $\|b\|_2^2+\int G^2\,d\mu$ with compact smooth functions. Fix $0\le\chi\le1$ smooth of compact support, one near zero. Write $\chi_R(y)=\chi(y/R)$. The key estimate is
\[
 \|\chi_R Jb\|_{\dot H^s}\le C_\chi\|b\|_2 \quad(R>0).
\]
For $R=1$ split $b$ at $|\xi|=1$. For the low frequencies every derivative of $Jb_{\rm low}$ on the support of $\chi$ is bounded by $C\|b\|_2$ with a constant depending on the order. For orders zero to two this follows from Taylor subtraction. At higher orders the differentiated numerator is bounded by $|\xi|^m$ for order $m\ge3$. This controls the product in $H^{\lceil s\rceil}$. For the high frequencies take $F$ with $\widehat F=|\xi|^{-s}b_{\rm high}$. Its $H^s$ norm and its jet coefficients are bounded by $C\|b\|_2$, and $Jb_{\rm high}=F-P_2F$. Multiplication by $\chi$ is bounded on $H^s$ by Fourier convolution and Young's inequality since $(1+|\xi|)^s\widehat\chi$ is integrable. This proves the estimate at one and gives local $H^s$ regularity. For general $R$ use
\[
 Jb(Ry)=R^\nu Jb_R(y),\qquad b_R(\xi)=R^{-d/2}b(\xi/R),\qquad\|b_R\|_2=\|b\|_2 .
\]
The scaling factor cancels in the homogeneous norm.

In fact $|\xi|^s\widehat{\chi_R Jb}\to b$ strongly in $L^2(d\lambda)$. By the uniform estimate it suffices to check the dense class of smooth $b$ compactly supported away from zero. In that case $Jb=F-P_2F$ for a Schwartz $F$ with $\widehat F=|\xi|^{-s}b$. Then $\chi_R F\to F$ in the Schwartz topology and each polynomial term disappears by
\[
 \|\chi_R y^\alpha\|_{\dot H^s}=R^{|\alpha|-\nu}\|\chi y^\alpha\|_{\dot H^s}\longrightarrow0
 \quad (|\alpha|\le2).
\]
The same calculation removes $q$. Hence the homogeneous energy of $\chi_R G$ tends to $\|b\|_2^2$. Its data norm converges by dominated convergence for $G^2\,d\mu$, and the gradient at zero is unchanged. Finally mollify for each fixed $R$ by compact smooth approximate identities. Convergence in $H^s$ implies uniform convergence through two derivatives by Fourier Cauchy–Schwarz. The supports lie in a fixed compact set for that $R$, giving convergence in $L^2(\mu)$. This order of limits needs no growth condition on $\mu$.

### 4. Upper bound and continuity

Take near-maximizers with total energy one along a subsequence realizing the limsup. Section 2 gives a limit $G=q+Jb$ of energy at most one with convergent gradients. By Section 3,
\[
 |u\cdot\nabla G(0)|^2
 \le (u^\top U(\mu)u)\left(\|b\|_2^2+\int G^2\,d\mu\right).
\]
This proves the upper bound. Polarization yields matrix convergence.

For arbitrary positive locally finite $\mu_n\to\mu$ vaguely, the same compact Gram matrix ensures eventual polynomial determination. Fixed compact tests give the liminf for $U(\mu_n)$. For the limsup use compact smooth near-maximizers $g_n$ of total energy one, taking $b_n=|\xi|^s\widehat g_n$ and the fixed kernel $K$ in Section 2. The compactness and recovery arguments apply unchanged. Thus $U(\mu_n)\to U(\mu)$ in matrix norm.

The proof gives qualitative convergence for fixed $\nu$ in the open interval. The two integrability margins degenerate at opposite endpoints. It asserts no uniform error rate in $h$ or $\nu$.

### 5. Why the lift convention matters

If arbitrary representatives are allowed, the statement can fail. Take a fixed finite set of points $a_\ell$ determining quadratics, with $\lceil h^{-2\nu}\rceil$ observations at each $x_h+ha_\ell$. In addition, at each $x_h\pm h\epsilon e_j$ for all coordinate vectors $e_j$, take $\lceil h^{-2\nu}\epsilon^{-4}\rceil$ observations, with $\epsilon=h$. If only the additional observations are given shifted lifts $h^{-1}e_1\pm\epsilon e_j$, the reported vague limit is $\sum_\ell\delta_{a_\ell}$, whose $U$ is positive definite. In the actual periodic experiment every normalized test satisfies $|G_h(\pm\epsilon e_j)|\le\epsilon^2$ by periodicity and the data energy bound. Section 2 applied with just the original anchors gives a uniform Hessian bound near zero. The centered difference therefore gives $|\partial_j G_h(0)|\le C\epsilon$, and the scaled covariance tends to zero. Centered representatives or all periodic lifts prevent this omission.
