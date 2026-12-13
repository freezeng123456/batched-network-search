# Sharp posterior determinant for the gradient on a flat torus

On the unit torus of dimension \(m\ge2\) take a real centered Gaussian process with Fourier eigenvalues \((1+4\pi^2|j|^2)^{-s}\), \(s=m/2+\nu\), \(2<\nu<3\). Each reading adds independent standard normal noise. For a list \(X\) of sites, allowing repetitions, let \(\Sigma_X(y)\) be the posterior covariance of \(\nabla f(y)\). Write
\[
 h=n^{-1/(2\nu)},\qquad b=h^{\nu-1},\qquad \alpha=(\nu-1)/\nu,\qquad b^2=n^{-\alpha}.
\]

**Result.** There is a positive finite \(c_{m,\nu}\) such that
\[
 \lim_{n\to\infty}\inf_{|X|=n}\frac{(\det\Sigma_X(y))^{1/m}}{b^2}
 =\lim_{n\to\infty}\inf_{|X|=n}\frac{\operatorname{tr}\Sigma_X(y)}{m b^2}
 =c_{m,\nu}.                                                       \tag{1}
\]
The determinant itself has leading constant \(c_{m,\nu}^m\) at rate \(n^{-m\alpha}\). Either optimum forces \(\Sigma_X(y)/b^2\to c_{m,\nu} I_m\). A fixed finite stencil attains any fixed accuracy, uniformly under \(o(h)\) displacements of all sites and the target. Exact asymptotic attainment is equivalent to a particular weak limit of the rescaled empirical distribution, given in (8). It requires an increasing number of distinct sites and at least two limiting radii.

For \(D<\infty\) fixed, count at most \(Dn\) readings and at most \(p n\) outside a ball of radius \(\epsilon_n h\) about \(y\), where \(\epsilon_n\to0\) and \(0\le p\le D\). Uniformly over such lists, centers and p,
\[
 b^2\operatorname{tr}\Sigma_X(y)^{-1}
 \ \le\ \frac{m}{c_{m,\nu}}p^\alpha+o(1).
                                                                    \tag{2}
\]
In particular \((\det\Sigma_X(y))^{1/2}/b^m\ge c_{m,\nu}^{m/2}p^{-m\alpha/2}-o(1)\) uniformly on \(p\ge p_0>0\), and it diverges if \(p\to0\). For fixed \(0<p\le1\) and n total probes this penalty is sharp, by using \(\lfloor p n\rfloor\) gradient probes and placing the rest at the target. The count bound still applies if the ball center shifts by \(o(h)\).

These statements apply pathwise to the covariance kernel in an adaptive experiment with the complete transcript, independent learner coins and any independent cloud conditioned on. Given these, the observation likelihood is the product of the successive Gaussian likelihoods at the realized sites. A data-measurable y can be substituted after conditioning. This gives no Gaussian claim for the gradient at a latent location selected using the unknown path.

## Variational constant

On \(\mathbb R^m\) use \(\widehat G(\xi)=\int e^{-i x\cdot\xi}G(x)\,dx\), \(d\lambda=d\xi/(2\pi)^m\), and \(\|G\|_{\dot H^a}^2=\int |\xi|^{2a}|\widehat G(\xi)|^2d\lambda\). Vector absolute values are Euclidean. Negative norms require the distributional transform to be a function of finite displayed norm. Let \(D_0=-\nabla\delta_0\) act on vector tests by \(D_0(G)=\operatorname{div}G(0)\), with transform \(-i\xi\). Then
\[
 \begin{aligned}
 K:=m c_{m,\nu}
 &=\sup_{G\in C_c^\infty(\mathbb R^m;\mathbb R^m),\,G\ne0}
 \frac{|\operatorname{div}G(0)|^2}{\|G\|_\infty^2+\|G\|_{\dot H^s}^2}\\
 &=\min_{\mu}\{\|\mu\|_{\rm TV}^2+\|D_0-\mu\|_{\dot H^{-s}}^2\}\\
 &=\inf_{\{t_k,c_k\}}\left\{\left(\sum_k|c_k|\right)^2+
 \int\frac{|-i\xi-\sum_k c_k e^{-i t_k\cdot\xi}|^2}{|\xi|^{m+2\nu}}d\lambda\right\}.
                                                                    \tag{3}
 \end{aligned}
\]
Here \(\mu\) ranges over finite real vector measures with Euclidean total variation. The last infimum runs over finite sets of distinct \(t_k\in\mathbb R^m\) and vector coefficients satisfying
\[
 \sum_k c_k=0,\qquad \sum_k c_k t_k^\top=I_m,\qquad
 \sum_k c_k t_{k,i}t_{k,j}=0\quad(1\le i,j\le m).                    \tag{4}
\]
These reproduce gradients of all scalar quadratics. A central pair \(\pm e_i\) with weights \(\pm e_i/2\) for each coordinate gives a finite objective. Indeed the residual amplitude is \(O(|\xi|^3)\) at zero and \(O(|\xi|)\) at infinity, giving radial powers \(5-2\nu>-1\) and \(1-2\nu<-1\) after integration over directions. The same bounds hold for any fixed stencil satisfying (4).

Pairing any finite-objective measure and its residual against G gives the upper bound on the supremum by Cauchy–Schwarz. A cutoff of \(G(x)=x\) gives positivity. To get equality, isometrically extend the divergence functional on
\[
 G\longmapsto(G,|\xi|^s\widehat G)
 \ \in\ C_0(\mathbb R^m;\mathbb R^m)\oplus_2
         L^2_{\rm sym}(d\lambda;\mathbb C^m)
\]
by real Hahn–Banach. The Hilbert factor consists of conjugate-symmetric functions over the reals. Representation gives a vector measure \(\mu\) and a vector function \(v\) with \(\|\mu\|_{\rm TV}^2+\|v\|_2^2=K\). The measure norm is Euclidean variation by duality with the supremum of the pointwise Euclidean norm. The residual has transform \(|\xi|^s v\), since this tempered distribution represents the residual on every compact smooth test. This identifies the entire distribution, including at frequency zero. Strict convexity of the residual squared norm on distinct feasible measures gives uniqueness of the minimizer \(\mu_*\). Finite approximation is proved below.

## From vector tests to a bound on precision

For any real periodic smooth g, Gaussian regression and Cauchy–Schwarz give
\[
 (\nabla g(y))^\top\Sigma_X(y)^{-1}\nabla g(y)
    \le\|g\|_{H^s(\mathbb T^m)}^2+\sum_{x\in X}|g(x)|^2,              \tag{5}
\]
where the periodic norm uses the inverse eigenvalues. Indeed for estimating \(u\cdot\nabla f(y)\) by \(\sum a_iY_i\), the squared error in expectation is the sum of the squared prior dual norm of \(u\cdot\nabla_y-\sum a_i\delta_{x_i}\) and \(\sum a_i^2\). Pair with \((g,(g(x_i))_i)\) and minimize the error over a. This bounds \((u\cdot\nabla g(y))^2\) by \(u^\top\Sigma_X(y)u\) times the right hand side. Arbitrary gradients are possible, so \(\Sigma_X(y)\) is positive definite. Optimizing over u gives (5).

Average G over the signed permutation matrices P using \(G(x)\mapsto P^\top G(Px)\). Both norms in (3) contract, and divergence at zero is unchanged. The averaged test is odd and its Jacobian at zero is \(d I_m\) with \(m d=\operatorname{div}G(0)\). Sign flips kill the off-diagonal entries and permutations equalize the diagonal. It suffices to use these tests with \(d\ne0\).

Apply (5) to each component of the periodization of \(G((x-y)/h)\) and sum. For fixed G the translated copies have disjoint supports for large n. With \(\xi_j=2\pi h j\), the sum of the periodic squared norms divided by n is
\[
 h^m\sum_{j\in\mathbb Z^m}(h^2+|\xi_j|^2)^s |\widehat G(\xi_j)|^2
 \ \longrightarrow\ \|G\|_{\dot H^s}^2
\]
by rapid decay. Inside the ball in (2) the site contribution divided by n is bounded by \(D\sup_{|t|\le\epsilon_n}|G(t)|^2=o(1)\), by oddness. Thus
\[
 b^2 d^2\operatorname{tr}\Sigma_X(y)^{-1}
 \le \|G\|_{\dot H^s}^2+p\|G\|_\infty^2+o(1).
\]
For fixed \(p>0\) use \(G(\cdot/a)\) with \(a=p^{-1/(2\nu)}\). The derivative scales by \(a^{-1}\), the squared seminorm by \(a^{-2\nu}\). Taking the infimum of the resulting right side divided by the squared derivative gives \(p^\alpha m^2/K\). At \(p=0\) use any positive upper bound on p and let it decrease to zero. Subsequence compactness of \([0,D]\) proves uniformity, since the fixed-test bound passes to any limit of p before optimizing. More generally, if at most \((p+o(1))n\) sites lie in each fixed annulus \(\delta h\le |x-y|\le Rh\), use R covering the test support and then send \(\delta\) to zero to obtain the same asymptotic bound.

For \(S=\Sigma_X(y)/b^2\),
\[
 \frac{m}{\operatorname{tr} S^{-1}}\ \le\ (\det S)^{1/m}
 \le\ \frac{\operatorname{tr}S}{m}.                                 \tag{6}
\]
This proves both lower bounds in (1) and the count penalty. If either optimum is attained asymptotically, the eigenvalues of \(S^{-1}\) have bounded sum and product tending to \(c_{m,\nu}^{-m}\). Equality in the arithmetic-geometric mean inequality on each subsequential limit forces \(S\to c_{m,\nu} I_m\).

## Attainment and perturbations

For a finite stencil satisfying (4) discard zero coefficients and let \(V=\sum_k|c_k|\). Choose integer group sizes \(n_k\) summing to n with \(n_k/n\to |c_k|/V\). Sample at \(y+h t_k\) modulo the torus and use the vector estimator \(h^{-1}\sum_k c_k\overline Y_k\). Its total mean squared error bounds the posterior trace from above for fixed sites and target. After division by \(b^2\) the noise term is \(n\sum_k |c_k|^2/n_k\to V^2\) and the prior term is
\[
 h^m\sum_{j\in\mathbb Z^m}(h^2+|\xi_j|^2)^{-s}
       \left|-i\xi_j-\sum_k c_k e^{-i t_k\cdot\xi_j}\right|^2.
\]
The zero term vanishes. The bounds following (4) and lattice shell counting give \(O(\delta^{6-2\nu})\) for the sum inside radius \(\delta<1\) and \(O(R^{2-2\nu})\) beyond \(R>1\), uniformly for small h. On compact annuli use ordinary Riemann convergence. This proves the upper bound in (1) via (3) and (6).

One may ensure the active nodes span evaluation of all monomials through degree two. A unisolvent set U is \(0,e_i,2e_i,e_i+e_j\) for \(i<j\), using all i in the single-index terms. A quadratic vanishing there has all coefficients zero by axis restrictions and then the cross terms. Translate U away from all existing sites. Choose a vector v so the four translates \(U+r v\), \(r=0,1,2,3\), are mutually disjoint and disjoint from the old sites. Add coefficients \(\eta(-1)^r{3\choose r}e_1\) at each node of translate r. The third differences annihilate quadratics, and the objective change tends to zero as \(\eta\downarrow0\).

Fix any such stencil. Suppose \(x_{ki}=z+h t_k+o(h)\) uniformly over all observations in all groups and \(y=z+o(h)\). Use local lifts \(u_{ki}=(x_{ki}-y)/h=t_k+o(1)\). Replace the monomial evaluation columns by group averages of these columns at the \(u_{ki}\). The minor on U converges to an invertible matrix. For each output coordinate, adjust just the weights on U by \(o(1)\) so that the group averages reproduce the gradients at zero of all quadratics exactly. This preserves the noise limit. In the prior term the exponentials are now group averages with the new weights. The same two amplitude bounds hold uniformly by the exact moment equations and bounded scaled offsets. Uniform convergence on compact annuli finishes the proof. This argument is a deterministic comparison of covariance kernels for each realized configuration.

For any prescribed displacement tolerances \(\epsilon_n h\) with \(\epsilon_n\to0\), choose successive stencils with errors decreasing to zero, delaying each switch until the corresponding rounding and displacement errors are uniformly small at all later sample sizes. This gives one attaining sequence and can ensure the largest physical offset tends to zero. At fixed accuracy the same stencil works for every vanishing relative displacement sequence.

## Finite approximation in (3)

Here is the multivariate cutoff argument, included because weak approximation alone can leave an infinite low-frequency cost. For multi-indices \(|\gamma|\le2\), let \(\beta_\gamma\) be finite scalar measures on U dual to the monomials \(x^\kappa\), so \(\int x^\kappa\,d\beta_\gamma=\mathbf1_{\gamma=\kappa}\). Write \(\beta_{\gamma,R}\) for their pushforwards by \(x\mapsto Rx\). Take \(0\le\chi\le1\) compact smooth and equal to one near zero. For a vector distribution r of finite \(\dot H^{-s}\) norm define
\[
 d_{\gamma,R}=\langle r,\chi(x/R)(x/R)^\gamma\rangle,\qquad
 T_R r=\chi(x/R)r-\sum_{|\gamma|\le2}d_{\gamma,R}\beta_{\gamma,R}.
\]
The result has compact support and zero moments through degree two. Duality gives \(|d_{\gamma,R}|\le C R^{-\nu}\|r\|_{\dot H^{-s}}\).

The \(T_R\) are uniformly bounded on \(\dot H^{-s}\). Pushforward \(S_R\) by \(x\mapsto x/R\) scales the norm by \(R^{-\nu}\) and \(T_R=S_R^{-1}T_1 S_R\), so only \(T_1\) needs checking. For \(|\xi|\le1\) its Fourier transform pairs r against
\[
 \chi(x)\left(e^{-ix\cdot\xi}-\sum_{|\gamma|\le2}x^\gamma\widehat\beta_\gamma(\xi)\right).
\]
All Taylor coefficients in \(\xi\) through degree two vanish. The test has \(\dot H^s\) norm \(O(|\xi|^3)\) by Taylor's theorem, since its third frequency derivatives are uniformly smooth on fixed compact spatial support. The low-frequency squared bound therefore uses \(\int_0^1 t^{5-2\nu}\,dt<\infty\). At high frequencies the correction terms are bounded by their variations and coefficient estimates. For the cutoff term, \(\langle\xi\rangle^{-s}\le C\langle\xi-\eta\rangle^s\langle\eta\rangle^{-s}\), where \(\langle x\rangle=(1+|x|^2)^{1/2}\). Young's inequality for convolution bounds the inhomogeneous \(H^{-s}\) norm of \(\chi r\) by \(C\|\langle\cdot\rangle^s\widehat\chi\|_1\|r\|_{\dot H^{-s}}\), which suffices there.

Also \(T_Rr\to r\) in norm as \(R\to\infty\). First take r with smooth Fourier transform compactly supported away from zero. These are dense by truncation to annuli and smooth approximation. Such r are Schwartz with every moment zero. Thus \(d_{\gamma,R}\) decay faster than any inverse power of R and \(\int (1+|x|^3)d|T_Rr-r|\to0\). The difference has zero moments through degree two, so its Fourier transform is \(o(1)\min(|\xi|^3,1)\) by Taylor's theorem and variation. Integration gives norm convergence. The uniform operator bound extends this to every r.

Apply this result to \(r=D_0-\mu_*\). Since \(\chi(x/R)D_0=D_0\), write \(T_Rr=D_0-\mu_R\) with \(\mu_R=\chi(x/R)\mu_*+\sum d_{\gamma,R}\beta_{\gamma,R}\). Then \(\mu_R\) has the moments in (4), compact support and variation at most \(\|\mu_*\|_{\rm TV}+O(R^{-\nu})\). For fixed R push \(\mu_R\) to a finite mesh and restore these moments with the dual atoms \(\beta_{\gamma,R}\). Pushforward contracts Euclidean variation, and the restoration coefficients vanish as the mesh shrinks. The difference from \(\mu_R\) converges weakly to zero with bounded variation on a fixed compact set and moments zero through degree two. Its transform is bounded by \(C_R\min(|\xi|^3,1)\). Dominated convergence finishes (3).

## What a determinant-optimal design must look like

First the minimizing measure has an exact cost split,
\[
 A_*=\|\mu_*\|_{\rm TV}^2=\alpha K,\qquad
 B_*=\|D_0-\mu_*\|_{\dot H^{-s}}^2=K/\nu.
\]
Indeed multiplying the pushforward under \(x\mapsto ax\) by \(a^{-1}\) changes the objective to \(a^{-2}A_*+a^{2\nu-2}B_*\). Differentiate at \(a=1\).

**A fixed exclusion radius.** There exists \(\rho>0\) depending only on \(m,\nu\) such that, if at least \(\theta n\) of n readings are at distances \(\le\rho h\) from y, then
\[
 \limsup b^2\operatorname{tr}\Sigma_X(y)^{-1}
 \ \le\ \frac{m^2}{K}\left(1-\frac34\alpha\theta\right).               \tag{7}
\]
To see this, take symmetrized maximizing tests \(G_\ell\) in (3) with sum of squared norms one. Pairing against \(\mu_*\) and its residual gives
\[
 |\operatorname{div}G_\ell(0)|\le
 \sqrt{A_*}\|G_\ell\|_\infty+\sqrt{B_*}\|G_\ell\|_{\dot H^s}\le\sqrt K.
\]
Both extremes tend to equality, so \(\|G_\ell\|_\infty^2\to A_*/K=\alpha\). Their Lipschitz constants are uniformly bounded by some L. Indeed split at a smooth compact Fourier cutoff equal to one on the unit ball. The low-pass derivative is bounded by the supremum norm times the integrable derivative kernel norm. For the remainder apply Cauchy–Schwarz using \(\int_{|\xi|\ge1}|\xi|^{2-2s}d\lambda<\infty\). Since the tests vanish at zero, for \(\rho=\sqrt\alpha/(2L)\) their squared norms inside this ball are at most \(\alpha/4\). In the proof of (2) bound the normalized site cost by \((1-\theta)\|G_\ell\|_\infty^2+\theta\alpha/4\) for large \(\ell\). Let n tend to infinity first, then \(\ell\), proving (7). In particular even this fixed-radius ball receives a vanishing fraction of the readings under asymptotic optimality.

**Unique limiting distribution.** In centered torus lifts let \(t_i=(x_i-y)/h\). Along any asymptotically determinant-optimal sequence,
\[
 \frac1n\sum_{i=1}^n\delta_{t_i}\ \Longrightarrow
       \frac{|\mu_*|}{\|\mu_*\|_{\rm TV}}.                             \tag{8}
\]
The same holds under trace optimality. To prove this use the vector regression weights \(a_i\) at each fixed design. Put \(c_i=h a_i\), \(\mu_n=\sum_i c_i\delta_{t_i}\), \(\rho_n=\sum_i|c_i|\delta_{t_i}\). The scaled posterior trace equals \(A_n+B_n\) with \(A_n=n\sum_i|c_i|^2\) from noise and \(B_n\) the scaled prior error. By (6) and the equality case proved above, \(A_n+B_n\to K\). From any subsequence extract limits \(A,B\) of these costs and weak-star limits \(\mu,\rho'\) of the measures on \(C_0\), possible by \(\rho_n(\mathbb R^m)\le\sqrt{A_n}\) and separability. Then \(|\mu|\le\rho'\) and \(\rho'(\mathbb R^m)\le\sqrt A\).

For any compact smooth vector G, pair the prior errors with the periodized components as in (5), without the noise terms. Multiplying by h and using \(h b\sqrt n=1\) gives in the limit
\[
 |D_0(G)-\mu(G)|\le\sqrt B\,\|G\|_{\dot H^s}.
\]
The Hilbert representation in (3) now gives \(\|D_0-\mu\|_{\dot H^{-s}}^2\le B\). Hence \(K\le\|\mu\|_{\rm TV}^2+\|D_0-\mu\|_{\dot H^{-s}}^2\le A+B=K\). Uniqueness forces \(\mu=\mu_*\), \(\rho'=|\mu_*|\), \(A=A_*\). Thus \(\sum_i|c_i|\to\sqrt{A_*}>0\) and no variation mass escapes. Weak-star convergence of these positive measures upgrades to weak convergence. Finally
\[
 \sum_i\left||c_i|-\frac1n\sum_j|c_j|\right|
 \ \le\ \sqrt{A_n-\left(\sum_i|c_i|\right)^2}\longrightarrow0.
\]
This proves (8) on every extracted subsequence.

The Euclidean objective in (3) is invariant under pushing the measure forward by an orthogonal matrix and rotating its vector values by the same matrix. Uniqueness makes \(|\mu_*|\) rotationally invariant. Its mass in the open ball of radius \(\rho\) is zero by (7), (8) and existence of an attaining sequence. Every nonzero point has infinitely many rotated copies for \(m\ge2\), so the limiting probability has no atoms. Consequently no fixed bound on the number of distinct probe sites can attain the limiting optimum, even with arbitrary shifts of all the nodes and reallocation of counts as n varies. Indeed a nonatomic probability gives positive mass to arbitrarily many disjoint open sets. This still permits approximation to any fixed accuracy by finitely many nodes.

## The limiting distribution also suffices

In fact (8) is an **if and only if** criterion for either optimum in (1). In particular any attaining sequence remains optimal under arbitrary \(o(h)\) shifts of target and sites and arbitrary relocation of \(o(n)\) observations. Offsets always use centered lifts. Weak convergence implies tightness, so possible lift discontinuities far from the target do not affect this conclusion.

**At least two radii.** Put \(r_*=D_0-\mu_*\). Choose the signs of the normalized tests above for positive divergence and put \(F_\ell=\sqrt K G_\ell\). The gap in the dual bound gives
\[
 \big\||\xi|^s\widehat F_\ell-|\xi|^{-s}\widehat r_*\big\|_{L^2(d\lambda)}^2
 \le 2K-2\operatorname{div}F_\ell(0)\longrightarrow0 .
\]
Indeed expanding the square leaves the nonnegative gap
\(\|F_\ell\|_\infty^2+\|\mu_*\|_{\rm TV}^2-2\mu_*(F_\ell)\).
Take a real Schwartz vector test g with smooth Fourier transform supported on a compact annulus. Pair this limit with the weighted transform of \(g_R(x)=g(x/R)\). Plancherel and the uniform supremum bound give
\[
 |\langle r_*,g_R\rangle|
 =\left|\lim_{\ell}\int F_\ell(x)\cdot(-\Delta)^s g_R(x)\,dx\right|
 \le \sqrt K\,R^{-2\nu}\|(-\Delta)^s g\|_1 .                         \tag{9}
\]
The multiplier \(|\xi|^{2s}\) preserves smoothness on the annulus. If \(\mu_*\) has compact support, Taylor expansion at zero therefore forces \(r_*\) to annihilate every polynomial of degree strictly below \(2\nu\). Indeed the derivatives of g at zero through any fixed order can be prescribed freely. A nonzero relation would give a nonzero polynomial vanishing on the open annulus by Fourier duality, using complexification if necessary.

In particular support on a sphere of radius \(a>0\) is impossible. Testing against \(x\) gives \(\int x\cdot d\mu_*=m\), whereas testing against \(x|x|^2\) would require \(a^2m=0\). When \(\nu>5/2\), even two radii \(a,d>0\) are impossible by testing \(x(|x|^2-a^2)(|x|^2-d^2)\). By rotation invariance and (7), the support of \(P=|\mu_*|/\|\mu_*\|_{\rm TV}\) thus contains at least two complete spheres of distinct positive radii. No nonzero quadratic vanishes on both. Opposite points eliminate the linear term, then the quadratic form is constant on unit directions, and comparing the two radii kills both remaining terms.

**Moment corrections supported by P.** There are compactly supported scalar measures \(\gamma_\kappa=\psi_\kappa P\), with \(\psi_\kappa\) continuous and compactly supported, dual to all monomials through degree two. Indeed take the Gram matrix of these monomials under P times a nonnegative continuous compact cutoff equal to one near the two spheres. It is positive definite by the preceding paragraph. Applying its inverse to the cutoff monomials gives the functions \(\psi_\kappa\).

Write \(\mu_*=w_*P\) so \(|w_*|=\|\mu_*\|_{\rm TV}\) almost everywhere. We claim there are compact continuous vector weights w reproducing (4) under P with
\[
 \int |w|^2\,dP+\|D_0-wP\|_{\dot H^{-s}}^2
\]
arbitrarily close to K. First form
\[
 w_R(x)=\chi(x/R) w_*(x)+
 \sum_{|\kappa|\le2} R^{|\kappa|}d_{\kappa,R}(r_*)\,\psi_\kappa(x).
\]
These weights restore the correct unscaled moments, and \(w_R\to w_*\) in \(L^2(P)\) since \(\nu>2\). To bound the residual error, note that \(d_{\kappa,R}(r_*)=o(R^{-\nu})\) by the uniform coefficient estimate and density of Schwartz inputs with Fourier support away from zero. Moreover
\[
 \big\|\beta_{\kappa,R}-R^{|\kappa|}\gamma_\kappa\big\|_{\dot H^{-s}}
 \le C R^\nu\quad (R\ge1).
\]
For this apply \(S_R\) and check a uniform bound. The difference after scaling has moments zero through degree two and uniformly bounded absolute third moment, hence transform \(O(|\xi|^3)\) at zero. At infinity its transform is \(O(1+|\xi|^2)\), since \(\widehat\gamma_\kappa(\eta)=O(|\eta|^{|\kappa|})\) globally by vanishing lower moments and bounded variation. Both powers are integrable after squaring with the weight, by \(2<\nu<3\). Comparing with \(T_Rr_*\) now proves \(D_0-w_R P\to r_*\) in norm. For fixed R approximate \(w_R\) by continuous vector weights in \(L^2(P)\) on a common compact support, using density and a cutoff. Restore the vanishing moment discrepancies with \(\psi_\kappa\). Errors have vanishing variation and zero moments through degree two on a common compact set, giving convergence in \(\dot H^{-s}\) exactly as for the finite mesh.

**Implementation under weak convergence.** Suppose \(P_n=n^{-1}\sum_i\delta_{t_i}\Rightarrow P\). Fix such a w. The moment matrix \(\int x^\ell\psi_\kappa(x)\,dP_n(x)\) for \(|\ell|,|\kappa|\le2\) tends to the identity. Thus one can add linear combinations of the \(\psi_\kappa\) with vector coefficients \(o(1)\) to obtain \(w_n\) reproducing (4) exactly under \(P_n\). Estimate with coefficients \(w_n(t_i)/(nh)\) for the individual readings. The scaled noise cost tends to \(\int |w|^2\,dP\). The prior term uses the transform of \(w_n P_n\), converging uniformly on compact frequency sets to that of \(wP\) by weak convergence and common compact support of the weights. The low and high frequency bounds in the attainment proof are uniform by exact moments and bounded support and variation. This gives the claimed limiting upper bound on trace upon taking successively more accurate w, proving sufficiency by (6).
