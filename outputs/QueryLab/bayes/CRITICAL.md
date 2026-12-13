# Exact cloud hits in the critical window

Use the stated Gaussian torus model and write
\[
 h=T^{-1/(2\nu)},\qquad b=h^{\nu-1},\qquad N_*=T b^{-m},
 \qquad N/N_*\longrightarrow c\in(0,\infty).
\]
Let \(p_T\) denote the supremum over policies of the probability of visiting the cloud maximizer. Write \(X=\arg\max f\), \(A=-D^2 f(X)\), \(D=\det A>0\), and \(v_m=|B(0,1)|\).

**Conclusion.** Every fixed \(c\) gives
\[
 0<\liminf p_T\le\limsup p_T<1.
\]
For \(c\ge2\), both limits inferior and superior have order \((\log c)/c\), with constants depending only on the fixed model. For \(c\downarrow0\) the following bounds on misses apply, with a fixed \(K\ge1\):
\[
 K^{-1}\mathbb E e^{-K(D/c)^{2/m}}
 \le\liminf(1-p_T)\le\limsup(1-p_T)
 \le K\mathbb E e^{-(D/c)^{2/m}/K}.
 \tag{1}
\]
All statements about the dependence on \(c\) take the horizon limit first. The proof does not establish convergence of the optimal probabilities or identify a leading constant. It uses Elm's local regularity and Pine's Gaussian decomposition and pilot as inputs.

## Posterior information under the extra revelation

In Pine's decomposition, let \(z\) be the center selected using the independent residual, and reveal the residual and all Gaussian coefficients except the \(m\)-vector \(Z\) at that center. Given this revelation, write
\[
 f(y)=F(y)+U(y)^\top Z,\qquad Z\sim N(0,I).
\]
Here \(\|U\|_\infty\le C h^\nu\), \(\|D^2U\|_\infty\le C h^{\nu-2}\), and \(U(y)=a b(y-z)\) on the ball of radius \(3h\), with fixed \(a>0\). Use local Euclidean lifts. The cloud and independent learner coins are also revealed. If \(\mathcal H\) includes all these variables and then the entire adaptive transcript, Gaussian regression gives
\[
 Z\mid\mathcal H\sim N(\mu,\Sigma),\qquad
 \Sigma^{-1}=I+\sum_{t=1}^T U(y_t)U(y_t)^\top,\qquad
 \kappa I\preceq\Sigma\preceq I
 \tag{2}
\]
for fixed \(\kappa>0\). Indeed the sequential likelihood at the realized queries \(y_t\) is the product of the normal densities, and \(Th^{2\nu}=1\). Conditional Jensen gives
\(\mathbb E[|\mu|^2\mid\text{initial revelation, cloud, coins}]\le m\).
The posterior density is bounded above by a constant, and on \(|\mu|\le2\sqrt m\) bounded below at \(w\) by \(k\exp(-C|w|^2)\).

Let \(Y=\arg\max F\), choosing measurably in case of ties, \(A_F=-D^2F(Y)\), \(D_F=\det A_F\). Then
\[
 \|F-f\|_{C^2}=o_p(1),\quad |Y-X|=o_p(h),\quad
 A_F-A=o_p(1),\quad |Y-z|\le2h\ \text{with probability tending to one}.
\]
The distance claim uses the almost sure global quadratic lower gap of \(f\) and the \(O_p(h^\nu)=o_p(h^2)\) perturbation in sup norm. The center claim follows as in Pine since all bumps together are \(o_p(h^2)\) in sup norm and the selected center is within \(h\) of the residual maximizer. Also \(\sup_T\mathbb E\|D^2F\|_\infty^m<\infty\) by the perturbation bound and Gaussian supremum moments for the continuous Hessian.

For clarity about probability truncations below, one can impose on \(F\) a fixed lower bound on its quadratic gap coefficient, fixed upper bounds on \(\|A_F\|,\|A_F^{-1}\|,\|D^2F\|_\infty\), and the center claim. These events, measurable before the cloud and transcript, have probability arbitrarily close to one for sufficiently liberal bounds and large \(T\). The gap bound follows by strict local concavity and separation off a neighborhood, stable under small \(C^2\) perturbations. On \(B(Y,h)\) one can further require
\[
 \tfrac12 A_F\preceq-D^2F(x)\preceq 2 A_F,
 \tag{3}
\]
by continuity of the original Hessian, the perturbation bound and positive definiteness. Constants in (1) below are independent of truncations.

## A lower bound on misses

Use the above truncations. Put \(R^m=L\max(1,D_F/c)\) for a sufficiently large fixed \(L\). Consider the ellipsoid
\[
 E=\{u:|A_F(u-Y)|\le Rb\}.
\]
Its volume is \(v_m R^m b^m/D_F\). Call a cloud point in \(E\) isolated if its open ball of radius
\[
 \rho=(\sqrt{D_F}/(v_m N))^{1/m}
\]
in the metric \(|A_F^{1/2}(\cdot)|\) has no other cloud point. This ball has volume \(1/N\). Use local lifts, or the periodic metric defined by minimizing over all lifts.

Conditional on the revelation before the cloud, the isolated count has mean \(N|E|(1-1/N)^{N-1}\) and variance \(O(N|E|+N|E|^2)\). Indeed pairs at metric distance at most \(2\rho\) contribute at most \(C N^2|E|/N\) to the second moment. For more distant pairs the joint void factor is \((1-2/N)^{N-2}\), differing from the product by \(O(1/N)\). Thus with probability tending to one there are at least \(k c T R^m/D_F\) isolated sites, with model constant \(k>0\). Choose \(L\) so this is at least \(2T\). After all adaptive visits, at least half are still unvisited.

For **every** \(x\) within metric distance \(\rho/5\) of such an unvisited site \(u\), consider the coefficient
\[
 w(x)=-\nabla F(x)/(a b).
\]
All these neighborhoods lie in \(B(Y,h/4)\) eventually since \(b=o(h)\), \(N^{-1/m}=o(b)\), and the truncations are fixed. For these \(x\), \(|w(x)|\le C R\) with a universal model constant. In fact Taylor expansion gives \(\nabla F(x)=-A_F(x-Y)+o_p(b)\) uniformly there on the truncated sets, for fixed \(c\), by Hessian continuity. Require the remainder to be at most \(b\), an event of probability tending to one within the truncations. Then \(f_w=F+U^\top w(x)\) has its stationary point at \(x\), and (3) holds for \(f_w\) on \(B(Y,h)\) since the added term is linear there. The global gap of \(F\) off this ball is at least a fixed multiple of \(h^2\), uniformly dominating \(O(Rh^\nu)\). Consequently \(x\) is the unique global maximum of \(f_w\). The site \(u\) uniquely wins the cloud. Inside the ball, its loss is at most \((\rho/5)^2\) while rivals lose at least \((4\rho/5)^2/4\) by (3). Outside, the gap is of order at least \(h^2\), larger than \(\rho^2\).

The map \(x\mapsto w(x)\) is injective on \(B(Y,h)\) by strict concavity and its absolute Jacobian is at least \(D_F/(2ab)^m\). The disjoint neighborhoods each have volume \(5^{-m}/N\). Hence the union of coefficient vectors guaranteeing a miss has volume at least
\[
 k'\frac{c T R^m}{D_F}\frac{D_F}{N b^m}\ge k''R^m .
\]
This union may depend on the transcript, which is already fixed in (2). On \(|\mu|\le2\sqrt m\) the conditional miss probability is at least \(k_1 e^{-C_1 R^2}\). Conditional on the initial revelation and cloud that mean bound holds with probability at least \(3/4\), uniformly over policies. Integrate, let the truncations expand, and use \(D_F-D=o_p(1)\) and the bounded continuous exponential. This proves the left side of (1), including a strictly positive miss probability for every fixed \(c\).

## Many cloud points

For an upper bound on hits take \(r=(\log c/(v_m N))^{1/m}\) for \(c\ge2\). The probability no site lies within \(r\) of \(X\) is at most \(1/c\). Otherwise, a winning site has gap at most \(\|D^2 f\|_\infty r^2/2\), and thus gradient norm at most \(\|D^2 f\|_\infty r\) by the smoothness ascent inequality. With probability tending to one all winners are inside \(B(z,3h)\), by the quadratic gap and the center bound, and \(\|D^2f\|_\infty\le\|D^2F\|_\infty+1\). Thus success requires, apart from these exceptions, at least one queried site \(y\) there satisfying
\[
 |\nabla F(y)+ab Z|\le(\|D^2F\|_\infty+1)r.
\]
Union bounding under (2) and then integrating gives
\[
 p_T\le 1/c+o(1)+ C T(r/b)^m\mathbb E(1+\|D^2F\|_\infty)^m
 \le C'(\log c)/c+o(1).
\]
No conditioning on a void or curvature event is used in the posterior density bound.

For the lower bound, obtain a center \(W\) by Pine's pilot and quadratic fit, leaving at least \(\lfloor T/2\rfloor\) visits. There exist fixed \(J<\infty\) and \(0<q<1/2\) and events of probability at least \(1/2\) involving **only the path and independent noise** such that, on these events and a cloud covering event of probability tending to one,
\[
 |W-X|\le Jb,\qquad
 \text{any site within }qr\text{ of }X\text{ with no neighbor within }r
 \text{ wins.}
\]
Indeed truncate the two pathwise quadratic gap constants and choose \(q\) with \(B q^2<a_0(1-q)^2\) for lower and upper gap constants \(a_0,B\). For the center, fix bounds on these constants, on the local Hessian increments at \(X\) in a fixed sufficiently large multiple of \(h\), and on the standardized fresh interpolation noises. The errors of all attempted pilot averages can be controlled by a preassigned sequence of at most \(T\) independent standardized Gaussians with maximum at most \(\sqrt{C\log T}\). On a cloud with covering radius \(o(h)\), the pilot and fit bounds then hold uniformly over such clouds by precisely the deterministic estimates in Pine. A deterministic shrinking multiple of \(h\) suffices for the covering event since \(Nh^m/\log T\to\infty\).

Visit all sites within \((J+1)b\) of \(W\) isolated at radius \(r\), or a uniform subset of size \(\lfloor T/2\rfloor\) if necessary. The probability conditional on \(f\) of an isolated site within \(qr\) of \(X\) equals
\[
 N v_m (qr)^m(1-v_m r^m)^{N-1}\ \longrightarrow\
 q^m(\log c)/c .
\]
There is at most one such site since \(2q<1\). The count of isolated sites in \(B(X,(2J+1)b)\), divided by \(T\), converges in probability to \(v_m(2J+1)^m\). The same pair computation as above applies with void volume \((\log c)/N\) for each fixed \(c\). Thus the random subsample has inclusion probability bounded below by a fixed positive constant on the good events. The cloud covering and count failures cost \(o(1)\) for each fixed \(c\), and the path and noise event is independent of the cloud. This proves the matching lower bound. For \(0<c<2\), taking \(r=(1/(v_m N))^{1/m}\) gives the same argument with limiting isolated probability \(q^m/e>0\) and limiting count ratio \(v_m(2J+1)^m c/e\).

## A curvature-adapted visit list

To give the upper bound on misses in (1), we first justify a conditioning formula for local errors at the random maximum. For a bounded measurable functional \(\Psi\) of the whole translated path, write \(f_x(t)=f(x+t)\). Then
\[
 \mathbb E\Psi(f_X)
 =p_{\nabla f(0)}(0)\,
 \mathbb E\!\left[\det A_0\,\mathbf 1_{\{A_0\succ0,\ 0\text{ unique global maximum}\}}
               \Psi(f)\mid\nabla f(0)=0\right],
 \quad A_0=-D^2f(0).
 \tag{4}
\]
Here conditioning uses the Gaussian regression version. To derive (4), partition the torus into finitely many small patches. On each, choose one independent standard normal coefficient per coordinate of a phase-shifted first harmonic, so its derivative stays nonzero throughout the patch. This is possible by the positive equal sine and cosine variances. Write the vector of coefficients as \(V\), independent of the residual \(g\), and \(\nabla f(x)=\nabla g(x)+B(x)V\) with \(B\) invertible. For fixed \(g\), stationarity determines \(V(x)=-B(x)^{-1}\nabla g(x)\). Its absolute Jacobian at a nondegenerate maximum is \(\det(-D^2 f(x))/|\det B(x)|\) by implicit differentiation. Restrict to points \(x\) which are the unique nondegenerate global maximum for this \(V(x)\). The map is injective on this measurable set and locally invertible there. Ordinary change of variables on a countable disjoint refinement of inverse-function neighborhoods therefore integrates the Gaussian density of \(V\) over exactly the relevant coefficients. At each \(x\), the residual average with weight \(p_V(V(x))/|\det B(x)|\) is the joint density disintegration at \(\nabla f(x)=0\), by the invertible linear change in \(V\) for fixed \(g\). This agrees with Gaussian conditioning pointwise, as seen first on bounded continuous cylinder functions by continuity in the gradient value, then on the generated path sigma-field. Sum over patches and use stationarity. Degenerate or nonunique global maxima on the original left side have probability zero by assumption.

Run Pine's pilot to scale \(h/\log T\) and the final interpolation at scale \(h\), dividing \(\lfloor T/4\rfloor\) observations evenly among its \(p\) stencil sites. The pilot has cost \(o(T)\) with probability tending to one since \(\nu>2\), with the original \(T/4\) cap. The cloud covering radius is \(o_p(h/\log T)\). Thus the pilot center \(P\) satisfies \(|P-X|=o_p(h)\). Write \(\widehat B\) for the fitted Hessian, \(W\) for the vertex, and \(G_T=\widehat B(X-W)/b\) in the local lift. Then
\[
 \widehat B=-A+o_p(1),\qquad
 G_T=L_h(X)+\xi_T+o_p(1),
 \quad
 L_{h,i}(x)=
 \frac{f(x+h e_i)-f(x-h e_i)-2h\partial_i f(x)}{2h^\nu},
 \tag{5}
\]
where \(\xi_T\) is independent of the path and tends in law to \(N(0,2pI)\). To verify (5), subtract the exact Taylor quadratic at \(X\) from all stencil values. The residual has gradient \(O_p(b)\) uniformly within \(3h\) by local regularity, so shifting all sites by \(o_p(h)\) to the ideal stencil centered at \(X\) changes the residual values by \(o_p(h^\nu)\). All scaled interpolation functionals converge to the ideal ones, and the ideal gradient uses only central differences. Apply this also to preassigned fresh independent average noises. The variance of their ideal normalized central difference tends to \(2p\), since \(T h^{2\nu}=1\).

At deterministic \(0\), \(L_h(0)\) has bounded covariance, and its covariance tends to \(\sigma^2 I\) for some finite \(\sigma^2\). In fact the diagonal is the sum of
\(h^{-2\nu}\lambda_j|\sin(2\pi h j_i)-2\pi h j_i|^2\).
The corresponding Riemann integral in \(u=h j\) has weight \((2\pi|u|)^{-m-2\nu}\) times the squared multiplier. The inner and outer tails of both integral and sums are bounded by \(C\epsilon^{6-2\nu}\) inside \(\epsilon\) and \(CM^{2-2\nu}\) outside \(M\), by shell summation. Symmetry gives equal diagonals and vanishing off-diagonals. Each fixed frequency has normalized multiplier tending to zero, hence the covariance with every fixed square-integrable Gaussian linear functional of the path tends to zero by finite-frequency approximation. This includes the gradient at zero. Under its conditional law given gradient zero, the covariance limit is therefore unchanged and the vector is asymptotically independent of the path in the following precise sense. Joint convergence with each finite list of Fourier coordinates follows from Gaussianity. For a bounded continuous test of \(L_h\) the resulting product limit holds against any fixed integrable path weight by \(L^1\) approximation with bounded continuous finite-coordinate weights. The Fourier coordinates generate the path sigma-field by continuity. Applying (4), including arbitrary bounded tests of \(A\) in the weight, therefore gives
\[
 (A,G_T)\ \Rightarrow\ (A,G),\qquad
 G\sim N(0,(\sigma^2+2p)I),\quad G\ \text{independent of } A.
 \tag{6}
\]
This argument accounts for selection of the global maximum including when its curvature is small.

Visit the \(\lfloor T/2\rfloor\) sites of smallest \(|\widehat B(y-W)|\), using the minimum over lifts. Define \(t=(D/(4\cdot3^m v_m c))^{1/m}\). Except on events of probability tending to zero, on \(|G_T|<t\) the cloud winner is on the list. Indeed its distance from \(X\) is \(O_p(N^{-1/m})=o_p(b)\), and the ordering and triangle inequality force every point ranked ahead of it to satisfy \(|A(y-X)|\le 3tb\). This uses \(\widehat B=-A+o_p(1)\), tightness of \(A^{-1}\), and \(t>0\) almost surely. Conditional on the path, this last ellipsoid has binomial cloud count with mean asymptotic to \(T/4\), so the count is below the list size with probability tending to one. Neither estimated center nor estimated Hessian is used in that count. By (6),
\[
 \limsup(1-p_T)\le \mathbb E\Pr\{|G|\ge (D/(4\cdot3^m v_m c))^{1/m}\mid D\}.
\]
Gaussian tails prove the right side of (1).

A first consequence is an \(O(c^2)\) upper bound on the miss probability as \(c\downarrow0\). Under gradient conditioning \(A_0\) has a nonsingular Gaussian density on symmetric matrices bounded by \(C e^{-k\|A_0\|_F^2}\), by parity and the frequencies \(e_i,e_i+e_j\). Under this bound the mass of \(A_0\succ0,\det A_0\le u\) is \(O(u)\). For a direct proof split off the last row and column with leading block \(B\succ0\), off-diagonal vector \(B^{1/2}w\) and final diagonal \(|w|^2+s\), \(s>0\). The Jacobian is \(\sqrt{\det B}\), and \(s\le u/\det B\). Integrate \(s\) first, retaining an integrable factor \(e^{-k|w|^4}\) and the integral of \(e^{-k\|B\|_F^2}(\det B)^{-1/2}\). This last integral is finite by the same substitution once, since the new leading determinant powers cancel and \(s^{-1/2}e^{-ks^2}\) is integrable. Dimension one is immediate. Formula (4) contributes another factor \(u\), giving \(\Pr(D\le u)=O(u^2)\). Summing (1) on dyadic determinant intervals gives the stated bound.

## Separate extension on polynomial tails

The preceding argument does not use this extension. For this particular spectrum there exist \(\delta>0,\ P<\infty\) and positive constants \(k,C\) such that for \(0<u<1/2\),
\[
 k u^P\le\Pr(D\le u)\le C u^{2+\delta}.
 \tag{7}
\]
Consequently
\[
 k' c^P\le\liminf(1-p_T)\le\limsup(1-p_T)
       \le C' c^{2+\delta}\qquad(0<c<1/2).
\]
For the lower bound restrict (1) to \(D\le c\), and for the upper bound sum on \(D\le c\) and \(2^j c<D\le 2^{j+1}c\). The exact small-\(c\) exponent is unresolved.

### Upper tail estimate at small determinant

Write \(\beta=\nu-2\), \(U_0=(\nabla f(0),A_0)\) using independent matrix entries as coordinates, and condition on \(U_0=(0,B)\) for \(B\succ0\). Let \(\lambda\) be the smallest eigenvalue of \(B\), and let \(v\) be an associated unit eigenvector. Gaussian conditioning at a deterministic point makes \(v\) fixed. Consider
\[
 Y_r(v)=r^{-\nu}\left[f(rv)-f(0)-r\nabla f(0)\cdot v+
                         \tfrac12 r^2 v^\top A_0 v\right].
\]
The global maximum event at zero forces \(Y_r(v)\le\lambda/(2r^\beta)\).

The following bounds are **before** conditioning, uniform in the direction. Put \(\gamma=\tfrac12\min(3-\nu,\nu-2)>0\). For all sufficiently small \(r\le R\le1\),
\[
 k_0\le\operatorname{Var}(Y_r)\le C_0,\qquad
 |\operatorname{Cov}(Y_r,Y_R)|\le C_0(r/R)^\gamma,\qquad
 \|\operatorname{Cov}(Y_r,U_0)\|\le C_0 r^\gamma.
 \tag{8}
\]
Indeed the Fourier multiplier before normalization is
\(q(t)=e^{it}-1-it+t^2/2\) at \(t=2\pi r j\cdot v\). It is bounded by \(C\min(|t|^3,|t|^2)\). A ball of integer frequencies of radius \(1/(4r)\) centered at \(v/r\) has order \(r^{-m}\) points, with \(\operatorname{Re}q\) uniformly positive there, yielding the variance lower bound. For the covariance, split radial shells at \(1/R,1/r\). The inner contribution is \(O((r/R)^{3-\nu})\), the outer one \(O((r/R)^{\nu-2})\), and the middle one is bounded by
\[
 C r^{3-\nu}R^{2-\nu}\sum_{1/R\le n\le1/r}n^{4-2\nu}.
\]
At \(2\nu=5\) the logarithm is absorbed by the smaller exponent \(\gamma\). The same calculation with \(R=1\) and multiplier \(O(|j|^2)\) proves the last bound. Both strict endpoints \(2<\nu<3\) matter here.

Under conditioning, (8) and nonsingularity of \(U_0\) give conditional mean at most \(Cr^\gamma\|B\|_F\) in absolute value, variance bounded below by \(k_0/2\) at small scales, and conditional correlation at most \(C(r/R)^\gamma\) in absolute value. Take scales
\[
 r_j=r_0(1+\|B\|_F)^{-1/\gamma}q_*^j,\qquad j=0,1,\ldots,
 \quad r_j\ge\lambda^{1/\beta},
\]
where \(r_0\) is sufficiently small and fixed, and \(0<q_*<1\) will be fixed. After centering and standardizing, the maximum event forces each of the \(n\) resulting Gaussians to be at most a fixed \(L<\infty\). The off-diagonal absolute row sums of their correlation matrix are bounded by \(2Cq_*^\gamma/(1-q_*^\gamma)\). Choose them at most \(\epsilon\), so all eigenvalues are in \([1-\epsilon,1+\epsilon]\). Comparing the joint density to that of independent variance \(1+\epsilon\) Gaussians bounds the probability by
\[
 \left[\sqrt{\frac{1+\epsilon}{1-\epsilon}}\,
             \Phi\left(\frac{L}{\sqrt{1+\epsilon}}\right)\right]^n.
\]
The bracket is strictly below one for sufficiently small \(\epsilon>0\). The count of scales therefore gives an upper bound \(C(1+\|B\|_F)^C\lambda^\eta\) for some \(\eta>0\), also valid by enlarging \(C\) when the list is empty. This argument uses a necessary condition for the maximum, so no conditioning on a maximum has been assumed in (8).

On \(\det B\le u\), \(\lambda\le u^{1/m}\). Absorb the polynomial into the Gaussian density bound for \(B\), apply the same determinant integral as after (6), and include the determinant weight in (4). This gives the upper bound in (7) with \(\delta=\eta/m\).

### Lower tail estimate at small determinant

We construct a maximum at zero under gradient and Hessian conditioning. First we need a multiscale bound with probability at least exponential in the number of scales. Let
\[
 R(x)=f(x)-\mathbb E[f(x)\mid U_0]
\]
be the centered Gaussian regression residual, independent of \(U_0\). Its gradient and Hessian at zero vanish. For some fixed \(C_1,C_2\) and each integer \(J\ge1\), the symmetric event
\[
 \mathcal E_J=\left\{
 \sup_{|x|\le2^{-j}}\|D^2R(x)\|\le C_1 2^{-j\beta}
             \quad (j=0,\ldots,J)\right\}
 \tag{9}
\]
has probability at least \(e^{-C_2(J+1)}\). In (9) include the entire torus at \(j=0\), adjusting the constant for fixed dimension.

To check this without any independence assumption on nested neighborhoods, split the original process into independent Fourier bands \(f_k\) on \(2^k\le|l|<2^{k+1}\), \(k\ge0\), ignoring the constant mode. Write \(H_k=D^2 f_k\) and \(V_k=(\nabla f_k(0),-H_k(0))\). Then
\[
 \mathbb E|V_k|\le C2^{-k\beta},\qquad
 \mathbb E\sup_{|x|\le 2^{-j}}\|H_k(x)-H_k(0)\|
 \le C 2^{-k\beta}\min(1,2^{k-j})\sqrt{1+(k-j)_+}.
 \tag{10}
\]
For (10), the pointwise standard deviation is at most \(C2^{-k\beta}\), and for increments this is multiplied by \(C\min(1,2^k|x-y|)\), by the spectral weights. If \(k\le j\), chain from the origin with successively halved meshes starting at \(2^{-j}\). The expected maximum on level \(a\) is bounded by \(C 2^{-k\beta}2^{k-j-a}\sqrt{1+a}\). If \(k>j\), start by comparing \(O(2^{m(k-j)})\) points of a mesh of size \(2^{-k}\) to the origin and then halve. The level bound becomes \(C 2^{-k\beta}2^{-a}\sqrt{1+k-j+a}\). Summation proves (10). At \(j=0\) use a fixed containing cube of lifts. In particular these estimates ensure almost sure uniform convergence of the Hessian series by summing expectations over \(k\), with the Hessian identified by mean-square convergence and continuity.

For each \(k\), require \(|V_k|\le M a_k 2^{-k\beta}\), where \(a_k=(1+(k-J)_+)^2\). Also require all the suprema on the left in (10), for \(0\le j\le J\), to be at most
\[
 M a_k 2^{-k\beta}\min(1,2^{k-j})(1+|k-j|)^3 .
\]
By Markov and summation over \(j\), the probability of failure for band \(k\) is at most \(C/(M a_k)\). Taking \(M\) large, the first \(J+1\) independent bands all satisfy the requirements with probability at least \(2^{-J-1}\), and the independent tail does so with probability at least \(1/2\) by a union bound. On this event \(|U_0|=|\sum_k V_k|\) is uniformly bounded, and the full Hessian increments in each ball are bounded by \(C2^{-j\beta}\). Indeed \(a_k\le(1+|k-j|)^2\) when \(0\le j\le J\), and both geometric tails after factoring out \(2^{-j\beta}\) converge since \(0<\beta<1\). Subtracting the regression changes the increment bound by at most \(C2^{-j\beta}|U_0|\) by Cauchy–Schwarz and the unconditional Hessian increment bound. The Hessian of \(R\) vanishes at zero, proving (9).

Now fix a small \(\tau>0\) and condition on \(U_0=(0,B)\) with \(\tau I\preceq B\preceq2\tau I\). The conditional mean \(m_B\) has gradient zero, Hessian \(-B\) at zero and Hessian increments bounded by \(C\|B\|_F |x|^\beta\) from zero. On (9), \(g=m_B+R\) therefore satisfies
\[
 g(x)-g(0)\le-\tfrac12\tau |x|^2+C_3 |x|^\nu
 \quad\text{for }|x|\ge 2^{-J}.
 \tag{11}
\]
Use Taylor along a shortest lift and the smallest containing dyadic ball, or the whole-torus bound at large distances. Choose \(J=O(1+\log(1/\tau))\) just large enough that the Hessian increments on \(|x|\le2^{-J}\) are at most \(\tau/2\). Then \(g(x)<g(0)\) throughout this punctured inner ball.

A deterministic smooth nonpositive shift \(b_J\), vanishing in a neighborhood of zero, can enforce \(g(x)+b_J(x)<g(0)\) everywhere else while paying squared Cameron–Martin norm at most \(C_4(J+1)\). To see this, choose a nonnegative smooth cutoff supported on \(1/4<|x|<2\) and equal to one for \(1/2\le|x|\le1\). At scales \(r=2^{-j}\) for a fixed sufficiently large starting index through \(J\), add \(-C_5 r^\nu\) times this cutoff at \(x/r\) in a local chart. A fixed nonpositive smooth cutoff vanishing near zero covers the remaining outer region. Large fixed \(C_5\) gives (11) the required sign. For \(s=m/2+\nu\), each band of the shift has Sobolev norm of order \(s+t\) at most \(C r^{-t}\) for \(t=-1,0,1\), by derivative scaling and Fourier interpolation. For scales \(r'\le r\), Fourier Cauchy–Schwarz with orders \(s+1,s-1\) bounds their absolute inner product in order \(s\) by \(C r'/r\). This also applies to the fixed outer term at scale one. Sum the geometric series over pairs to get the claimed norm, since the squared order-\(s\) norm has exactly the weights \(1/\lambda_l\).

For completeness, shifting the **original** Gaussian Fourier process by \(b_J\) leaves its gradient and Hessian at zero unchanged, so its regression residual shifts by \(b_J\) too. The standard Gaussian translation formula applies since the squared norm above is finite. Equivalently the likelihood is the exponential of a centered real Gaussian linear functional of the Fourier coefficients minus half its variance \(\|b_J\|_{H^s}^2\), obtained by finite-frequency truncations converging in \(L^1\) by the uniform second-moment bound for this fixed shift. By symmetry of (9) the conditional average of the centered linear term on the event is zero. Jensen therefore gives
\[
 \Pr(R\in \mathcal E_J+b_J)
 \ge e^{-\|b_J\|_{H^s}^2/2}\Pr(R\in\mathcal E_J)
 \ge e^{-C_6(J+1)} .
\]
Here \(\mathcal E_J\) denotes the residual-path set in (9). This probability is unchanged under the conditioning since \(R\) is independent of \(U_0\). Every such path makes zero the unique global maximum for \(m_B+R\).

Finally set \(\tau=u^{1/m}/2\). The matrices \(\tau I\preceq B\preceq2\tau I\) have determinant in \([\tau^m,u]\), and their Gaussian mass under gradient conditioning is at least \(k\tau^{m(m+1)/2}\) by positivity of the density on bounded sets. In (4) multiply this bound by \(\tau^m e^{-C_6(J+1)}\) and the fixed gradient density. This is bounded below by a positive power of \(u\) times a fixed constant, giving (7) for small \(u\) and hence, by monotonicity with adjusted constants, throughout the stated interval.
