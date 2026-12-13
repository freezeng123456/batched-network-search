# Posterior probabilities for the best cloud site on a flat torus

## Claim

On the unit torus \(\mathbb T^m\) of fixed dimension \(m\ge2\), let \(f\) be the periodic stationary Matérn process of smoothness \(\nu>2\). We use its \(C^2\) paths and assume an almost surely unique maximizer \(W\) with \(A=-\nabla^2f(W)\succ0\). The \(N=N_T\) sites \(X_i\) are iid uniform, independent of \(f\). Let \(\mathcal D\) include the cloud, independent learner coins and the transcript of \(T\) sequential value readings with fresh independent unit Gaussian noise. Locations may use the cloud, coins and previous readings. Write
\[
 \mu=E[f\mid\mathcal D],\quad R=f-\mu,\quad
 w=\arg\max\mu,\quad \widehat A=-\nabla^2\mu(w),\qquad
 S=\operatorname{Cov}(\nabla R(w)\mid\mathcal D).
\]
Use measurable maximizers, breaking cloud ties by index. Assume
\[
 \|R\|_{C^2}=o_P(1),\qquad
 \|S\|/b^2=O_P(1),\qquad b^2\|S^{-1}\|=O_P(1),
 \qquad b=b_T\downarrow0,\qquad Nb^m\to\infty .
\]
Here matrix norms are operator norms. Posterior \(C^2\) contraction around the truth also gives the first assumption. Indeed, given \(\mathcal D\), an independent posterior draw minus the truth has the law of \(\sqrt2 R\) by conditional Gaussianity.

For a positive definite \(M\), use the periodic distance
\[
 d_M(x,u)^2=\min_{k\in\mathbb Z^m}(x-u+k)^\top M(x-u+k).
\]
Write \(J_M(x)=\arg\min_i d_M(x,X_i)\) and \(V_i(M)=J_M^{-1}(i)\). Define the wrapped Gaussian and the true winning index by
\[
 G=\mathcal N_{\mathbb T^m}(w,\widehat A^{-1}S\widehat A^{-1}),\qquad
 I=\arg\max_i f(X_i).
\]
On exceptional data where the fitted maximizer is nonunique or \(\widehat A\) is not positive definite, set \(\widehat A=\mathrm{Id}\) for all formulas below. Then
\[
 \boxed{\displaystyle
 E\!\left[\frac12\sum_{i=1}^N
   \left|\Pr(I=i\mid\mathcal D)-G(V_i(\widehat A))\right|\right]\ \longrightarrow\ 0 .}
 \tag{1}
\]
This implies convergence in probability for the posterior conditional on the realized cloud and transcript. It covers each sequence of adaptive policies satisfying the assumptions. For (1) alone the cloud condition can be weakened to \(N\to\infty\), and the scale conditions to tightness of \(\|S\|\|S^{-1}\|\) with \(S\succ0\). There is no assertion for every deterministic dataset.

## 1. Gaussian regression at the fitted maximizer

Given the cloud and coins, the likelihood at a realized transcript is the product of the Gaussian observation densities at its realized locations. Each choice used only information available before the corresponding fresh noise. Thus Gaussian conditioning at those fixed locations gives the conditional law given the entire transcript. This argument does not condition on the sequence of locations in isolation. Positive noise and positive prior variance in every directional derivative imply \(S\succ0\) at each finite \(T\). For a fixed design, exact linear recovery of a derivative from noisy values would force every coefficient of the independent noises to vanish.

Let \(B=S^{1/2}\) be the symmetric square root and put
\[
 Z=B^{-1}\nabla R(w),\qquad q_j(x)=E[R(x) Z_j\mid\mathcal D],\qquad
 H=R-\sum_{j=1}^m q_j Z_j,\qquad Q(x)=[\nabla q_1(x),\ldots,\nabla q_m(x)] .
\]
Given \(\mathcal D\), the vector \(Z\) is standard normal independent of \(H\), \(Q(w)=B\), and \(\nabla H(w)=0\). These are Gaussian regression identities. Derivatives follow by mean-square limits of difference quotients, since centered Gaussian differences converging to zero in probability converge in mean square. Continuity of the derivative fields gives continuity of their covariances by the same argument. Independence extends to the process by separability.

In the \(C^2\) norm take the maximum over coordinate derivatives through order two, including order zero. For each \(\epsilon>0\), \(\Pr(\|R\|_{C^2}>\epsilon\mid\mathcal D)\to0\) in \(L^1\). When this tail is below \(2\Phi(-1)\), every pointwise posterior standard deviation of those derivatives is at most \(\epsilon\). Conditional Cauchy–Schwarz therefore gives
\[
 \max_j\|q_j\|_{C^2}=o_P(1),\qquad
 \|B\|=o_P(1),\qquad \|H\|_{C^2}=o_P(1).
\]
In particular the small regression functions require no rate for contraction of the Hessian.

## 2. Total variation for the continuous maximizer

Fix \(0<L<\infty\). Given \((\mathcal D,H)\), for \(z\in\mathbb R^m\) define
\[
 F_z=\mu+H+\sum_j q_j z_j,\qquad Y(z)=\arg\max F_z .
\]
Under the joint coupling \(F_Z=f\). Restrict all suprema over \(z\) to \(|z|\le L\). Then \(\sup_z\|F_z-f\|_{C^2}=o_P(1)\). With probability tending to one \(w\) and every \(Y(z)\) on this ball are unique and lie in a common chart where the corresponding objectives are strictly concave. Indeed for arbitrarily small failure probability choose deterministic \(0<r<1/8\), \(c,\eta>0\) such that on the complementary event
\[
 -\nabla^2f\succeq 2c\,\mathrm{Id}\ \text{on }B(W,2r),\qquad
 f(W)-\sup_{d(x,W)\ge r/2}f(x)>3\eta ,
\]
where \(d\) denotes ordinary torus distance. This follows from continuity, nondegeneracy and uniqueness under the fixed law. Uniformly small \(C^2\) errors place all maxima in \(B(W,r/2)\) and retain curvature \(c\) there. Taking \(r\) arbitrarily small gives \(w\to W\) in distance and \(\widehat A-A=o_P(1)\). The fitted matrix and its inverse are tight.

Use the short lift \(y(z)=Y(z)-w\). Since \(\nabla F_z(w)=Bz\), strong concavity gives \(y(0)=0\) and \(\sup_z|y(z)|\le L\|B\|/c\) on the preceding event. The implicit function theorem gives
\[
 D y(z)=C_z^{-1}Q(Y(z)),\qquad C_z=-\nabla^2 F_z(Y(z)).
\]
Local branches agree by uniqueness and continuity of the maximizer. Uniformly on the ball,
\[
 \sup_z\|C_z-\widehat A\|=o_P(1),\qquad
 \sup_z\|Q(Y(z))-B\|=o_P(\|B\|).
\]
The first estimate uses the uniform errors and the modulus of continuity of \(\nabla^2 f\) at \(O_P(\|B\|)\), which vanishes in probability under the fixed path law. The second uses \(\sup_z |y(z)|/\|B\|=O_P(1)\) and the small second derivatives of \(q_j\). Also \(\sup_z\|C_z^{-1}\|=O_P(1)\).

Set \(U(z)=B^{-1}\widehat A\,y(z)\). In this order of factors,
\[
 DU(z)-\mathrm{Id}
 =B^{-1}(\widehat A-C_z)C_z^{-1}Q(Y(z))
    + B^{-1}(Q(Y(z))-B).
\]
Tightness of \(\|B^{-1}\|\|B\|\) gives
\[
 \sup_z\|DU(z)-\mathrm{Id}\|+\sup_z|U(z)-z|=o_P(1).
\]
The second term follows by integration from zero. When the derivative error is below \(1/2\), integrating on segments in the convex ball gives \(|U(z)-U(z')|\ge |z-z'|/2\). Thus \(U\) is injective with nonsingular derivative.

For the conditional argument take the good event defined entirely by \((\mathcal D,H)\). Require unique nondegenerate maxima for \(\mu\) and all \(F_z\) on the parameter ball, lifts shorter than \(1/4\), \(y(0)=0\), and the derivative error below \(1/2\). These conditions are measurable by compactness and continuity on the set of stable maximizers. The preceding estimates give probability tending to one for this event. The truth was used only to bound its probability.

Conditional on \((\mathcal D,H)\), \(Z\) retains its standard normal density \(\phi_m\). On the good event, the image of \(\phi_m(z)\mathbf1_{\{|z|<L\}}dz\) under \(U\) and the full standard normal law have common mass
\[
 \int_{|z|<L}\min\{\phi_m(z),\ \phi_m(U(z))|\det DU(z)|\}\,dz
 =\Pr(|Z|<L)+o_P(1)
\]
by change of variables. Map both measures by \(u\mapsto(w+\widehat A^{-1}Bu)\bmod\mathbb Z^m\). Their common mass is preserved or increased. The first image is a submeasure of the conditional law of \(W=Y(Z)\), the second is \(G\). By boundedness and convexity under mixing over \(H\),
\[
 \limsup_T E\|\mathcal L(W\mid\mathcal D)-G\|_{\rm TV}\le\Pr(|Z|\ge L).
\]
Let \(L\to\infty\). This step controls arbitrarily fine partitions, for which a displacement error \(o_P(b)\) alone would be insufficient. The earlier displacement estimate also gives \(d(w,W)=O_P(b)\) under the stated scale assumptions.

## 3. Transferring the maximizer to a site

Condition only on \(f\). Write \(D_1<D_2\) for the two smallest \(d_A(W,X_i)\). For sufficiently small \(t>0\) the ball of radius \(t\) has volume \(\kappa_m t^m/\sqrt{\det A}\), where \(\kappa_m\) is the volume of the Euclidean unit ball. Indeed the lifted ellipsoid then projects injectively. Thus \(D_2\to0\) in conditional probability and for fixed \(0<u<1\)
\[
 \Pr(D_1/D_2\ge u\mid f)\longrightarrow 1-u^m .
\]
Given a sufficiently small \(D_2\), the one interior site is uniform in that ellipsoid, giving the ratio law.

Fix \(0<\epsilon<1\). Near \(W\), Taylor expansion gives
\[
 (1-\epsilon)d_A(W,x)^2
 \ \le\ 2(f(W)-f(x))\ \le\ (1+\epsilon)d_A(W,x)^2.
\]
There is a positive loss gap outside that neighborhood. With conditional probability tending to one the nearest site lies inside and beats every exterior site. It also beats every other interior site whenever \(D_1/D_2<\sqrt{(1-\epsilon)/(1+\epsilon)}\).

By \(\widehat A-A=o_P(1)\) and tightness of \(\|A^{-1}\|\), with joint probability tending to one
\[
 (1-\epsilon)A\preceq\widehat A\preceq(1+\epsilon)A.
\]
On this event the same inequalities hold for squared distances after minimizing over lifts. The same ratio test then forces the nearest site in the fitted metric to be the nearest site in the true metric. A union bound, integrating the preceding conditional estimates over \(f\), gives
\[
 \limsup_T\Pr(I\ne J_{\widehat A}(W))
 \le 1-\left(\frac{1-\epsilon}{1+\epsilon}\right)^{m/2}.
\]
Let \(\epsilon\downarrow0\). The ratio was evaluated at the true maximizer with its true Hessian. Neither the cloud near \(w\) nor the cloud conditional on \(\widehat A\) needs an iid law.

Finally \(J_{\widehat A}\) is fixed given \(\mathcal D\). Its application contracts total variation, so the conditional error in (1) is at most
\[
 \Pr(I\ne J_{\widehat A}(W)\mid\mathcal D)
   +\|\mathcal L(W\mid\mathcal D)-G\|_{\rm TV}.
\]
Taking expectations proves (1).

## 4. Consequence for exact inclusion

Let \(p_i=G(V_i(\widehat A))\), and let \(L_K\) contain the \(K\) largest masses. The error in (1) controls all subsets simultaneously, so both \(\Pr(I\in L_K\mid\mathcal D)\) and the maximum posterior inclusion probability over lists of size \(K\) differ from \(\sum_{i\in L_K}p_i\) by \(o_{L^1}(1)\) uniformly in \(K\).

With \(Nb^m\to\infty\), apply the [uniform Gaussian cell mass limit](POISSON.md) at the independent anchor \(X=W\), using the short lift \(h=(w-W)/b\), metric \(M=\widehat A\) and \(\Sigma=b^{-2}\widehat A^{-1}S\widehat A^{-1}\). All required norms and inverse matrix norms are tight. For the profile \(H_m\) defined there, both inclusion probabilities equal
\[
 H_m\!\left(\frac{K\det\widehat A}{N\sqrt{\det S}}\right)+o_{L^1}(1)
\]
uniformly over \(0\le K\le N\), including data-dependent \(K\). Indeed \(b^m\sqrt{\det\Sigma}=\sqrt{\det S}/\det\widehat A\). This is an absolute error bound. It gives no relative equivalent when success vanishes. For a visited-list problem the maximum over all posterior lists bounds the success of a previously visited list from above. Attaining the formula with new visits requires enough remaining queries to visit the selected sites.
