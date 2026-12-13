# Exact batch exponents with an unknown embedding

Let \(M\subset\mathbb R^D\) be a fixed smooth compact embedded boundaryless manifold of known dimension \(d\ge2\). Use a centered Gaussian field of covariance operator \((I+\Delta_M)^{-d/2-\nu}\) on Riemannian volume, with \(2<\nu<3\) known. The learner gets the coordinates of \(N\) iid uniform sites independent of the field. Each visit to a site, including a repeat, returns the field plus a fresh independent standard Gaussian error. A batch is fixed in full before any of its readings are seen. The loss \(D\) is the difference between the continuous maximum and the largest **true** value visited.

Set
\[
 a_0=0,\qquad
 \beta_j=\min\{1/(2\nu),(1+d a_{j-1})/(2\nu+d)\},\qquad
 a_j=(\nu-1)\beta_j,\qquad
 \gamma=2/d+2a_{R-1}.
\]
For at most R batches and T visits,
\[
 \inf_\pi \mathbb E D_\pi\asymp T^{-\gamma}+N^{-2/d}.
 \tag{1}
\]
One policy, independent of M and its geometric constants, gives
\(\|D\|_p\le C_{M,d,\nu,p}(T^{-\gamma}+N^{-2/d})\) simultaneously for every \(1\le p<2/\gamma\). The mean constants can be uniform in R. This is pointwise in M, with no uniform onset over embeddings and no leading constant claim.

The argument combines the [fixed-domain count and budget proof](UPPER.md), [projected stencils](../GEOMETRY.md) and [local Matérn estimates](../../HEAT.md). The changes that matter are the parent assignment, the nearest-site witness on a **single** cloud, a cap for the unknown initial covering number, and an allocation that works for all the stated moments.

For a single rule covering both benchmarks, use the policy below with the [last section's modifications](#a-strict-improvement-below-the-catalog-crossover) precisely when \(R\ge2\) and \(T<N\le T^{1+da_{R-1}}\). The simpler version already proves (1). The modification also gives a strict improvement over the power \(T^{-\gamma}\) against the best catalog site whenever \(N/T^{1+da_{R-1}}\to0\).

## Policy

Let J be the first capped fitting index. It is finite since the uncapped increment \((\nu-1)(1+da)/(2\nu+d)-a\) is affine and strictly positive at both endpoints of \([0,1/(2\nu)]\). Use \(r=\min(R,J+1)\) rounds. Write \(a=a_{r-1}\), \(m=\min(T,N^{1/(1+da)})\). Then \(m^{-\gamma}=\max(T^{-\gamma},N^{-2/d})\). Visit every site if \(N\le T\). For a single batch take a random subset of \(\min(N,T)\) sites. Its nearest point to any field maximizer has distance of order \(\min(N,T)^{-1/d}\) in every finite moment by the uniform small-ball lower bound. Taylor at the maximum gives (1) from above in these cases.

For \(r\ge2,\ T<N\), run copies indexed by integers \(i\ge0\), with
\[
 W=2^i,\quad k=1+i,\quad n=\left\lfloor c m/(W k^{2d+2})\right\rfloor .
\]
Keep each copy with \(n\ge1\). The small constant c is specified by the budget below. Every copy uses the full cloud. For scale \(s_j=n^{-\beta_j}\) at \(1\le j<r\) and \(s_r=n^{-1/d-a}\), form greedy maximal ambient \(s_j\)-separated subsets \(Z_j\) of **the sites**, in a fixed order. Scales are nonincreasing since \(\nu>2\). Every child \(z\in Z_j\) is assigned its nearest parent in \(Z_{j-1}\), at distance at most \(s_{j-1}\) by maximality. Ties are deterministic. These trees, the frames, and all potential interpolation nodes depend only on the cloud and budgets.

At every potential fitting center y of scale s, select d displacements of sites within s of y maximizing their d-volume. Orthonormalize their span into a frame E and set \(P_y(z)=E^\top(z-y)\). Take the quadratic pattern \(0,\ \pm e_l/3,\ (e_l+e_b)/3\) for \(l<b\), using all indicated single-axis points. For each pattern node u take a site within \(8s\) of y minimizing \(|P_y(z)/s-u|\). Use the actual scaled coordinates in the quadratic interpolation matrix. Abandon the copy if a rank test fails or the inverse norm exceeds twice that at the ideal pattern in a fixed monomial basis. It is permissible to check all potential fits in advance. A requested fit uses \(\lceil s^{-2\nu}\rceil\) readings per node, averages them and interpolates a quadratic Q in physical projected coordinates.

1. Fit all of \(Z_1\) in batch one, abandoning this copy if \(\#Z_1>\lceil W s_1^{-d}\rceil\).
2. In batch \(2\le j\le r\), test the children of fitted parents y. Retain z exactly if
\[
 |\nabla Q_y(P_y z)|\le \tau_j,\qquad
 \tau_j=k^2\max\{s_j,s_{j-1}^{\nu-1}\}.
\]
Abandon if the number retained exceeds \(\lceil W(\tau_j/s_j)^d\rceil\). Otherwise fit those centers in batch j when \(j<r\) and simply visit them when \(j=r\).

Run equal-index batches across copies in parallel. Even coincident requests receive different errors. Fill unused capacity arbitrarily, ensuring at least one visit. Computation to enumerate potential sites is unrestricted.

With \(P=(d+1)(d+2)/2\), the first batch costs at most \(4P W n\). A later fitting batch costs at most
\[
 4P W k^{2d}\max\{n^{2\nu\beta_j},n^{(2\nu+d)\beta_j-da_{j-1}}\}
 \le4P W k^{2d}n.
\]
The final cap costs at most \(2W k^{2d}n\), as \((s_{r-1}^{\nu-1}/s_r)^d=n\). Thus \(c=1/[16P(J+1)]\) suffices by summing \(k^{-2}\). No volume, reach, atlas or covariance kernel enters these instructions.

## Geometry and potential predictions

All distances below are ambient unless stated otherwise. On a fixed compact smooth embedding, sufficiently small balls have volume between \(c_M s^d\) and \(C_M s^d\), and intrinsic distance is locally comparable to ambient distance, uniformly. Packing gives \(\#Z_j\le C_M s_j^{-d}\) and at most \(C_M(u/s_j)^d\) centers in any ball of radius \(u\ge s_j\). The first cap therefore only fails for bounded W, absorbed in the constants of the tail estimate.

Let \(b=\beta_{r-1}\). The smallest fitting scale over the copies is at least \(m^{-b}\), and
\[
 N m^{-db}\ge m^{1+d(\nu-2)b}.
\]
For instance take \(e=m^{-b-1/(2d)}\). A deterministic cover by \(O_M(e^{-d})\) balls and the empty-ball estimate give failure probability at most \(C_M e^{-d}\exp(-c_M N e^d)\) for fill distance at most e. This decays faster than every inverse power of m. **No fill condition is imposed at the final scale.**

For the proof only, ignore copies with \(n<n_M\), a sufficiently large fixed constant. Each remaining fitting scale is uniformly small. On the fill event for large m, displacements along d orthogonal tangent directions of length \(s/2\) can be approximated to \(O_M(s^2+e)\). The winning d-volume is at least \(c s^d\), so the smallest singular value of the winning matrix is at least \(c' s\). Every normal component is \(O_M(s^2)\), hence its plane is tilted by \(O_M(s)\). Compact graph charts and the inverse function theorem give a smooth inverse F of the projection near y, with uniformly bounded derivatives through order three and singular values of DF between 1 and 2 after shrinking the scale. All sites within \(8s\) belong to this patch and projected coordinates in the ball of radius \(3s\) are attained. A site within e of \(F(su)\) is eligible, proving coordinate error at most \(e/s=o(1)\) after scaling. All matrix tests pass, simultaneously.

Conditional only on the cloud, preassign fresh independent noises to every potential fit, indexed by copy, level, center, node and repeat. Reading the chosen subset sequentially has precisely the prescribed observation law. For a child z with parent y, let
\[
 G_z=\nabla(f\circ F)(P_yz),\qquad \widehat G_z=\nabla Q_y(P_yz).
\]
These are jointly Gaussian before selection. The singular value bounds give \(|\nabla_M f(z)|\le|G_z|\le2|\nabla_M f(z)|\). The coordinate gradient is the correct target in its **own parent chart**. The learner never compares component vectors in different frames. The Hessian increment bound in HEAT gives rms \(O_M(t^{\nu-2})\) at separation t, uniformly in these charts by the chain rule. Taylor expansion at y gives value remainder \(O_M(s^\nu)\) and gradient remainder \(O_M(s^{\nu-1})\) in rms. The averaged noise has standard deviation at most \(s^\nu\). Bounded interpolation in scaled coordinates, followed by differentiation, gives
\[
 \|\widehat G_z-G_z\|_2\le C_M s_{j-1}^{\nu-1}.                         \tag{2}
\]
There is no pathwise supremum over these estimation errors.

## The count on an arbitrary separated subset

For a deterministic h-separated subset Z of M and \(0<h\le1,\,h\le\tau\), let \(A=\#\{z\in Z:|\nabla_M f(z)|\le\tau\}\). For each \(1<q<2\),
\[
 \mathbb E A^q\le C_{M,q}(\tau/h)^{dq}.                                \tag{3}
\]
Here are details accounting for nonstationarity. Smooth cutoff tests in the spectral Cameron–Martin space prescribe the gradient and symmetric Hessian at a point, and arbitrary gradients at two distinct points. The corresponding Gaussian laws are nonsingular. In orthonormal frames, transport a nearby gradient back along the short geodesic and take its difference from the first gradient divided by geodesic distance. The result converges uniformly in rms to the covariant Hessian applied to the unit direction, by the Hessian increment bound. This vector together with the first gradient is uniformly nondegenerate by the jet law and compactness. The conditional covariance of the second gradient given the first thus dominates \(c_M u^2 I\) at small ambient distance u. At larger separations use compactness away from the diagonal. These arguments also apply to a disconnected M.

Condition on a first gradient of norm at most \(\tau\le1\). Normalize counts by \((\tau/h)^d\). For each dyadic annulus of radii u to \(2u\), beginning at \(u=\tau\), the normalized count Y has conditional expectation \(O_M(1)\) by the two-point bound and packing. The inner ball has deterministically bounded normalized count. For \(0<\alpha<\nu-2\) the \(C^{2,\alpha}\) norm K has all moments, uniformly even conditional on a bounded first gradient by Gaussian regression. If the annulus at small u is nonempty then
\[
 \sigma_{\min}(\nabla_M^2 f(z))\le C_M(\tau/u+K u^\alpha).
\]
Conditioning on the first gradient and the trace-free Hessian leaves a scalar identity shift with bounded Gaussian density by the jet law. Thus the least singular value has conditional lower tail \(O_M(t)\) at t. Splitting off \(K>u^{-\alpha/2}\) and applying Hölder on \(Y>0\) yields
\[
 \mathbb E[Y^{q-1}\mid |\nabla_M f(z)|\le\tau]
 \le C_{M,q}(\tau/u+u^{\alpha/2})^{2-q}.
\]
Both dyadic sums are bounded for \(q<2\). There are only boundedly many large annuli. Sum over z in \(A^q=\sum_z{\bf1}_{z\ {\rm counted}}A^{q-1}\) using bounded one-point density and packing. Large \(\tau\) needs only packing. This proves (3).

The same moment bound holds for all potential acceptances \(|\widehat G_z|\le\tau_j\) with \(h=s_j,\tau=\tau_j\). Small true gradients \(|G_z|\le2\tau\) are covered by (3). In shells \(2^l\tau<|G_z|\le2^{l+1}\tau,\ l\ge1\), (2) and Gaussian regression give error conditional mean at most \(C_M s_{j-1}^{\nu-1}|G_z|\) and standard deviations at most \(C_M s_{j-1}^{\nu-1}\). Enlarge \(n_M\) so the mean bound is at most \(|G_z|/4\). The shell's accepted count has first moment at most \(C_M(2^l\tau/h)^d e^{-c_M4^l}\) by the uniform density bound. Its \(L^{q'}\) norm for \(q<q'<2\) is \(O_{M,q'}((2^l\tau/h)^d)\) by (3). Interpolate and sum. Actual acceptances are bounded pathwise by potential acceptances. Thus overflow probability on the good cloud is at most \(C_{M,q}W^{-q}\) across the bounded number of stages, conditional on that cloud alone.

## Why a chain survives on a sparse cloud

Choose a maximizer X measurably from f alone. Let Y be a nearest cloud site to X, \(L=|X-Y|\), and let \(z_r\in Z_r\) be nearest to Y. Follow its predetermined ancestors \(z_j\). By maximality and monotonicity of the scales,
\[
 |X-z_j|\le L+\sum_{\ell=j}^r s_\ell\le L+r s_j .
 \tag{4}
\]
For \(U=N^{1/d}L\), independence and the uniform small-ball lower bound give \(\Pr(U>x)\le C_M\exp(-c_M x^d)\) for all x, extending up to the finite diameter by reducing \(c_M\). Also \(L/s_r\le U\) since \(n\le m\). This is an unconditional estimate, never one conditional on the cloud.

Choose a random \(H=C_M(1+\|f\|_{C^2})\) large enough that
\[
 |\nabla_M f(z)|\le H|z-X|,\qquad f(X)-f(z)\le H|z-X|^2
\]
globally, by local Taylor expansion and the bounded-distance fallback away from X. H has a Gaussian upper tail by the Gaussian norm bound in a finite atlas. On \(H\le k/[16(r+1)]\) and \(U\le k\), (4) gives \(|G_{z_j}|\le k^2 s_j/8\). The probability of failure of these two bounds is \(O_{M,q}(W^{-q})\) for every q, since \(d\ge2\).

For a fixed child z condition only on its cloud and gradient \(G_z\) in this last small ball. By (2) and regression the chance of rejection is at most \(C_M e^{-c_M k^4}\). Multiply by the small-ball probability at most \(C_M k^{2d}s_j^d\), then sum over all \(O_M(s_j^{-d})\) children. This bounds loss of the random chain without conditioning on X, U, H or earlier retention. Thus for each mature copy,
\[
 \Pr(\text{good fill}\ \cap\ \{\text{chain missed or cap exceeded}\})
 \le C_{M,q}2^{-iq},\qquad 1<q<2,
\]
where maturity means \(n\ge n_M\). Success ensures that \(z_r\) was visited. By (4),
\[
 D\le C_r H(1+U)^2 n^{-\gamma}.
 \tag{5}
\]

On good fill let I be the first successful mature index, or the next index after the last mature one if all fail. Here success means no overflow and retention of the witnessing chain. Failure of the copy at i alone bounds \(\Pr(\text{good fill},I>i)\le C_{M,q}2^{-iq}\). No independence across copies is used. Equation (5) gives
\[
 D\le C_M H(1+U)^2 m^{-\gamma}[2^I(1+I)^{2d+2}]^\gamma .
\]
This includes total failure since then \(2^I(1+I)^{2d+2}>cm/n_M\), and the trivial bound \(D\le2\|f\|_\infty\) suffices. For bounded m use that same trivial bound. For \(p\gamma<q<2\), Hölder uses a power strictly between \(p\gamma\) and q of the bracket and all finite moments of \(H(1+U)^2\). The exceptional fill event costs less than any inverse power by Hölder. This proves the asserted simultaneous moments. Since \(\gamma\le 1+(\nu-1)/\nu<2\), the mean is always covered.

## Converse for the continuous benchmark

Here are the changes to [the compact converse](compact_lower.md). They apply even if the policy knows M and can query it directly. Include the cloud with the seed in \(\mathcal F_0\). Use ambient balls and Riemannian volume.

A smooth function with a unique nondegenerate peak can be chosen as a cutoff bump in one coordinate ball, equal near its center to a constant minus squared coordinate distance and strictly lower outside that neighborhood. On a sufficiently small \(C^2\) neighborhood E of the bump, the maximizer X is unique and
\[
 \kappa |x-X|^2\le f(X)-f(x)\le B|x-X|^2,\qquad
 |\nabla_M f(x)|\le B|x-X| \qquad (x\in M).                            \tag{6}
\]
Indeed the peak stays inside a smaller strictly concave chart ball and there is a uniform gap elsewhere. The event has probability \(p_0>0\) by the Gaussian small ball at zero in \(C^2\) and the Cameron–Martin shift by a smooth function.

For any realized transcript through batch j, the posterior covariance \(\Sigma_j(x)\) of the gradient in an orthonormal frame is that of fixed-design Gaussian regression at the realized visits. This follows by multiplying the observation likelihoods conditional on each past, keeping the seed fixed. If \(n_j(x,h)\) counts cumulative visits within h, then
\[
 \Sigma_j(x)\succeq c_M h^{2\nu-2}(1+n_j(x,h)h^{2\nu})^{-1} I
 \qquad(0<h\le\eta_M).
\]
Indeed in normal coordinates take \(v(\exp_x y)=(u\cdot y)\chi(y/h)\) with u unit and a smooth cutoff supported in the unit ball and equal to one near zero. Its support lies in the ambient h-ball. Its derivative along u is one and its squared RKHS norm is at most \(C_M h^{2-2\nu}\) by HEAT (1). Alternatively, with \(A=I+\Delta_M\), interpolate \(\|v\|_2\le C_M h^{d/2+1}\) and \(\|A^l v\|_2\le C_{M,l} h^{d/2+1-2l}\) for integer \(2l>d/2+\nu\) by spectral Hölder. Apply Cauchy–Schwarz to the residual representer and the weights of any linear estimator, paired with v and its observation vector, and minimize variance over weights.

For \(\mu_j(dx)=\Pr(E,X\in dx\mid\mathcal F_j)\), (6) implies
\[
 \mu_j(dx)\le C_M B^d\det(\Sigma_j(x))^{-1/2}\,d{\rm vol}(x).
\]
On E with X in an open set O, for all sufficiently small s the integral of \({\bf1}_{|\nabla_M f|\le B s}\) on O is at least \(c_M s^d\). Fatou and the posterior peak density prove domination on open sets and regularity gives all Borel sets for each transcript. This also applies to a shifted Gaussian prior with the same covariance.

Put \(h_j=\eta_M T^{-\beta_j}\), \(G_0=M\), \(G_j=\{x:n_j(x,h_j)\le A_j T^{2\nu\beta_j}\}\) for \(j<R\). On \(G_j\), \(\mu_j\le C_j T^{da_j}d{\rm vol}\), including the analogous bound for j zero. Each \(G_j\) is known before batch j reports. Before saturation, integration of the count gives
\[
 {\rm vol}(G_j^c)\le C_M T h_j^d/(A_j T^{2\nu\beta_j})
 \le C'_M T^{-d a_{j-1}}/A_j.
\]
At saturation \(G_j=M\) for \(A_j\ge1\). Choose the finitely many uncapped \(A_j\) successively so the probability of E and any first exit from the G sets is at most \(p_0/4\), using the preceding density bound on \(G_{j-1}\). The union of radius \(s=c T^{-1/d-a}\) balls around all visits is known given \(\mathcal F_{R-1}\), with volume at most \(C_M T s^d\). Its \(\mu_{R-1}\)-mass on \(G_{R-1}\) is at most \(C' c^d\), made smaller than \(p_0/4\). The lower T term now follows from (6). All constants can be uniform in R since the capped bound uses \(n_j\le T\) regardless of j. Independently, given the field, the probability of no site within \(c N^{-1/d}\) of X is at least \(1/2\) for small fixed c by the upper ball volume bound. On E this gives the lower N term by (6), proving (1).

## If the score is relative to the best catalog site

Let \(D_{\rm cat}\) denote that gap. It vanishes under exhaustive visits for \(N\le T\). For \(R\ge2\) and every fixed \(\lambda>0\),
\[
 N\ge\lambda T^{1+da}
 \quad\Longrightarrow\quad
 \inf_\pi \mathbb E D_{\rm cat}\asymp_{M,\lambda,d,\nu} T^{-\gamma}
 \quad\text{as }T\to\infty.                                           \tag{7}
\]
For one batch the same conclusion holds if \(N\ge(1+\delta)T\) for fixed \(\delta>0\). The upper bounds follow from (1). For \(N/T^{1+da}\to\infty\) the lower bound follows already by subtracting the expected cloud discretization error. The proof below covers **all** fixed positive crossover ratios for \(R\ge2\). It does not determine the smaller-catalog rate when \(T<N\ll T^{1+da}\).

For (7), adapt [the catalog shift proof](compact_audit.md). Write \(j=R-1,\ t=T^{-a},\ h=h_j\). On E all optimizers are in a fixed inner chart, with room for two nested neighborhoods of E in \(C^2\) on which (6) holds. Denote fixed chart coordinates by y. Partition the possible peak region by half-open chart cubes with centers \(y_k\), side \(c_1 h\) for a sufficiently small fixed \(c_1\). For each cube take
\[
 v_{k,w}(x)=t\,w\cdot(y(x)-y_k)\,\chi((y(x)-y_k)/(\delta_0 h)).
\]
Choose a fixed small \(\delta_0\) by the bi-Lipschitz bound, then \(c_1\) smaller so the cutoff plateau contains the whole cube plus a chart margin \(c_2 h\), and the support is inside the ambient h-ball about any point in the cube. Extend by zero off the patch. Let w be independent uniform on a d-ball of radius \(\Lambda\) and use the cube containing the original X. With \(G=\{X\in G_j\}\), on E and G,
\[
 \|v\|_{\mathcal H}^2\le C \Lambda^2 t^2 h^{2-2\nu}\le C' \Lambda^2,\quad
 \|v\|_{C^2}\le C \Lambda t/h,\quad
 V=\sum_{\text{through }j}v(z_i)^2\le C \Lambda^2 t^2 h^2 T^{2\nu\beta_j}\le C' \Lambda^2 .
\]
The first two estimates hold for each fixed shift without G. Since \(\nu>2\), \(t/h\to0\) uniformly over the finitely many distinct exponents. For fixed \(\Lambda\), the perturbed field \(f'=f+v\) still obeys (6). Its optimizer \(X'\) is within \(C \Lambda t\) of X, using the original quadratic lower bound and the Lipschitz bound for v. Thus it lies in the plateau where \(\partial_y f(X')=-t w\).

Freeze seed, catalog and readings through batch j, fixing all visit locations. Put \(s=B_1 t T^{-1/d}\) and choose \(b_1\) with \(\kappa b_1^2>B\). Before restricting to G, the chance of E and no cloud site within s of \(X'\) is at most \(p_0\exp(-c_M\lambda B_1^d)\) since \(X'\) on E depends only on f and w. For fixed field, cloud and transcript with E, any visit within \(b_1s\) of \(X'\) must be in the chart and have original coordinate gradient within \(C_M b_1s\) of \(-tw\), by the bounded Hessian on E. The chance over w that any visit qualifies is at most \(T(C_M b_1s/(t \Lambda))^d\). Choose \(B_1\) large and then \(\Lambda\) large. With probability at least \(p_0/2\), E and G hold, a site is within s of \(X'\) and all visits are farther than \(b_1s\). The shifted gap is then at least \((\kappa b_1^2-B)s^2\).

To see the cost under the original law, write \(Z_v\) for the Gaussian prior score of a deterministic Cameron–Martin shift. For each fixed k,w,
\[
 \mathbb E[{\bf1}_{E,X\in Q_k}e^{Z_v}]
 =e^{\|v\|_{\mathcal H}^2/2}\Pr_{f+v}(E,X\in Q_k)
 \le C e^{C \Lambda^2}{\rm vol}(Q_k)
\]
by the shifted-prior density bound above. Summing gives an exponential upper tail for the score of the selected cube. Conditional on f, w, cloud and seed, the noise score \(S=\sum_{i\ {\rm through}\ j}v(z_i)\epsilon_i\) satisfies \(\mathbb E e^{-S-V/2}=1\) by predictability and zero padding. Discard \(Z_v>K\) and \(S<-K\) for sufficiently large fixed K at cost at most \(p_0/4\) on E and G. On each cube piece the change in joint mass on adding v and leaving earlier readings fixed is
\[
 \exp\{-Z_v-\|v\|_{\mathcal H}^2/2+S-V/2\}\ge c_{M,\lambda}>0.
\]
There is no likelihood factor for final readings. For fixed w the images have bounded overlap since \(X'\) lies within \(O(h)\) of the original cube center and chart cubes have side \(c_1h\). Summing and averaging w proves (7). The same estimates allow \(B_1,\Lambda\) proportional to \((T^{1+da}/N)^{1/d}\) below the crossover provided \(N\ge C_M T^{1+d\beta_j}\), making \(\Lambda t/h\) small. They then give \(\mathbb E D_{\rm cat}\ge c_M N^{-2/d}\exp[-C_M(T^{1+da}/N)^{2/d}]\), only a lower bound there.

**One batch on an inhomogeneous manifold.** We need the subprobability law of X on an event with (6) to dominate \(c_M\,d{\rm vol}\). This does not require an invariant law of X. At each chart center take a smooth peak template as above, equal to a concave quadratic near its peak. Take d smooth functions \(u_l\) equal to the coordinate functions there and cut off inside the chart. Decompose the prior as \(f=f_\perp+\sum_l \xi_l u_l\) by orthogonal projection in the Cameron–Martin space. The coefficient vector, independent of the remainder, has nonsingular Gaussian density. The remaining field has positive probability in any small \(C^2\) neighborhood of the orthogonal component of the template, by the same shift argument. Restrict to this event and a fixed small ball of coefficients about the template coefficients. Then (6) holds. For each fixed such remainder the map \(y\mapsto-\partial_y f_\perp(y)\) on a sufficiently small common ball about the chart center is injective by strict concavity, has Jacobian bounded below and takes values in the coefficient ball. The corresponding coefficients force exactly that optimizer. Change of variables against the positive coefficient density proves the required lower domination on this small patch. A finite cover, the union of the good events, common weakened constants and division by the cover size give the global assertion.

For \((1+\delta)T\le N\le C_0T\), at least \(\delta T\) sites are unvisited. With \(s=\epsilon T^{-1/d}\) the expected number of sites with another site within \((b_1+2)s\) is at most \(C_{M,C_0}\epsilon^d T\). Choose \(\epsilon\) small. In expectation at least \(\delta T/2\) unvisited sites remain isolated. Their disjoint s-balls have expected total volume bounded below. Conditional on the cloud and first-batch decisions, independence and the preceding domination give fixed positive probability of (6) with X in one of those balls. The gap is at least \((\kappa b_1^2-B)s^2\). For \(N>C_0T\) with \(C_0\) sufficiently large, subtraction of the discretization term suffices.

## A strict improvement below the catalog crossover

For \(R\ge2\), \(T<N\le T^{1+da}\), set
\[
 m=N^{1/(1+da)},\qquad B_0=T/m\ge1 .
\]
There is a single policy for which, for every fixed \(0<q<2\),
\[
 \Pr(D_{\rm cat}>0)\le C_{M,q} B_0^{-q},\qquad
 \mathbb E D_{\rm cat}\le C_{M,q} N^{-2/d} B_0^{-q}.                   \tag{8}
\]
In particular, if \(N/T^{1+da}\to0\), the optimal catalog gap is \(o(T^{-\gamma})\), using \(q>\gamma\) and the zero gap at exhaustion. Combined with (7), the crossover for retaining the continuous T-rate against the catalog benchmark is necessary as well as sufficient. Equation (8) leaves open the exact smaller order. The same policy still gives (1) from above on the continuous benchmark, by adding the nearest-site loss.

**Allocation.** Write \(b_0=1+\log_2 B_0\), and for \(i=0,1,\ldots\) use
\[
 k_i=b_0+i,\qquad W_i=2^i\max(1,B_0/b_0^{2d}),\qquad
 n_i=\left\lfloor c m/[2^i(1+i)^{2d+2}]\right\rfloor .
\]
Use the original construction for \(n_i\ge1\), with these k and W in all thresholds and caps. Change only the last level of copy zero. Its children are **every catalog site**, each assigned its nearest parent in the previous net. Test all children of the fitted parents and visit all accepted sites, keeping the same cap \(\lceil W_0 k_0^{2d} n_0\rceil\). Here \(s_r=n_0^{-1/d-a}\) is retained as a number in the test and the analysis, without any final net in this copy. If no copy fits, make an arbitrary visit. With
\[
 C_d'=\sup_{x\ge1}(1+\log_2 x)^{2d}/x<\infty
\]
we have \(W_i k_i^{2d}\le C_d' B_0 2^i(1+i)^{2d}\). Thus taking \(c=1/[16P(J+1)C_d']\) proves the T budget as before. In this regime \(m\ge T^{1/(1+da)}\), so for sufficiently large T copy zero has \(n_0\asymp m\), and the exceptional fill probability is negligible compared to every power of T.

**Count without separation.** For any \(0<\tau\), let \(V_\tau\) be the uniform volume fraction of \(\{x:|\nabla_M f(x)|\le\tau\}\). For \(1<q'<2\),
\[
 \mathbb E V_\tau^{q'}\le C_{M,q'} \tau^{dq'} .
\]
Indeed take deterministic maximal h-separated nets on M with \(h\downarrow0\). By pathwise uniform continuity, eventually each such x lies within h of a net point whose gradient norm is at most \(2\tau\). Bound the volume by \(C_M h^d\) times that count and apply Fatou and (3). Given f the number of qualifying catalog sites is binomial with parameters \(N,V_\tau\). Its \(q'\)-moment is bounded by \(C[(NV_\tau)^{q'}+NV_\tau]\), by the second moment when \(NV_\tau\le1\) and Jensen on the second moment otherwise. Hence its unconditional \(L^{q'}\) norm is \(O_{M,q'}(N\tau^d)\) when \(N\tau^d\ge1\).

At the last level of copy zero \(\tau=k_0^2 n_0^{-a}\), so
\[
 N\tau^d=k_0^{2d} n_0 (m/n_0)^{1+da}\asymp k_0^{2d} n_0 .
\]
The true count bound now holds for any constant enlargement of this threshold. For the estimated count multiply by the good-fill indicator. In the shell argument for (3), condition on the cloud alone for the first moment of false positives using the potential predictors and (2). Drop the fill indicator for the higher moment of the dominating true count, using the unconditional binomial calculation. Interpolation gives the estimated \(L^{q'}\) bound for every \(q'<2\) by starting at a strictly larger exponent below two. The resulting overflow probability on good fill is at most \(C_{M,q'}W_0^{-q'}\). No binomial law for estimated gradients is used.

**The catalog winner has a small gradient.** Let \(Y_*\) maximize f on the catalog. Its distance to X need not be small. Nevertheless, enlarging H by a fixed factor if needed,
\[
 \frac{|\nabla_M f(Y_*)|^2}{2H}\le f(X)-f(Y_*)\le H L^2 .
\]
For the first inequality follow the geodesic in the direction of the gradient for length \(|\nabla_M f(Y_*)|/H\) and use the Hessian bound H. For zero gradient it is immediate. The second inequality compares to the nearest site Y. The function \(|\nabla_M f|\) is globally H-Lipschitz in ambient distance, by local comparison with geodesic distance and the bounded gradient for more distant pairs. Consequently on following the ancestors of \(Y_*\) in copy zero, the norm of the intrinsic gradient at each \(z_j\) is at most \(H(\sqrt2 L+r s_j)\), including \(z_r=Y_*\).

For \(H\le k_0/[32(r+1)]\) and \(U\le k_0\) we again have \(|G_{z_j}|\le k_0^2 s_j/8\) along this chain. At the last level the small-gradient union bound now costs \(C_M N k_0^{2d} s_r^d e^{-c_M k_0^4}\). This is harmless since \(N s_r^d=(m/n_0)^{1+da}=O(1)\). All other levels use (3) and the previous chain argument. Thus success of copy zero means the best catalog site itself was visited.

**Cost of failure.** For each mature copy, including copy zero, the probability of failure on good fill is at most
\[
 C_{M,q'} W_i^{-q'} + C_M e^{-c_M k_i^2}
 \le C_{M,q''} (B_0 2^i)^{-q''}
 \qquad (1<q''<q'<2).
\]
The first term includes the initial cap. In the last inequality the strict slack absorbs powers of \(1+\log_2 B_0\), without any T-dependent factor in (8). This proves the probability claim. To prove the mean claim, choose \(\max(q,\gamma)<q_1<q''<q'<2\). On good fill use the first successful mature index I with the same total-failure convention as before. The catalog gap is zero on \(I=0\), while for \(I=i\ge1\) it is at most
\[
 C_M H(1+U)^2 m^{-\gamma}[2^i(1+i)^{2d+2}]^\gamma.
\]
Hölder bounds the expectation of \(H(1+U)^2\) on good fill and \(I=i\) by \(C_M(B_0 2^{i-1})^{-q_1}\), using failure of the preceding copy. The sum converges since \(q_1>\gamma\). Use \(m^{-\gamma}=N^{-2/d}\) and the negligible fill failure to get (8). This insurance also keeps the original continuous-gap moment bounds when \(p\gamma<2\), either directly by the tail argument for \(I\ge1\) or by adding \(H L^2\) on \(I=0\).
