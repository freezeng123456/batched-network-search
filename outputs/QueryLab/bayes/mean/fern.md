**Claim.** For every pair in the question there is a \(q>1\) and a policy with \(\mathbb E D_T^q\le C T^{-2q(a+1/m)}\). In particular \(B=0\) suffices. Use dyadic refinement to screen for small gradients. Reserve visits at every scale to sample from a more accurate estimate of the small-gradient set. Coarser scales insure against errors or excessive refinement cost.

Write \(g=\nabla f,\ H=\nabla^2 f,\ M=\sup_x\|H(x)\|\), with operator norm, and \(\alpha=\nu-2\). Constants below may depend on \(m,\nu\) and fixed moment orders.

### Small-gradient volume

With normalized Lebesgue volume, put
\[
 N_u=u^{-m}|\{x:|g(x)|\le u\}|.
\]
Then
\[
 \sup_{u>0}\mathbb E N_u^p<\infty\qquad(1<p<2).                 \tag{1}
\]
The fractional moment is important. Conditioning on a small gradient at one point gives only a constant first-moment bound on the normalized volume in each dyadic shell around it. To sum over shells we also bound the probability that each shell contributes anything.

The gradient and distinct entries of the symmetric Hessian at one point have nonsingular joint Gaussian law, as do the two gradients at distinct points. Indeed the Cameron–Martin space contains smooth functions prescribing arbitrary such jets by local cutoffs. A zero-variance linear combination would remain zero almost surely under every Cameron–Martin shift, which contradicts this prescription. Derivatives are Gaussian by taking limits. Stationarity follows since the covariance commutes with translations. The derivative evaluations used here are measurable limits of difference quotients on the almost sure set of twice differentiable paths. For \(d=d(x,y)>0\), the joint gradient density is bounded by \(C d^{-m}\). For small d the vector
\[
 (g(x),(g(y)-g(x))/d)
\]
is within \(O(d^\alpha)\) in mean square norm of \((g(x),H(x)e)\), e the unit displacement, by integration and the given increment bound. The latter vector has covariance uniformly positive definite by compactness and jet nonsingularity, since symmetric matrices acting on e span the whole space. Thus the transformed vector has bounded density, and undoing the transformation gives the factor \(d^{-m}\). Away from the diagonal use compactness and continuity.

Fix \(0<\beta<\alpha\). Both M and the \(\beta\)-Hölder seminorm L of H have moments of every finite order, uniformly also conditional on \(g(x)=z,\ |z|\le1\). Indeed Gaussian regression bounds the conditional standard deviations of increments by the unconditional ones and their means by \(C|z|d^\alpha\) by Cauchy–Schwarz. Point values obey the corresponding bounds without \(d^\alpha\). Specifically on a fixed box in dimension m, a continuous field with increment \(L^k\) norms bounded by \(A d^\alpha\) has \(\beta\)-Hölder seminorm of \(L^k\) norm at most \(C A\) for \(\alpha-m/k>\beta>0\), by the moment form of Kolmogorov continuity. Here the Gaussian bounds give \(A=C_k(1+|z|)\) for every large k, using a periodic lift on a box containing all needed shortest displacements. Smaller moment orders follow by monotonicity. Likewise on a box of diameter \(O(h)\) about x, the conditional \(L^k\) norm of
\(\sup_y\|H(y)-H(x)\|\) is at most \(C_k h^\alpha(1+|z|)\) for arbitrary z, by the same estimate after rescaling the box to unit size and dividing increments by \(h^\alpha\).

It suffices to consider \(0<u\le1\). Condition on \(g(x)=z,\ |z|\le u\). The normalized volume in the ball of radius u is bounded deterministically. In a shell \(d(x,y)\in[D,2D]\), \(D=2^i u,\ i\ge0\), write
\[
 X=u^{-m}\int_{D\le d(x,y)\le 2D}{\bf1}_{|g(y)|\le u}\,dy.
\]
The conditional density of \(g(y)\) is bounded by \(CD^{-m}\), using the joint density bound and the positive lower bound on the density of \(g(x)\) at z. Hence the conditional expectation of X is at most \(C u^{-m}D^m u^m D^{-m}=C\). If \(X>0\), Taylor expansion along a shortest lift gives
\[
 \sigma_{\min}(H(x))\le 2u/D+C L D^\beta.
\]
Under the conditioning the probability that this singular value is at most t is bounded by \(Ct\). Given also the traceless part of H at x, its scalar identity component is a Gaussian with fixed positive variance by nonsingularity, and the allowed scalar values lie in m intervals each of length \(2t\). Splitting at \(L=D^{-\beta/2}\) thus bounds the probability of \(X>0\) by \(C(u/D+D^{\beta/2})\). For \(\theta=p-1\in(0,1)\), Hölder gives
\[
 \mathbb E[X^\theta\mid g(x)=z]\le C(u/D+D^{\beta/2})^{1-\theta}.
\]
The two powers are summable uniformly, one geometrically decreasing from the smallest shell and the other geometrically decreasing from the largest shell reaching the torus diameter. By subadditivity this gives \(\mathbb E[N_u^\theta\mid g(x)=z]\le C\). Tonelli now gives
\[
 \mathbb E N_u^p=u^{-m}\int \mathbb E[{\bf1}_{|g(x)|\le u}N_u^\theta]\,dx
 \le C u^{-m}\int\Pr(|g(x)|\le u)\,dx\le C,
\]
as claimed.

### Observations and scales

Let \(J=\lfloor(\log_2 T)/(2\nu)\rfloor,\ h_j=2^{j-J},\ s_j=h_j^{\nu-1}\) for \(0\le j\le J\). Thus \(s_0 T^{-1/m}\asymp r\). Take \(b,\epsilon\in(0,1)\) sufficiently small as specified at the end, and set \(R_j=2^{\epsilon j}\). Allocate \(n_j=\lfloor c T2^{-bj}\rfloor\) visits each for estimation and for final sampling at level j, with c small enough that their combined sum is at most \(T/2\). Use a separate regular grid of at most \(T/2\) visits with covering radius \(C T^{-1/m}\). Unused visits can be filled arbitrarily. Take \(b<2\nu\), so \(n_j\asymp T2^{-bj}\) uniformly for large T.

On each active dyadic cube of side \(h=h_j\), center x, estimate g and H at x by centered first and second differences with step h along coordinate vectors and, for second differences, also their pairwise sums, using polarization. Use averages of \(\lceil h^{-2\nu}\rceil\) observations per stencil point with fresh noises. Periodic evaluation is allowed. Specifically, for averaged values Y define
\[
 F(v)=\frac{Y(x+hv)+Y(x-hv)-2Y(x)}{h^2}.
\]
Use \(\widehat H_{ii}=F(e_i)\), \(\widehat H_{il}=(F(e_i+e_l)-F(e_i)-F(e_l))/2\) for \(i\ne l\), and \(\widehat g_i=(Y(x+he_i)-Y(x-he_i))/(2h)\). Even if different offsets coincide on the torus they may use separate averages. On the lifted cube put \(A(y)=\widehat g+\widehat H(y-x)\). Cost per cube is at most \(C_1h^{-2\nu}\). For every finite \(k\ge1\),
\[
 \mathbb E\left[\left(\sup_{\rm cube}|A-g|/s_j\right)^k\mid g(x)=z\right]
 \le C_k(1+|z|)^k.                                            \tag{2}
\]
Indeed the formula is exact for quadratic polynomials without noise. Taylor errors in values are bounded by \(Ch^2\) times the local oscillation of H on the enlarged stencil box, and in gradients by \(Ch\) times that oscillation. The affine estimate amplifies value errors by at most \(C/h\), and averaged noise has standard deviation at most \(h^\nu\). Apply the rescaled bound above.

Start with the single cube at J, proceeding downwards. If estimating all active cubes would exceed the level budget, stop refinement before that level. Otherwise retain for refinement exactly those active cubes satisfying
\[
 |A(x)|\le (1+\sqrt m)R_j h_j
\]
at their center. Their children are active next. At each estimated level save the set \(S_j\) where \(|A(y)|\le 2R_j s_j\) within all active cubes, using their respective affine estimates. Take the union over the cubes, counting shared boundaries only once. After refinement make \(n_j\) independent uniform visits to each saved set of positive volume, ignoring responses. Zero volume can be detected by testing each convex piece for interior, since the constraints are a box and a quadratic inequality. Rejection from the torus for a positive-volume set terminates almost surely. Proposals use independent internal randomness and membership is tested from saved estimates alone, so only accepted points require visits.

### Which levels are reliable

Couple in advance all potential stencil noises, independently of the field and the sampling randomness. Use separate noises for every level, cube, stencil offset and replicate. Revealing only entries needed at each step realizes the required observation law, since the active list at each level is determined before its entries are read. Apply (2) to these potential estimates without conditioning on activation. Let \(G_j\) mean \(M\le R_j\) and
\(\sup_{\rm cube}|A-g|\le R_j s_j\)
on every level-j cube whose center satisfies \(|g(x)|\le C_0 R_jh_j\), with \(C_0=16(1+\sqrt m)\). For any P,
\[
 \Pr(G_j^c)\le C_P 2^{-Pj}.
\]
Indeed (2), Markov and integration over that center-gradient ball give a per-cube failure bound \(C_k R_j^{-k}(R_jh_j)^m\), using boundedness of Gaussian density times \((1+|z|)^k\). Sum over \(h_j^{-m}\) cubes and take k large. M has all moments.

If these events hold from J through j and estimation is affordable, every active cube in this range satisfies the center condition and the path of a maximizing point survives. At J use \(g(x_*)=0\) at a maximum and the bound on M. Inductively any cube containing \(x_*\) passes the retention test if active. On a retained cube the true gradient everywhere has norm at most \(C_2 R_j h_j\), \(C_2=2+2\sqrt m\), by the center test and Lipschitz continuity. This implies the next center condition since \(R_jh_j/(R_{j-1}h_{j-1})\le4\). Boundary points may use any nested chain of closed cubes.

The retained cubes have disjoint interiors and volume \(h_j^m\) apiece. Their union lies in the true small-gradient set just bounded. Consequently for \(j\ge1\) the number of next active cubes is at most
\(2^m(C_2R_j)^m N_{C_2R_j h_j}\).
Any count at most \(c'2^{(2\nu-b)(j-1)}\) is affordable next, since
\(n_{j-1}h_{j-1}^{2\nu}/C_1\ge c' T 2^{-2\nu J}2^{(2\nu-b)(j-1)}\)
for a fixed small \(c'>0\). The top cube is affordable for large T. Define a bad event at j as failure of \(G_j\) or, when \(j\ge1\), the displayed count bound exceeding this budget threshold. This event is defined even for levels never reached. Exceeding the threshold requires \(N_{C_2R_j h_j}\ge c''2^{(2\nu-b-m\epsilon)j}\). By (1), Markov and the bound on \(\Pr(G_j^c)\), the bad event has probability at most
\[
 C2^{-p\lambda j},\qquad \lambda=2\nu-b-m\epsilon>0.
\]
For analysis take I one larger than the largest bad index, or zero if none. Thus \(\Pr(I=j)\le C2^{-p\lambda j}\) for \(0\le j\le J+1\). Whenever \(I=j\le J\), all levels from J down to j were estimated with the stated guarantees by the preceding induction. I is used only in the proof. The algorithm samples all saved positive-volume sets without knowing I. On the active cubes at j, membership in \(S_j\) implies \(|g|\le3R_j s_j\), so
\[
 V=|S_j|\le (3R_j s_j)^m N_{3R_j s_j}.
\]
Within radius \(0<t\le s_j/2\) of the maximum, the active cube containing it contributes volume at least \(c_m t^m\) to \(S_j\), by the error bound and \(M\le R_j\). Indeed the intersection contains an orthant of the ball since \(s_j\le h_j\).

### Loss and exponents

Let \(q>1,\ w=2q/m<p\). Conditional on the field and stencil noises with \(I=j\le J\), the probability of no sample from this set within t is bounded by \(\exp(-c_m n_j t^m/V)\) in the indicated range. Loss at distance t is at most \(Mt^2/2\). Writing Z for the nearest distance among these \(n_j\) samples, the conditional expectation of \(Z^{2q}{\bf1}_{Z\le s_j/2}\) is bounded by
\[
 \int_0^{s_j/2}2q t^{2q-1}\exp(-c_m n_j t^m/V)\,dt\le C(V/n_j)^w.
\]
Using the grid on \(\{Z>s_j/2\}\) therefore gives
\[
 \mathbb E[D_T^q\mid f,\text{stencil noises}]
 \le C R_j^q\left[(V/n_j)^w+
 T^{-w}\exp(-c_m' n_j s_j^m/V)\right].
\]
For the first term use (1) and Hölder, giving
\[
 \mathbb E[N_{3R_js_j}^w{\bf1}_{I=j}]
 \le C\Pr(I=j)^{1-w/p}\le C2^{-(p-w)\lambda j}.
\]
The remaining factors are at most \(C R_j^{3q}s_j^{2q}T^{-w}2^{bwj}\). Summing and dividing by \(r^{2q}\) gives at most
\[
 C\sum_{j=0}^J 2^{[2q(\nu-1)+bw+3q\epsilon-(p-w)\lambda]j}.
\]
For the second term use \(e^{-x}\le C_p x^{-p}\) and (1), dropping the event indicator after substitution of the volume bound. The corresponding normalized sum is at most
\[
 C 2^{2q(\nu-1)J}T^{-p}
 \sum_{j=0}^J 2^{[p(b+m\epsilon)+q\epsilon]j}.
\]
Finally on \(I=J+1\) the grid and Cauchy–Schwarz with \(\mathbb E M^{2q}<\infty\) give normalized contribution at most
\(C2^{[2q(\nu-1)-p\lambda/2]J}\).

At the limiting choices \(q=1,p=2,b=\epsilon=0\) the first exponent is at most \(-2\) since \(m\ge2\), the second total exponent using \(T\ge2^{2\nu J}\) is \(2(\nu-1)-4\nu<0\), and the last is \(-2\). By continuity choose admissible parameters sufficiently close to these limits to keep strict negativity throughout. This bounds the normalized moment uniformly and proves the claim with \(\delta=q-1\).
