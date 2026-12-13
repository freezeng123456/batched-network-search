# Two-batch audit and a deterministic covariance formula

I find no material gap in (A)–(G) of [the proposed criterion](two_constant_review.md) for the exact [two-batch model](twobatch_constant.md). This review is local to those proofs and their supporting model facts. I also propose a stronger, as yet independently unchecked, leading term for any deterministic first list whose largest sparse-ball radius tends to zero. It includes regimes where the design loses a constant or the normalized mean diverges.

## Checks of the criterion

* The sparse radius is positive and 1-Lipschitz. If radius \(t\) is feasible at x, any positive radius below \(t-d(x,y)\) is feasible at y. No equality at a jump is needed. In (B), the squared Cameron–Martin norm of each scaled bump is bounded uniformly because \(2\nu+d=2s\). The product-space decomposition can also be obtained by adjoining independent Gaussian coordinates to complete the Gram matrix to the identity. With the stated translation-invariant event, the probability of \(X\in B(x,t/16)\) times that event is exactly the volume times its probability. The Gaussian tail at \(\log(1/t)\) is negligible compared with this volume, and the removed term has gradient \(O(t^{\nu-1}\log(1/t))=o(t)\). The resulting good event in F alone is independent of Z. A uniform bound on the posterior density of Z controls the **joint** event of a hit and \(|Z|\le1\) conditional on the readings. The Gaussian mass of the unit ball is used only after averaging those readings. This ordering is necessary.
* In (C), for fixed X the relevant centers obey \(4R(X)/5\le R(x)\le4R(X)/3\) and lie within \(R(X)/3\) of X. Hence the overlap integral is bounded pathwise. The clipped lower bound yields \(\lim_{M\to\infty}\limsup_T E[(D/r^2-M)_+]=0\) for any sharp sequence, giving uniform integrability. From (2) the ball test converges in probability by continuous approximation and monotonicity. Taking fixed \(L>2L_0\) in (C) therefore proves necessity.
* The enlarged length \(a_0\) is important. Local mass in a single ball could be concentrated at one site. The envelope ensures, in each of the finitely many disjoint offset balls, a count above \((3a_0)^{-2\nu}\) whenever \(3a_0<r_0\). Fitting the averaged monomials at the actual sites uses no regularity within those balls. The Taylor remainder has rms \(O((L a_0)^\nu)\) by integration of Hessian increments, and independence of errors holds even with repeated locations. This proves (D). The disjoint subcover argument also gives
\[
 \int_{a_0>t} a_0^j\le C\int_{R>t/2}R^j\qquad(t>h)
\]
by tail integration, including the boundary term \(t^j|\{a_0>t\}|\). Thus \(\int a_0^j\asymp\int R^j\), since \(\int R^j\gtrsim h^j\) follows by integrating the counts at radius \(c h\).
* Formula (E) is an inequality. The inverse function theorem near X bounds the weight there by the liminf of the nonnegative integrals over all near-zero gradients. Fatou and Gaussian conditioning at each deterministic x supply the right side with factor equal to the fixed density of \(g(x)\) at zero. For fixed T the weights in the proof are continuous in x and the fields, with bounds by polynomials with T-dependent coefficients, since \(\sigma\ge b>0\) and \(Q\le b^{-d}\). Gaussian regression at a small gradient gives continuous shifts and dominated convergence. Deterministic Borel restrictions follow by finite measure domination. Under conditioning at zero the centered moments of the normalized residual and the suprema are bounded uniformly by projection and the increment bounds. This reasoning never conditions a fixed-point estimate directly on the event \(X=x\).
* In (F), put \(u=d(x,y),\ s_x=\sigma(x),\ \alpha=\nu-2\). Given \(g(x)=0\), the lower singular standard deviation of \(g(y)/u\) is bounded away from zero by the two-gradient jet argument. The rms error of replacing this vector by \(V=\hat g(y)/u\) is at most \(C\sigma(y)/u\). For \(K s_x<u<\delta\), this is at most \(C(K^{-1}+\delta^\alpha)\). Choose K large and then \(\delta\) small. For larger distances use \(C\sup\sigma/\delta\). In the latter case a fixed sufficiently small threshold on \(\sup a_0\) suffices. Regression on V has bounded inverse covariance and gives the stated moment bound for \(H_x e-V\), since its rms before regression is \(O(u^\alpha+\sigma(y)/u)\). The determinant contributes one small factor through \(|H_x e|\). After the Gaussian density absorbs polynomial terms, rescaling \(v=\sigma(y)z/u\) costs \(u^{-d}\), with a finite first moment in z precisely for \(m>d+1\). A useful quantitative consequence is
\[
 E[|\det H_x|G_x^k\,\int_{K s_x<d(x,y)<\delta}q(y)dy\mid g(x)=0]
 \le C_k( K^{-1}+\delta^\alpha).                                      \tag{I}
\]
The constant is uniform for K above the fixed threshold and \(\delta\) below its fixed threshold. The inner region uses \(\sigma(y)\asymp s_x\), valid for each fixed K and small enough \(\sup a_0\).
* The first fact of (F) follows as written by using the true gradient off the deterministic scale restriction before the lattice-shift argument. A stronger direct proof is below. On a hit the exponential comparison is for loss set to zero on misses. The miss cost is controlled separately by a grid at mesh \(O_\rho(T^{-1/d})\). The inequality \(2/d\le1\) is crucial. For (G) the upper bound needs only the conditional first moment. When \(\sup R\) is bounded below by a fixed positive threshold a regular second grid suffices by Lipschitz continuity of R. The constants in the other branch may be fixed before T tends to infinity. For one deleted ball, the complement term in the lower bound loses only \(O(Mt^d)\) for fixed clipping M before the horizon limit.

## Stronger proposed leading term

Use the notation of the linked proofs. In particular \(S(x)\) is the posterior gradient covariance based on the entire deterministic first list, \(H=E[(\det A)^{-1/d}]\), \(A=-D^2 f(X)\), and \(Z_d\) is the squared Gaussian quantization coefficient. Assume only
\[
 n/T\to p\in[0,1),\qquad \sup_x R(x)\to0 .
\]
For the best second rule, with the given first list unchanged, I obtain
\[
 \boxed{\quad \inf E D
 =T^{-2/d}\left[
 \frac{Z_d H}{2(1-p)^{2/d}}
           \int (\det S(x))^{1/d}dx
 +o\left(\int R^j\right)\right].\quad}                                \tag{J}
\]
The error is small relative to the leading term. Indeed (D) gives \(S(x)\preceq C\sigma(x)^2 I\). A bump of radius \(R(x)/2\) as in (B), tested in any unit gradient direction, has derivative of order \(R(x)^{\nu-1}\) and bounded squared Cameron–Martin norm plus sum of squared site values. The regression inequality gives \(S(x)\succeq c R(x)^j I\). Hence
\[
 \int(\det S)^{1/d}\asymp M_T:=\int \sigma^2\asymp\int R^j.
\]
The proof below uses the conditional Gaussian quantization and clipping facts of §§3–5 of the linked two-batch argument. There is no claim of an effective convergence rate for (J).

### Uniform moment bound for the density integral

Here is an alternative to the estimated-gradient count lemma. For any \(1<v<2\),
\[
 E Q^v\le C_v,\qquad
 \sup_x E\left[\left(\int_{d(x,y)\ge\delta} q(y)dy\right)^v
                  \mid g(x)=0\right]\le C_{v,\delta}                 \tag{K}
\]
for fixed \(\delta>0\) and large enough T. The second assertion is used for uniform integrability under the new weighting. Both are proved at once. Denote the indicated domain by U, the predicted gradient by P and its Jacobian by J. Work under either indicated Gaussian law. The covariance of each of
\[
 (P(y),J(y)),\qquad
 (P(y),(P(z)-P(y))/u),\qquad u=d(y,z)>0,
\]
has spectra uniformly bounded above and away from zero for \(y,z\in U\), using symmetric coordinates for J. For true gradients this follows from smooth prescribed jets, compactness off the diagonal, and the limit \(H_y e\) along a unit direction e near the diagonal. Under conditioning the additional gradient at x is separated by \(\delta\), and the same argument applies. Replacement by the predicted gradients changes these vectors by \(o(1)\) in rms uniformly, including the difference quotient by (D) integrated along the segment. Conditioning at zero can only reduce the rms of that error. The rms increments of J remain \(O(u^\alpha)\).

Fix \(y\in U\), let \(s_y=\sigma(y)\), and condition further on \(P(y)=s_y w\), writing \(E_w\) for this expectation. Set \(l=\sigma_{\min}(J(y))\). Conditional on the trace-free part, the remaining scalar shift of the Hessian has a Gaussian density of bounded height uniformly in w. Thus \(E_w l^{-b'}\le C_{b'}\) for every \(0<b'<1\). The integral of q inside the ball of radius \(s_y\) about y is bounded deterministically. Let Y be its integral over U in one shell \(r\le u<2r\), \(r\ge s_y\). Then
\[
 E_w Y\le C,\qquad E_w(lY)\le C(1+|w|)(s_y/r+r^\alpha).             \tag{L}
\]
Indeed \(V=P(z)/u\) has conditional density bounded above. For a shortest unit direction e from y to z,
\(J(y)e-(P(z)-P(y))/u\) has rms \(O(u^\alpha)\) before the further conditioning. Regression against the displayed pair gives conditional expected norm at \(V=t\) bounded by \(Cu^\alpha(1+|w|+|t|)\), since \(s_y/u\le1\). Therefore
\[
 E_w[l\mid V=t]\le |t|+(s_y/u)|w|+Cu^\alpha(1+|w|+|t|).
\]
Integrate with weight \(\sigma(z)^{-d}(1+u|t|/\sigma(z))^{-m}\), using \(m>d+1\) and \(\sigma(z)\le C(s_y+u^{1+\alpha})\), to get (L).

Let \(\theta=v-1\in(0,1)\) and choose \(0<\lambda<\min(1,(1-\theta)/\theta)\). Twice applying Hölder gives
\[
 E_w Y^\theta\le
 (E_w[l^\lambda Y])^\theta
 (E_w l^{-\lambda\theta/(1-\theta)})^{1-\theta}
 \le C\{(1+|w|)(s_y/r+r^\alpha)\}^{\lambda\theta}.
\]
The sum over dyadic r from \(s_y\) to the diameter is uniformly bounded by \(C(1+|w|)^{\lambda\theta}\). Subadditivity controls \(E_w(\int_U q)^\theta\). Multiply by \(q(y)\) and integrate the bounded density of \(P(y)\), changing variable to w. The cost is bounded by \(C\int(1+|w|)^{-m+\lambda\theta}dw<\infty\). Integrating y proves (K).

### Weighting by local scale

Define a probability law and normalized loss by
\[
 \frac{dP_*}{dP}=\frac{\sigma(X)^2}{M_T},\qquad
 L_T=\frac{D T^{2/d}}{\sigma(X)^2},\qquad
 E_* L_T=\frac{T^{2/d} ED}{M_T}.
\]
This weights the regions which actually contribute to the risk. The distribution of the translated field \(f(X+\cdot)\) is unchanged by independence from the uniform X. In particular all shape, separation and curvature events at X have their original probabilities. The translation-invariant Hessian modulus remains tight. Formula (E), applied with the deterministic factor \(\sigma(x)^2/M_T\), shows
\[
 G_X=O_{P_*}(1),\qquad \|f-\bar f\|_{C^2}=o_{P_*}(1).
\]
For the second assertion the conditional residual given \(g(x)=0\) is centered, with pointwise standard deviations uniformly small by (D) and increments controlled by the prior. Its \(C^2\) norm tends to zero in every fixed moment uniformly in x by the finite-net argument and Gaussian increment bounds. The determinant weight costs only Hölder.

Write \(w=\arg\max\bar f,\ B=-D^2\bar f(w),\ U(z)=S(z)/\sigma(z)^2\), with arbitrary measurable choices on failures. Under \(P_*\), consistency gives \(w-X=o_{P_*}(1)\) and \(B-A=o_{P_*}(1)\). The gradient equation for the posterior mean at w and \(|\hat g(X)|\le \sigma(X)G_X\) now give
\[
 |w-X|=O_{P_*}(\sigma(X)),\qquad
 \sigma(w)/\sigma(X)=1+o_{P_*}(1),\qquad U(w)-U(X)=o_{P_*}(1).        \tag{M}
\]
The scale ratio uses the Lipschitz property of \(a_0\) and \(\sigma(X)/a_0(X)\le(\sup a_0)^\alpha\to0\). The last assertion follows by comparing directional residual standard deviations at any two deterministic points, whose difference is at most \(o(1)\) times their distance by (D) on the residual Hessian. This is a deterministic inequality on S, so random arguments are allowed. The upper bound \(U\preceq C I\) is uniform. We impose no uniform lower eigenvalue bound.

For each fixed backup fraction \(0<\rho<1-p\), the grid and the draws from \(q/Q\) of the proposed criterion give **uniform integrability under** \(P_*\) of the backup loss in the units of \(L_T\). Here are details for the borderline dimension two. For any fixed \(k\ge0\), \(G_X^k(1+Q)\) is uniformly integrable under \(P_*\). To apply (E), split Q at x into radii up to \(K\sigma(x)\), between that and \(\delta\), and beyond \(\delta\). For fixed K the inner integral is bounded by \(C K^d\) for large T. The middle contribution multiplied by \(G_X^k\) has expectation at most \(C_k(K^{-1}+\delta^\alpha)\) by (I). The outer integral multiplied by \(G_X^k\) has bounded moment of some order above one for each fixed \(\delta\), by (K), (E) and Hölder with the remaining Gaussian factors. These are legitimate continuous weights for (E) since moving spherical boundaries have zero volume. Approximation in \(L^1\) proves the assertion. On a hit the backup comparison now has envelope
\[
 C_\rho G_X(1+QG_X^m)^{2/d} E_0^{2/d}
 \le C_\rho G_X^{m+1}(1+Q) E_0^{2/d},
\]
where \(E_0\) is independent unit exponential. On a miss the expected contribution under \(P_*\) is at most \(C_\rho (Tb^2)^{-1} E_*[G_X(1+QG_X^m)]=o(1)\), since \(\sigma\ge b\). All sampling coins stay independent under \(P_*\).

### Conditional posterior under the weighted law

Let \(\mathcal D\) include the first readings and policy coins. Although the posterior under \(P_*\) is generally non-Gaussian, its conditional total variation distance from the original posterior tends to zero in \(P_*\)-probability. We only need the following local argument. Let \(C_N=\{d(X,w)\le N\sigma(w)\}\). By (M),
\[
 \lim_{N\to\infty}\limsup_T E_* P_*(C_N^c\mid\mathcal D)=0.
\]
The same statement holds with the **inner** conditional probability computed under P. Indeed, except on data of arbitrarily small \(P_*\)-probability, \(\bar f\) has a fixed positive gap outside a small fixed neighborhood of w and is uniformly strongly concave in a larger neighborhood. Choose the constants by the unchanged shape law at X and \(C^2\) consistency. Given these data under P, the centered residual has \(o_P(1)\) norm in \(C^2\) uniformly, and its gradient at w has rms at most \(C\sigma(w)\). The gap, the gradient equation and concavity give the desired conditional tail. For fixed N on \(C_N\), \(\sigma(X)^2/\sigma(w)^2=1+o(1)\) uniformly by Lipschitz continuity of \(a_0\). Hence the two conditional laws further restricted and normalized on \(C_N\) differ by \(o(1)\) in total variation. The two discarded probabilities bound the remaining error, also covering a zero-mass restriction. This proves the assertion without assuming any bound on the weighted mass of bad posterior centers.

On any fixed compact positive spectral restrictions on \(B,U(w)\), it follows that
\[
 Y=B^{1/2}(X-w)/\sigma(w),\quad \Gamma=B^{-1/2}U(w)B^{-1/2},
 \quad d_{\rm TV}(\mathcal L_*(Y\mid\mathcal D),N(0,\Gamma))=o_{P_*}(1).
                                                                    \tag{N}
\]
Indeed apply §3 of the linked two-batch proof under the original posterior with scale \(\sigma(w)\). The conditional residual decomposition there has \(\|k\|_{C^2}=o(1)\) uniformly by (D), the independent remainder is small in \(C^2\), and \(D^2\bar f\) has a tight modulus under the data law induced by \(P_*\). The conditional tail just proved under P supplies the exhaustion of fixed balls. The critical-point map and its derivative converge on each ball to the corresponding linear approximation, giving (N) after conditional law comparison. On spectral restrictions on B alone there is also the weaker approximation
\[
 Y=B^{-1/2}\nabla f(w)/\sigma(w)+o_{P_*}(1),                          \tag{O}
\]
by Taylor expansion and (M). Conditionally on \(\mathcal D\) the leading term has law within vanishing total variation of \(N(0,\Gamma)\) by the comparison above. The error in (O) will only be used on fixed-size boxes.

### Counting, clipping and nearly singular covariance

Let \(a_{\max}=\sup a_0\). Its Lipschitz property yields \(M_T\gtrsim a_{\max}^{d+j}\). Thus for any fixed N the expected fraction under \(P_*\) of first visits within \(N\sigma(X)\) of X is at most
\[
 C N^d(\sup\sigma)^{d+2}/M_T
 \le C N^d a_{\max}^{d(\nu-2)}=o(1).
\]
Choose \(N=N_T=a_{\max}^{-(\nu-2)/2}\to\infty\). Then \(N_T a_{\max}^{\nu-2}\to0\) and \(N_T\sup\sigma\to0\), so this count bound still vanishes, also with \(3N_T\). The [independent check](tilt_audit.md) shows why controlling the latter product alone is insufficient. By (M), the number of all visits within \(N_T\sigma(w)\) of w is at most \((1-p+o_{P_*}(1))T\). Outside that ball the normalized loss exceeds any fixed clipping threshold with probability tending to one, by the unchanged shape law, local quadratic growth and (M).

Put
\[
 F_T=(\det A)^{-1/d}(\det U(X))^{1/d}.
\]
This family is uniformly integrable under \(P_*\) since \(U\preceq CI\) and A has its original distribution. On each compact restriction on B, \((\det\Gamma)^{1/d}=F_T+o_{P_*}(1)\) by (M), with convergence in mean there. Also
\[
 E_*F_T=H\,\int(\det S(x))^{1/d}dx/M_T.
\]
On compact positive spectral restrictions on \(B,U(w)\), apply §4 of the two-batch proof with scale \(\sigma(w)\), the preceding count bound, and (N). The scale change from \(\sigma(X)\) costs \(o_{P_*}(1)\) in bounded clipping by (M). With \(\eta T\) safety centers the lower bound on these data after removing the clipping is the expectation there of \(Z_d F_T/[2(1-p+\eta)^{2/d}]\), up to a vanishing error. More precisely the liminf of the difference is nonnegative after the clipping limit. On a compact B restriction the omitted part with \(\lambda_{\min}(U(w))<\tau\) contributes at most \(C_B\tau^{1/d}+o(1)\) to \(E_* F_T\) by the determinant comparison. The omitted B tail costs arbitrarily little by uniform integrability. Exhaust the restrictions and send \(\eta\downarrow0\). No auxiliary grid is needed in the lower bound.

For the upper bound fix \(\rho>0\) for the backup, leaving \(k\sim(1-p-\rho)T\) main placements. The backup controls the upper tails of \(L_T\) uniformly for all main lists. For a fixed clipping level, on a compact B restriction with \(\lambda_{\min}(U(w))\ge\tau>0\), §5 and (N) give the upper bound by the expectation there of \(Z_d F_T/[2(1-p-\rho)^{2/d}]\) up to \(o(1)\).

For \(\lambda_{\min}(U(w))<\tau\) on the same B restriction, a shrinking covariance direction may invalidate (N). Instead use an eigenbasis of \(\Gamma\) and a centered box with half-lengths R in \(d-1\) directions and \(R\sqrt\tau\) in its least-variance direction. Here R denotes a fixed large scalar. The largest variance is bounded by \(C_B\), the smallest by \(C_B\tau\). For fixed R and \(\tau>0\), (O) and Gaussian tails give probability outside this box on the indicated data at most \(C_d e^{-c_B R^2}+o(1)\). Use the half-sized box for the Gaussian comparison to allow the approximation error. Cover the full box by at most k grid centers at distance \(C_d R\tau^{1/(2d)}k^{-1/d}\) for large enough T. This follows by rounding down the per-axis counts proportional to the side lengths at fixed volume per cell. Map the centers back as in §5. Inside the box Taylor's inequality on bounded Hessian events gives normalized loss at most \(C R^2\tau^{1/d}\) up to vanishing errors by (M). The exceptional Hessian probability is arbitrarily small by the unchanged shape law. Measurable eigenbases can be selected by taking ordered eigenvalues and applying Gram–Schmidt to projected coordinate vectors, with deterministic tie rules.

For precision, choose the backup fraction first and remove its tail to any requested tolerance by fixing a large clipping level. Then choose the B and Hessian bounds, then R large, then \(\tau\) small, all before taking the horizon limit. The upper bound follows for the infimum with \(1-p-\rho\) in place of \(1-p\). A slow diagonal and \(\rho\downarrow0\) give (J) with the first list unchanged.

### Consequence for designs satisfying (2)

Condition (2) already implies \(\sup R\to0\), by convergence in probability of \(R/h\) and the Lipschitz bound. It gives \(S(X)/b^2\to C_p I\) in probability under the original law by §7. Hence for every fixed \(L>2L_0\), writing \(I_T=\int_{R>Lh}(R/h)^j\), there are constants \(0<c<C<\infty\) such that
\[
 C_*+c I_T-o(1)\le \inf ED/r^2\le C_*+ C I_T+o(1).
\]
Indeed \(V_T=(\det S)^{1/d}/b^2\) converges in Haar probability to \(C_p\), and \(c(R/h)^j\le V_T\le C(a_0/h)^j\). For the lower bound integrate off \(R>Lh\) with fixed clipping above \(C_p\), and add the lower bound on that exceptional set. For the upper bound integrate over \(a_0\le 2Lh\) by bounded clipping and use the envelope tail inequality elsewhere. The \(o(1+I_T)\) remainder in (J) is absorbed by adjusting the constants and retaining \(o(1)\). This gives an independent route from (J) to the sufficiency of (A) and to a quantitative penalty. The necessity of (2) for sharpness still comes from the original two-batch proof.
