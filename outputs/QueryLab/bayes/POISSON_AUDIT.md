# Independent review of Gaussian Voronoi ranking

## Verdict

I find no failed implication in [POISSON](POISSON.md), [CHARTS](CHARTS.md), or the conditional argument they use from [POSTERIOR_M](POSTERIOR_M.md). This verdict concerns the displayed assumptions and absolute errors. I did not verify the separate statistical construction of a contracting posterior or an efficient design.

The independence of the anchor has a sharp role. With the entire torus available for a center chosen after seeing the cloud, the uniform profile holds **if and only if** \(Nb^m/\log N\to\infty\), still assuming \(b\to0\) and \(n=Nb^m\to\infty\). A proof follows below. The same threshold applies to the projected profile for the class permitting any anchor on the fixed manifold. The original proofs need only \(n\to\infty\) because they localize at a cloud-independent anchor.

## Checks against the stated proofs

* **Scaling and the Palm mark.** The added-site cell has mean one by integrating the void probability. Its law under a fixed positive definite metric is unchanged by a Euclidean linear map of determinant one. This is the volume at a typical nucleus. Using the size-biased volume at a uniform query point would give an incorrect positive-part integral. The change of variables in the local sum contributes \(s=\sqrt{\det\Sigma}\), cancelling the factor \(1/s\) in the Gaussian density and changing the threshold to \(st\). This gives \(H_m(K/(ns))\).
* **Arbitrary deterministic cloud growth.** In the clipped moment calculation the diagonal costs \(O(1/n)\). Two fixed distinct scaled nuclei separate by a diverging number of spacings since \(b/r=n^{1/m}\to\infty\). The clipped marks are bounded, permitting the diagonal neighborhood to be ignored by dominated convergence. Unit mass at threshold zero bounds the entire clipping error for every threshold. Neither a uniform bound on the largest cell nor a union over all sites occurs. In particular \(N\) can grow faster than any power of a statistical horizon, and \(n\) can diverge arbitrarily slowly.
* **Adaptive metrics.** On the covered region the two winning lifts are within \(Rr\) of the query. Even if a losing site would use another lift at the other metric, a winning lift beats every lift of the loser. The pair thus gives valid opposite inequalities. The \(|d|\) factor in the sign error cancels the lower bound for the slab normal. The bound for the integral is simultaneous because it removes the slab orientation before optimizing. Taking the union over possible normals at each query would break that argument. A fixed base metric with only its perturbation depending on the query is covered. The near-tie argument below gives an alternative proof.
* **Projection.** The Jacobian-corrected chart makes the local nuclei exactly uniform. The auxiliary outside-patch points cannot affect a covered query in a bounded scaled ball. Localizing before the map and pairing \(y\) with \(C(y)\) makes the relevant error on differences of points multiplicative. Shifting nuclei alone would require more control. The common mass estimate uses the Jacobian on the whole query ball in a single change of variables. Hence neither \(a\), the tangent error nor the center discrepancy has to be small compared with \(r\). The absolute scale of the projected center discrepancy for matching the actual index probabilities is \(o_P(b)\). A displacement of one Gaussian standard deviation can change a halfspace mass by a constant as the example in CHARTS shows.
* **Fitted geometry.** At the common point \(y_w\) the two charts have derivatives differing by \(o_P(1)\) after alignment, and values differing by \(o_P(b)\). Transport to zero over \(O_P(b)\) with bounded second derivatives preserves these errors. This justifies comparing the pulled-back metric, covariance and normalized center simultaneously. The polar frame need only exist on the high-probability event of close tangent projectors. Use the stated arbitrary fallbacks elsewhere.
* **Monte Carlo.** The proof-only subset of nuclei near the independent anchor has expected size \(O_A(n)\) even when the fit is cloud-dependent. Independent simulation conditional on the fit gives the stated expected error for \(J/n\to\infty\). This compares all list sizes by one mass-vector bound. It supplies no computational guarantee for constructing or visiting the list.

## Conditional posterior

The crucial separation is between the conditioning used for Gaussian regression and the conditioning used for nearest-site spacings.

1. Fix the full transcript, cloud and learner randomization. Adaptive Gaussian observations with fresh independent noise give the product likelihood at the realized actions. More generally the corollary explicitly assumes the centered residual is conditionally Gaussian. Extra information must preserve that assumption. Use a data-measurable frame at \(w\) to take the gradient covariance, and rotate the resulting tensors together if needed. Conditioning a gradient expressed in a hidden truth-dependent frame would be a different operation.
2. Conditional Gaussianity and the vanishing conditional tail of the \(C^2\) norm imply uniformly vanishing pointwise conditional standard deviations of coordinate derivatives. Regression on the standardized gradient therefore gives \(\max_j\|g_j\|_{C^2}=o_P(1)\) even without a Hessian rate. Conditional on the data and independent residual field \(H\), the coefficient \(Z\) remains standard normal. On any fixed parameter ball the fitted maxima vary by \(O_P(b)\), by local strong concavity at the fitted maximum and the gradient \(Bz\). Here \(B=S_w^{1/2}\).
3. In normal coordinates, the derivative of \(U(z)=B^{-1}M_0y(z)\) satisfies
   \[
   DU-I=B^{-1}(M_0-A_z) A_z^{-1}Q(y(z))+B^{-1}(Q(y(z))-B).
   \]
   The two terms vanish uniformly since \(\|B^{-1}\|=O_P(1/b)\), \(Q(y)-B=o_P(b)\), \(A_z-M_0=o_P(1)\), and \(A_z^{-1}\) stays tight. The modulus of continuity of the true Hessian here follows from the fixed path law. The good event for injectivity and change of variables can be defined using only the data and \(H\), even though closeness to the true path proves its high probability. Common mass on a fixed ball, then Gaussian tail removal, gives mean conditional total variation. A displacement estimate alone would be insufficient for a very dense cloud.
4. For the ratio test, condition only on the true path. The cloud is then iid. The second nearest true Hessian distance lies in the gate with probability tending to one since \(r=o(b)\), \(|w-X|=O_P(b)\) and \(b=o(a)\). The relative errors for the fitted distance and actual loss are simultaneously small there. With \(u=\sqrt{(1-\epsilon)/(1+\epsilon)}\), the limiting probability of an insufficient relative separation is \(1-u^m\). A union bound handles dependence of all fit errors on the cloud. Applying the fixed data-measurable winner map contracts the conditional total variation, and the tower property handles the mismatch. The factor in the profile follows from \(b^m\sqrt{\det\Sigma_0}=\sqrt{\det S_w}/\det M_0\).

No part of this conclusion gives a relative asymptotic for a vanishing success probability. Nor does it ensure that a list chosen after seeing the data was already visited.

## Extension and boundary of the result

### A local probability bound

Fix the allowed compact matrix bounds, a bounded range of scaled shifts and an error tolerance \(\epsilon>0\). At one deterministic anchor, the probability that the uniform flat profile error exceeds \(\epsilon\) is at most
\[
 C_\epsilon \exp(-c_\epsilon n)
\]
for sufficiently small \(b\) and large \(n\). This includes both thresholds and list sizes. The constants need no rate of convergence for the fixed-parameter Palm calculation.

To see this, fix \(A,R\) and parameters and take the clipped functional \(G_N^{A,R}(t)\) of POISSON. For all sufficiently large \(n\) it depends only on the cloud inside the ball of radius \((A+1)b\) around the anchor. An insertion there changes the functional by at most \(C_R/n\). In fact, an old clipped winner losing mass to the inserted site must be within \(Rr\) of the query, so the query is within \(\sqrt{\beta/\alpha}Rr\) of the inserted site. All such losses together are bounded by the Gaussian mass of that ball. The new clipped site's mass is bounded by the mass of its own \(Rr\) ball. Use the \(Cb^{-m}\) density bound and the unit Lipschitz property of \(p\mapsto(p-t/n)_+\). The same estimates hold for deletions with the normalization and radii kept fixed.

Let \(J\) be the number of sites in the local ball. It is binomial with mean \(v_A n\), \(v_A=\kappa_m(A+1)^m\). Conditional on \(J=j\), the local sites are iid uniform. Replacing one site costs at most \(2C_R/n\). For \(j\le 2v_A n\) bounded differences gives an exponential tail in \(n\) for any fixed tolerance about the conditional mean. The case \(j=0\) is deterministic. The conditional means \(g(j)\) are \(C_R/n\)-Lipschitz in \(j\) by the insertion coupling. Thus
\[
 |g(j)-E g(J)|\le (C_R/n)(|j-v_A n|+\sqrt{v_A n}).
\]
Binomial concentration gives the same exponential bound about the unconditional mean. By the original first-moment limit, choose \(A,R\) large enough that the omitted expected mass at threshold zero is small. The omitted mass is controlled by the actual clipped statistic at zero and so has the same high-probability control. A finite threshold grid and monotonicity suffice, including the tail.

For the metric net, write \(d_1\le d_2\) for the first two distances at a fixed base metric. If a change by at most \(\delta\) in operator norm changes the winner, then
\[
 d_2\le (1+C\delta)d_1
\]
by relative comparison of quadratic forms. At a fixed query the probability of this event is at most \(1-(1+C\delta)^{-m}+O(e^{-cN})\) uniformly over the compact metric set. Indeed the second distance lies in a fixed small ellipsoid except with exponentially small probability, and conditional on it the inner point is uniform in that ellipsoid.

For a fixed metric-net point and Gaussian-net point, integrate over queries within \(Ab\) of the anchor the indicator
\[
 \mathbf 1\{d_1>Rr\ \text{or}\ d_2\le(1+C\delta)d_1\}.
\]
Its expectation is bounded by \(C'\delta+Ce^{-cR^m}+Ce^{-cN}\). The integrand depends only on sites within distance \((1+C\delta)Rr\) in the base metric, even where the first alternative holds. Hence this integral has the same local insertion bound and concentration as above. The omitted Gaussian tail is uniformly small for large \(A\). For a nearby Gaussian, the total variation change is uniformly small by the density estimate of POISSON. A finite net now suffices for all metrics, covariances and shifts. The exact infimum identity gives the uniform ranked-sum assertion. This argument also permits a perturbation chosen separately at each query around one base metric.

### Sufficiency for all centers

Cover the torus by \(O(b^{-m})\) deterministic anchors at mesh \(b\), and allow shifts of scaled norm at most a fixed covering constant. The probability that any one bound fails is at most \(C_\epsilon b^{-m} e^{-c_\epsilon n}\), tending to zero for \(n/\log N\to\infty\). All profile errors are bounded, giving convergence in mean as well.

The projected version follows with a finite \(b\)-net on the fixed compact manifold, of the same order of cardinality. For each net point use its own volume coordinates and auxiliary uniform sites. Simultaneous control uses a union bound, so no independence between these couplings is needed. Replacing the true anchor by its nearest net point adds at most a constant to the scaled center bound and \(O(b)\) to the tangent tolerance. To obtain the exponential bound for the chart comparison (5), keep the deterministic common-mass estimate of CHARTS. On the paired central ball, when a reference neighbor is within \(Rr\) in the base metric, both winners are retained local points. For every such pair,
\[
 (1-C\eta_N)\|L(y-u)\|_M
 \le\|C(y)-C(u)\|_M
 \le(1+C\eta_N)\|L(y-u)\|_M .
\]
Here \(\|v\|_M^2=v^\top Mv\). A switching query must have two nearly equal closest distances in the pulled-back metric. Passing to its fixed \(\delta\)-net point only enlarges the ratio to \(1+C'(\delta+\eta_N)\). If the net's nearest site lies within \(Rr\), the reference nearest site lies within \(2Rr\) for small \(\delta\), which suffices for the gate. Thus the preceding concentrated indicator, increasing constants and taking \(\eta_N\le\delta\), bounds both uncovered and switching mass. This proves simultaneous chart control. It concerns the Gaussian mass law. The conditional posterior argument still uses independence of the path and sites.

### Necessity, including the logarithmic window

Suppose along a subsequence \(n\le C\log N\). Choose a fixed small \(A>0\) with \(\kappa_m A^m C<1/2\). Pack at least \(c(Ab)^{-m}\) disjoint balls of radius \(Ab\). In each ask for one site within \(Ab/4\) of its center and all other sites outside the outer ball. Write \(q=\kappa_m(Ab)^m\), \(p=q/4^m\). The single and joint event probabilities for two distinct balls are
\[
 Np(1-q)^{N-1},\qquad N(N-1)p^2(1-2q)^{N-2}.
\]
The expected number of qualifying balls is at least \(c'N\exp(-Nq+o(1))\to\infty\). The joint probability divided by the product of the marginals is \(1+o(1)\), since \(Nq^2=o(1)\). The second moment gives at least one qualifying ball with probability tending to one. Select the first qualifying center and use identity covariance and metric. The isolated site wins all queries within \(Ab/4\) of the center. Hence
\[
 P_1\ge \Pr(|Z|<A/4)>0,\qquad H_m(1/n)\to0
\]
for a standard \(m\)-variate Gaussian \(Z\). If \(n=o(\log N)\), take \(A\to\infty\) slowly enough that \(A^m n=o(\log N)\). The same proof gives \(P_1\to1\).

On the manifold use disjoint ambient balls centered on the manifold. Take fixed \(A\) for necessity. For the stronger sublogarithmic conclusion take \(A\to\infty\) slowly enough that also \(Ab=o(a)\). Their volume fractions are \(\kappa_m(Ab)^m(1+o(1))\) uniformly by the compact smooth graph representation. Use strictly smaller \(A\) if necessary. The pairwise ratio estimate remains uniform with unequal fractions. Project onto the exact tangent at the selected center and use \(v=X\). The single central site is retained. Every other retained site has projected distance at least \((1-o(1))Ab\) by the graph expansion on the shrinking gate. Thus the same fixed positive lower bound applies. This proves necessity for the projected profile. On either space one can use any allowed fixed metric and covariance by replacing both inner radii \(Ab/4\) by \(cAb\), with \(c>0\) small enough that \(2c\sqrt\beta<(1-2c)\sqrt\alpha\). The corresponding Gaussian ball still has fixed positive probability.

### Two other limits of adaptivity

**Bandwidth chosen from the cloud.** At an independent anchor the local probability bound permits a random bandwidth with \(b\to0\) and \(Nb^m\to\infty\) in probability. Choose deterministic \(\ell_N\to\infty\), \(u_N\to0\) such that \((\ell_N/N)^{1/m}\le b\le u_N\) with high probability. Use a dyadic bandwidth grid starting at \((\ell_N/N)^{1/m}\). At a grid point \(b_0\le b<2b_0\) absorb the ratio into \(h'=(b/b_0)h\), \(\Sigma'=(b/b_0)^2\Sigma\). The same masses result and \(Nb_0^m\sqrt{\det\Sigma'}=Nb^m\sqrt{\det\Sigma}\). For the threshold law replace \(t\) by \(t(b_0/b)^m\). The sum of failure bounds is at most \(C_\epsilon\sum_{j\ge0}\exp(-c_\epsilon 2^{mj}\ell_N)=o(1)\). Fixed cloud size at each horizon is understood.

**Unbounded anisotropy.** Let \(m\ge2\), \(b=N^{-1/(2m)}\), \(M=\operatorname{diag}(1,N^{-6},\ldots,N^{-6})\) and \(\Sigma=I\) on the flat torus. Unless the two nearest absolute first-coordinate distances differ by at most \(C_m N^{-3}\), the first-coordinate winner is also the full metric winner. At each fixed query the distances are iid uniform on \([0,1/2]\), so this exception has probability \(O(N^{-2})\) by the spacing law. Integrating gives vanishing expected disagreement. With high probability the largest first-coordinate circular spacing is \(O(\log N/N)\), by a union bound over empty arcs starting at sample sites. The marginal Gaussian density is at most \(C/b\). Thus for \(K=\lfloor n\rfloor\) the top first-coordinate masses sum to at most \(O(b^{m-1}\log N)=o(1)\), while \(H_m(K/n)\to H_m(1)>0\). This exhibits the need for control of metric shape. Multiplying the whole metric by a positive scalar leaves every winner unchanged.
