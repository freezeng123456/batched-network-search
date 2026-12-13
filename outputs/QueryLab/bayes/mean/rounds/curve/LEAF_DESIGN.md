# Divergence at every leaf of a network

Use the [two-batch design notation](DESIGN.md). Fix an arbitrary leaf of a fixed metric graph and let x be distance along its edge. For \(\alpha=\nu-2\in(0,1)\) there is a graph-dependent \(\beta>0\) such that
\[
 c x^{\alpha-1}\ \le\ w(x)\ \le\ C x^{\beta-1}
 \qquad (x\downarrow0).
 \tag{1}
\]
The upper bound follows from [the geometric comparison](graph_jets.md), equations (6)–(7). We prove the lower bound. In particular, the optimal first density diverges at each leaf and vanishes at each vertex of degree at least three. We do not identify the precise leaf exponent here.

The [interval argument](leaf_weight.md) uses the sign of a covariance with a distant value that is transparent for a Neumann interval, where all cosine modes have their largest absolute values at the endpoints. The same mode-by-mode sign need not be available on a graph. We replace that step by a Gaussian comparison with one shared random variable. Its coefficients have opposite signs on the two pieces of the graph. The price of the replacement is a bounded perturbation of the local correlation estimates.

## Local structure

Use \(D_s=f'(s)/s,\ D_0=f''(0)\) near the leaf, \(p=2\alpha\), and \(P\) orthogonal projection off \(D_x\). Thus \(P f\) has the conditional law given \(f'(x)=0\). Put \(m_s=\max(s,x),\ d_s=|s-x|/m_s\), and
\[
 Y_s=\operatorname{sgn}(s-x)P D_s/d_s,\qquad Y_x=xP D'_x .
\]
The process is continuous, interpreting \(s=0\) by continuity. Every local estimate in sections 1–3 of [the interval proof](leaf_weight.md) that uses the expansion of the covariance of D carries over to this graph.

Here is the justification. The covariance kernel of \(f''\) has spectral multiplier \(m(k)=k^4(1+k^2)^{-\nu-1/2}\) on frequencies \(k=\sqrt{\Delta_\Gamma}\). On a short initial subinterval of the incident edge it differs from that for the unit Neumann interval by a smooth kernel, even in both coordinates. Indeed, split the Fourier transform of m in its time variable by an even smooth cutoff equal to one near zero and supported at times strictly shorter than the distance from this subinterval to the other endpoint in either graph. For these times the wave kernels agree by even reflection at the leaf and the one-dimensional wave equation, as in [the local spectral proof](DESIGN.md). The omitted transform is Schwartz. To see this for any time derivative of order j, integrate the Fourier transform of \(k^j m(k)\) by parts sufficiently many times to make the differentiated symbol integrable, working as distributions away from time zero. The symbol and all its derivatives are smooth with polynomial orders decreasing by one per derivative. The omitted frequency multiplier therefore decays faster than every power, giving a smooth even residual by the edgewise eigenfunction estimates and the cosine form at the leaf. Averaging the two coordinates of the kernel from zero to s and zero to t proves the same covariance expansion (1) in the interval proof, with a different smooth remainder.

It follows that for all \(s,t,x\in[0,b_0]\), \(0<x\) and fixed sufficiently small \(b_0\),
\[
 c\min(m_s,m_t)^p\le E Y_s Y_t\le C\min(m_s,m_t)^p .
 \tag{2}
\]
For any point y outside that initial interval let \(V_y=P(f(y)-f(x))\). Uniformly in such y,
\[
 |E[Y_s V_y]|\le C_0 m_s^p,\qquad s\le b_0.
 \tag{3}
\]
Indeed the unprojected covariance of \(D_s-D_x\) with the contrast is \(O(|s^2-x^2|)\) by the leaf cosine formula, uniform eigenfunction bounds and summability of \(\sum k_j^4(1+k_j^2)^{-\nu-1/2}\). The projection term is \(O(m_s^p d_s)\) by (4) of the interval proof and bounded rms contrasts. For \(x\le y\le b_0\) on this edge define V the same way. Its cross covariance is nonnegative since \(V_y=\int_x^y tP D_t\,dt\) and (2) applies.

## A comparison that permits either sign far from the leaf

Take a smooth graph function \(\psi\) equal to zero up to \(b_0/2\), increasing smoothly to one by \(b_0\) and one everywhere else. It belongs to the graph covariance Hilbert space, with the vertex conditions for every power. Set \(c_0=(2\|\psi\|_{\mathcal H})^{-1}\). For \(x<b<b_0/2\) let the near block consist of Y on \([0,b]\) and the far block consist of V on the rest of the graph, including b. Put
\[
 a_s=K E[Y_sY_b],\qquad c_y=c_0\psi(y).
\]
By (2) and (3) one fixed large K makes \(-a_s c_y\le E[Y_s V_y]\) for all pairs in the two blocks, independent of b and x. Choose b sufficiently small after K. The covariance forms
\[
 \Sigma_{\rm near}=\operatorname{Cov}(Y)-aa^\top,\qquad
 \Sigma_{\rm far}=\operatorname{Cov}(V)-cc^\top
\]
are positive semidefinite, even dominating half the respective original forms. For the first, Cauchy–Schwarz costs \(K^2 E Y_b^2\le C K^2 b^p\). For the second use the Hilbert test \(\psi\), annihilating \(D_x\) with \(\psi(x)=0\). Thus any linear combination of V has standard deviation at least the corresponding absolute combination of \(2c_y\). Take independent centered continuous Gaussian processes U,W with these covariances, and an independent scalar standard normal Z. Continuity follows for example by taking the Gaussian regressions with a noisily observed scalar of unit variance giving the subtracted covariance.

The comparison blocks \(U_s+a_sZ,\ W_y-c_yZ\) have the original within-block covariances and smaller or equal cross covariances. By the finite-grid Gaussian comparison in the interval proof and path continuity,
\[
 \Pr(Y\le0,\ V\le0)
 \ge \Pr(U+aZ\le0,\ W-cZ\le0)
 \ge \Pr(-1\le Z\le0)\Pr(U\le0)\Pr(W\le-c).
 \tag{4}
\]
The left event implies global maximality at x. For the far probability use a smooth function \(\varphi\) equal to zero near the leaf, \(-1\) from b onward, with transition inside \([b/3,2b/3]\). When \(x<b/3\) this direction annihilates \(D_x\). The same test argument and covariance domination show that W can be written as a nonzero constant multiple of a scalar standard normal common to the entire far block plus an independent residual. The residual has uniformly bounded expected supremum by the graph increment and variance bounds or by representing W as the regression residual above, then regressing out the common scalar. A sufficiently negative common scalar has a fixed chance of ensuring \(W\le-c\). The constants can depend on b.

## Cost of keeping the near derivatives on the correct side

In the near covariance the removed product satisfies \(0\le a_s a_t\le C K^2 m_s^p m_t^p\). For small enough b, (2) therefore holds for U with new constants. On \([0,Ax]\) for fixed large A the expected supremum of \(x^{-\alpha}|U_s|\) stays bounded by regression or the increment argument for Y in the interval proof. Regressing on \(U_x\) proves that the probability of nonpositivity on that part is bounded below uniformly. Cross covariances with \([Ax,b]\) remain positive, so the product comparison applies.

For \(Ax\le s\le t\le b\) use \(\widetilde U_s=d_s U_s\), with the same signs as U. Its covariance differs from that of \(P D_s,P D_t\) by at most \(C K^2 s^p t^p\). Thus estimate (6) in the interval proof for the standardized correlations still holds with a larger C. The close-point estimate remains valid as well. The covariance of \(\widetilde U\) is dominated as a quadratic form by that of \(P D\) on this interval, so its \(L^2\) derivative norm is at most \(C s^{\alpha-1}\), while its standard deviation is bounded below by \(c s^\alpha\). Normalization gives the same \(O(1/s)\) derivative bound. Increase A and decrease b if needed. The deterministic time change and Brownian reflection argument of section 3 of the interval proof now give \(\Pr(U\le0)\gtrsim x^\alpha\). Inserting this into (4) and multiplying by the derivative density of order \(1/x\) proves (1).

For a fixed connected finite graph this also characterizes when a uniform first grid has the best two-batch leading coefficient. A graph with no leaves and no branches is a circle after removing degree-two labels. Arclength translation then makes the weight constant. Every other connected graph has a vanishing or diverging weight at some end, while (4) in the design proof gives positive finite integral, so a uniform grid loses strictly.

