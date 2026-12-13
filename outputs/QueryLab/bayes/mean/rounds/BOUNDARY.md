# A variational coefficient at the batch boundary

This note addresses the equality case left open in [the strict-penalty argument](SATURATION.md). It proposes a formula for the optimal coefficient using a decision problem with a fixed number of stages and no horizon parameter. The formula is infinite dimensional. It does not identify the optimizing measures in closed form.

## 1. Model and scales

Use the known flat unit torus, dimension \(d\ge2\), centered real Gaussian field with covariance operator \((I+\Delta)^{-s}\) with \(s=d/2+\nu,\ 2<\nu<3\), independent unit Gaussian observation errors, continuum queries and all T visits counted. With \(m+1\) batches let \(a_0=0,\ a_j=(\nu-1)(1+d a_{j-1})/(2\nu+d)\) up to \(j=m\). Assume
\[
 a_{m-1}=1/(2\nu),\qquad a_m=(\nu-1)/(2\nu).
\]
In particular \(m\ge2\). Set \(b_j=T^{-a_j},\ h_j=b_j^{1/(\nu-1)}\), \(b_0=1\). On every measurement stage \(T h_j^{2\nu+d}=b_{j-1}^d\). For \(j<m\), \(\delta_j=h_j/b_{j-1}\to0\). At j=m, \(h_m=b_{m-1}\) exactly. The final batch is for placement. Write \(\gamma=2/d+2a_m\) and \(D_T\) for the optimal policy's true best-visit gap when discussing the infimum. Use \(\inf_\pi E D_T\) to allow approximate optima.

## 2. The decision problem

Let \(U(\mu)\) be the d by d matrix in [local energy](local_energy.md). Its directional variance in direction u is
\[
 \sup_{g\in C_c^\infty,\ g\ne0}
 \frac{|u^\top\nabla g(0)|^2}
      {\|g\|_{\dot H^s}^2+\int |g|^2\,d\mu}.
\]
Measures below are nonnegative locally finite Borel measures on \(\mathbb R^d\) with the vague topology. Every measure evaluated by U has a positive density component on a ball. Denote Lebesgue measure by \(du\), standard normal density by \(\varphi\), and the density with covariance V by \(\phi_V\). For \(y\in\mathbb R^d\), let \((\mathcal T_y\mu)(E)=\mu(y+E)\).

Fix a small \(\varepsilon>0\). At each measurement stage use a nominal fraction \(\tau_j\ge0\) chosen from unspent budget. The sum of all nominal fractions is one, almost surely. There is an extra \(\varepsilon\) budget in **each** stage, including the final one. Its use in the measurement stages is specified below. This device will disappear from the coefficient by squeezing. Randomization is allowed.

**First stage.** Before observing anything, choose \(\tau_1\) and a stationary probability law Q of a random measure \(\mu\) with mean mass per unit volume at most \(\tau_1\). Stationary means invariant under all translations. Draw \(\mu\sim Q\) and set \(U_1=U(\mu+\varepsilon\,du)\). Independently reveal A with the law of the negative Hessian at the maximizer of the original prior. In particular no dependence on A is allowed in choosing the first design. Only A, the current \(U_1\) and unspent budget are required for future decisions.

**Intermediate stages \(2\le j<m\).** Given state \((A,U_{j-1},s_0)\), with \(s_0\) remaining nominal budget, set \(V=A^{-1}U_{j-1}A^{-1}\). Choose \(\tau_j\le s_0\) and a measurable family \(Q_y\) of stationary probability laws with
\[
 \int_{\mathbb R^d} E_{Q_y}\mu([0,1)^d)\,dy\le\tau_j .
\]
Then draw \(y\sim N(0,V)\), \(\mu\sim Q_y\), and update
\[
 U_j=U(\mu+\varepsilon\varphi(y)\,du),\qquad s_0\gets s_0-\tau_j .
\]
The choice is made before seeing y. The cost integrates against **volume**, while the target is drawn according to its location density.

**Last measurement stage \(j=m\).** Given the same kind of state, choose \(\tau_m\le s_0\) and one finite measure \(\eta\) of total mass at most \(\tau_m\). Draw \(y\sim N(0,V)\) and update
\[
 U_m=U\!\left(\mathcal T_y(\eta+\varepsilon\varphi(u)\,du)\right).
\]
Here the same finite measure is translated to the candidate peak. The law of a homogeneous design at a typical location would lose the effect of the measurement offsets at this scale.

**Placement.** Set \(\tau_{m+1}\) equal to the remaining budget. Write \(Z_d\) for the standard Gaussian squared-distance quantization coefficient of [the two-batch note](twobatch_constant.md). Let \(J_\varepsilon\) be the infimum expected cost with terminal cost
\[
 \frac{Z_d}{2}
 \frac{(\det U_m)^{1/d}}{(\det A)^{1/d}(\tau_{m+1}+\varepsilon)^{2/d}} .
 \tag{1}
\]
We use Borel randomized state-based rules. A joint trajectory with more recorded information cannot do better if these same conditional transitions hold given the state and selected action. Disintegrate its state-action law at each step to get such a rule preserving every state marginal by induction.

**Candidate result.** For every fixed \(\varepsilon>0\),
\[
 J_\varepsilon
 \le \liminf_T T^\gamma\inf_\pi E D_T
 \le \limsup_T T^\gamma\inf_\pi E D_T
 \le (1+(m+1)\varepsilon)^\gamma J_\varepsilon. \tag{2}
\]
In particular the normalized risk converges to \(\lim_{\varepsilon\downarrow0}J_\varepsilon\). The [known order](UPPER.md) bounds the limsup independently of \(\varepsilon\). The [strict penalty](SATURATION.md) places this coefficient strictly above the unrestricted sequential constant. Neither uniqueness of an action nor a compactness assertion at \(\varepsilon=0\) is needed.

## 3. Which local designs can occur?

The two elementary limits behind (2) are as follows.

* [Energy convergence](local_energy.md). At scale h about a target x, if \(h^{2\nu}\sum_i\delta_{(x_i-x)/h}\) converges vaguely to \(\mu\) whose support determines quadratic polynomials, then posterior gradient covariance divided by \(h^{2\nu-2}\) tends to \(U(\mu)\). The locations are fixed when computing this covariance. Centered lifts or all periodic copies give the same local measures. This theorem allows mass arbitrarily far from the center without any growth bound on that mass.
* [Spatial averaging and realization](tile_check.md). In coordinates of the previous location window, write \(v_i=(x_i-z_{j-1})/b_{j-1}\) with \(z_{j-1}\) the preceding posterior mean maximizer. At a target coordinate y consider
\[
 M_T(y)= h_j^{2\nu}\sum_i\delta_{(v_i-y)/\delta_j}
\]
for the current nominal stage alone. Here \(T h_j^{2\nu}\delta_j^d=1\). When \(\delta_j\to0\), record the design as the probability law of \((y,M_T(y))\) under the fixed reference density \(\varphi(y)\). Any weak limit has the form \(\varphi(y)dy\,Q_y(d\mu)\) with the stationarity and cost stated above. Conversely all such laws are attainable. With Haar reference on the torus at stage one, only the marginal law of the measure is needed. At stage m use ordinary vague convergence of \(T^{-1}\sum_i\delta_{v_i}\) instead and finite-measure approximation by atoms.

For clarity about compactness, the reference marginal is fixed. Integrating the local mass of any compact test over the reference bounds its expectation uniformly by the budget times a constant, using \(T h_j^{2\nu}\delta_j^d=1\). Markov on a countable family of compact sets gives tightness uniformly over designs. A translation of the local measure by a fixed vector corresponds to moving y by \(O(\delta_j)\), yielding invariance after testing against continuous compact functions of y. Use a countable dense family of translations. For any nonnegative compact local test of integral one, integrate its local mass against \(dy\) on bounded windows instead of the reference density and pass to the lower limit. Exhaust windows to bound integrated intensity. For random designs the closure of feasible encoded pairs (fraction, law) therefore has the same constraints on every limiting realization. At the first stage use the same argument on the torus. In the lifted intermediate windows use the central representatives of the v's, ignoring wrap only on fixed bounded y-windows where the omitted periodic copies cannot affect any fixed compact test eventually. Sites at the torus seam are allowed.

Encoding \(Q_y\) as this joint probability law avoids a choice of pointwise representatives. Reweight by \(\phi_V/\varphi\) for an actual target. Reweighting is continuous under joint weak convergence when V converges inside the positive definite cone. Indeed on bounded sets the ratio converges locally uniformly, while integrals off those sets are controlled by normal tails because the y marginal is fixed. This defines a Borel transition kernel also after composing with the continuous energy map on its admissible support. The action spaces can be taken as Borel subsets of probability-measure spaces. Translation invariance and intensity constraints are expressible by countably many test integrals. The last measurement action is represented by a finite measure with bounded mass in the vague topology. These are standard Borel spaces.

## 4. Lower bound with extra observations

Conduct the original experiment. As in [the multistage proof](MULTISTAGE.md), add independent analyst-only readings costing \(\lfloor\varepsilon T\rfloor\) per measurement stage. Use a regular lattice with \(\lfloor(\varepsilon T)^{1/d}\rfloor^d\) sites at the first stage, ignoring the rounding remainder in both the lower and upper arguments. Use iid standard Gaussian locations in previous-window coordinates thereafter. Let \(S_j(x)\) be the gradient covariance after the augmented stage and \(\bar f_j\) the posterior mean. Put \(z_j=\arg\max\bar f_j,\ B_j=-D^2\bar f_j(z_j)\), and \(U_{j,T}=S_j(z_j)/b_j^2\). The original decisions ignore the extra readings. No final placement readings are used in the analyst's conditional law.

The conclusions in (5) of the multistage proof continue through \(j=m\). Here are the changes at the last measurement. Uniformly on bounded y-windows the added Gaussian density is bounded below on a fixed enlargement. The smoothing window now has the **same** scale as this y-window. Finitely many small cells around the quadratic interpolation pattern each contain order T points, so the same variance upper bound holds on that window. The integrated precision estimate for inverse tightness uses only the total mass and \(T h_j^{2\nu+d}=b_{j-1}^d\); shrinkage of the support of the integrated test is unnecessary for this estimate. Alternatively, for a fixed compact test at the last stage the precision contribution of the entire design is bounded by \((1+m\varepsilon)\|g\|_\infty^2\). Since \(b_m/h_m\to0\), the posterior-gradient covariance transport and location total variation proof apply unchanged. Consequently \(B_j-A=o_P(1)\), the scaled matrices and inverses are tight, and \(U_{j,T}-S_j(X)/b_j^2=o_P(1)\).

Take a joint subsequential limit of states, budgets and encoded current actions. We identify the conditional transition at each stage.

* At the first stage X is Haar independently of the first design and A. The analyst grid contributes local measure \(\varepsilon du\) uniformly. Energy convergence at X followed by covariance transport from X to \(z_1\) gives the first transition and independence from A.
* At each later stage the nominal action is determined before that stage's readings. Conditional on all preceding data and new location coins, the law of \(y=(X-z_{j-1})/b_{j-1}\) differs in total variation in probability from \(N(0,B_{j-1}^{-1}U_{j-1,T}B_{j-1}^{-1})\) by \(o_P(1)\). The conditional integrated law of the current nominal measure is therefore the reweighted encoded law up to a vanishing error on bounded tests, even for singular designs. For the last measurement stage, translation of a vaguely convergent sequence of bounded-mass measures by a convergent y is continuous in the vague topology.
* The past locations through \(j-1\) have vanishing mass relative to T in each bounded current y-window. Apply the argument in §3 of the multistage proof at the preceding distribution, since \(b_{j-1}/b_{j-2}\to0\). Their local mass on compact tests around the realized y goes to zero in probability by integrating over the window and using the preceding density on compact spectral restrictions. Truncate the tested local mass at one for the total variation replacement. For \(\delta_j=1\) a bounded local window still has bounded macro size.
* The new analyst sites contribute \(\varepsilon\varphi(y)du\) for \(j<m\), and \(\varepsilon\varphi(u+y)du\) for \(j=m\). Condition on X and the previous data when drawing the independent location coins. A change of variables gives the indicated mean for each compact test, and variance \(O(h_j^{2\nu})\) by the scale identity. Thus convergence in probability on a countable determining family suffices.

These arguments identify the joint limit after testing against any bounded continuous function of the state and encoded action before the new readings. A may replace \(B_{j-1}\) in this limit. They do not require independence of the latent X from its previous measurements. At the realized target the full local design therefore converges in law jointly with the state and action. Every limit contains a positive density on a ball. The deterministic sequential criterion of the energy lemma applies by an almost sure representation of the local measures alone. This is legitimate because the covariance at a target is a deterministic function of the full centered design, including multiplicities. The resulting transition is precisely that of §2.

The terminal clipped quantization argument of [the multistage converse](MULTISTAGE.md) uses that the entire placement is fixed before its own readings, \(b_m/b_{m-1}\to0\), and all spectral tightness assertions above. Use \(\varepsilon T\) fictitious safety centers in this inequality. This spends the final slack in (1). Passing through bounded clipping and compact spectral restrictions, then removing them, gives a lower bound by the expectation of (1) for this limiting trajectory. Disintegrating as in §2 proves the left side of (2).

## 5. Recovery without assuming continuous decision rules

Fix a limiting randomized rule of finite expected cost, with the prescribed \(\varepsilon\). Use a nominal horizon T, allowing \(m\varepsilon T\) additional measurements and \(\varepsilon T\) additional placements up to rounding. Later reserve an extra \(\rho T\) visits for the [moment backup](UPPER.md). The main rule ignores that backup. We construct main experiments whose finite-dimensional states converge to the limiting rule's states, and whose main gaps converge in the sense of upper bounds on clipped normalized loss.

For one fixed intermediate action with \(\tau>0\), the [realization lemma](tile_check.md) supplies a list of \(\lfloor \tau T\rfloor\) sites with encoded local law converging to the desired action. In applying the full-budget version of the lemma put \(n=\lfloor\tau T\rfloor\) in place of T, keep the same \(\delta_j\), and realize the law of \(\mu/\tau\) at weights \(1/(n\delta_j^d)\). Multiplication by \(n/T\) returns the actual weights. A zero budget forces the zero stationary measure almost everywhere. The first stage works on the torus, using a constant stationary law over that torus. In intermediate coordinates one may initially construct the sites on \(\mathbb R^d\). Move points outside the central half of the expanding fundamental cube to a common position near its boundary. This affects no compact target and local test windows eventually. The estimator sees a valid list on the torus. The last measurement instead approximates a bounded measure by equal atoms of mass \(1/T\), sending any unused fraction to infinity in centered coordinates. For example use finite partitions into small cubes in increasingly large boxes with number of cubes \(o(T)\), rounding masses down and sending leftover sites to a diverging position. These choices are Borel in the desired actions, by the rational approximation selector of the realization lemma or direct rounding. For the first and all later stages add the analyst designs used in the lower bound. Here their data are available to the main policy.

There is a minor decision-theoretic issue. Applying the limiting rule directly to a noisy estimate of a state need not work for discontinuous rules. At each stage let the **visible** state consist of the current fitted curvature, normalized gradient covariance at the fitted maximizer and remaining nominal fraction. Use positive definite defaults when necessary. If the current state law converges weakly to the desired state law, preselect a coupling with distance tending to zero in probability, and disintegrate it given the visible state. Draw a proxy state by this conditional kernel, independently of the hidden field given the actual transcript. Apply the limiting rule at the proxy state. This uses the states' known model laws, not the latent state or any future outcomes.

For every T the proxy and requested action have exactly the target marginal pair law. Hence the pointwise recovery errors for fixed actions just proved tend to zero in probability by integration of the bounded weak metric. The visible state is close in probability to its proxy. Together they therefore give the desired joint weak limit of state and encoded action. The extra design guards make (5) of the multistage proof valid irrespective of the nominal recovery lists. The transition arguments in §4, using only the completed observations, independent current coins and continuity under change of predictive density, now give the desired convergence of the next state. At the first stage there is no state to estimate and the nominal action is independent of the field. This starts the finite induction.

To handle the budget explicitly, perform this induction first in an experiment allowing the nominal remainder to be slightly negative. Subtract the true nominal costs of the selected lists, and use the real-valued remainder in the state coupling, including any small overshoot. Actual and proxy remainders differ by \(o_P(1)\) at every stage. Each separate request is at most T. The sums of nominal requests at any prefix are at most \(T+o_P(T)\) by the induction. At the end allocate \(\lfloor T\max(0,s_0)\rfloor+\lfloor\varepsilon T\rfloor\) placements for actual remaining fraction \(s_0\). Enforce a hard additional buffer \(\eta T\) over the nominal plus guard budget, for any fixed \(\eta>0\), by abandoning the main policy before a request violating the cap. This occurs with probability tending to zero. On abandonment keep the independent backup. All decisions and any needed padding respect the same batch count.

In the final batch use the Gaussian quantizer of [the multistage placement argument](MULTISTAGE.md), with the actual positive number of placements. On compact spectral restrictions conditional total variation and Taylor comparison bound the upper limit of each clipped normalized mean by the expectation of (1), after exhausting the restrictions for fixed clipping level. To see this with an unbounded integrand, first use a continuous cutoff on the state space, take the limit of the bounded restricted expression and pay the fixed clipping level times the complement probability. Let the cutoff increase to one. The converging states have positive definite finite limits, and the final fraction is at least \(\varepsilon-o(1)\). Only this clipped comparison uses the weak recovery. It would be unjustified to infer convergence of unbounded moments from it alone.

At the same time run the safety policy on \(\lfloor\rho T\rfloor\) visits with independent observation errors on the same field. Batch it in parallel with the main rule. It provides a uniform \(1+\delta\) moment for the normalized combined loss at fixed \(\rho>0\). Remove clipping. For any actual horizon n use nominal \(T=\lfloor n/(1+(m+1)\varepsilon+\rho+2\eta)\rfloor\), padding unused visits. Thus the limsup at actual horizons is bounded by the rule's expected cost times \((1+(m+1)\varepsilon+\rho+2\eta)^\gamma\). Sending \(\rho,\eta\downarrow0\) and taking the infimum proves (2). The left side of (2) and the finite upper rate ensure \(J_\varepsilon<\infty\). This reasoning does not require a minimizing measurable selector, only an approximating sequence of rules in the definition of the infimum.

## 6. What this determines

The gap between the two bounds in (2) tends to zero. At fixed small \(\varepsilon\), its exact optimum (or limiting infimum) yields a relative bracket of factor \((1+(m+1)\varepsilon)^\gamma\). A feasible rule by itself gives only an upper bound. Computing the ideal optimum with certified error could still be difficult. In particular, the first stage is allowed a stationary distribution of local sampling measures. Replacing it by its intensity without proof would impose an additional design restriction. Unlike the spread-out case, averaged precision followed by a power inequality does not immediately justify that step for the last measurement window.

For \(d=2,\nu=1+\sqrt2,\ R=3\) the middle loop is absent. The remaining choices are an initial stationary local law and fraction, then one finite measure chosen using the fitted curvature and first gradient covariance, then placement. This example is a possible test of whether simpler designs attain the same coefficient.
