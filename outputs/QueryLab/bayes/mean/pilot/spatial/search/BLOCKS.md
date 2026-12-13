# A decision problem that resolves the remaining extreme-value scale

Two batches come within \(O(1/\sqrt{\log k})\) of fully sequential search on [every Matérn cloud](FEEDBACK.md). Can that error be removed? This note gives a precise limiting optimization at that scale. The ingredients are a count of unvisited high sites conditional on the transcript and a one-block stopping problem. The proof applies to any finite number of feedback rounds, including one.

## 1. Field and decision model

For each of k groups there are L sites, with L fixed. First suppose groups are independent copies. Within each group the true vector X is centered jointly Gaussian with unit diagonal and
\[
 b\,\operatorname{Cov}(X_i,X_j)\longrightarrow a_{ij}\quad(i\ne j),
 \qquad b=b_k=\Phi^{-1}(1-1/k).
\]
A query at i observes \(Y_i=(X_i+\epsilon_i)/\sqrt{1+\sigma^2}\) with independent Gaussian errors of fixed variance \(\sigma^2\ge0\), independent of the field. The scaling costs no information. All catalog values, observations and any policy randomness can be drawn in advance. The learner uses k distinct sites in at most R batches, possibly coordinating across groups arbitrarily using previous completed batches. It knows the prior and the locations. Score \(H\), the highest true visited value, against \(M\), the best of all Lk true sites.

**Reduction from the stationary line.** For the exponential field on the line take the sites
\[
 jk^2+i\log(b/a),\qquad 1\le j\le k,\quad 0\le i<L
\]
with any fixed \(a>0\). Then \(a_{ij}=a\) on neighbors and zero for more distant pairs within a group, writing i and j here for within-group indices. Across groups the correlations are bounded by \(\exp(-k^2/2)\) eventually. The independent-block covariance has spectrum in \([1/2,2]\) eventually, while the Frobenius norm of the difference is \(O(k L e^{-k^2/2})\). The centered Gaussian relative entropy after whitening is bounded by a constant times the square of this norm, by Taylor expansion of \(v-1-\log v\). The total variation distance is therefore \(O(k L e^{-k^2/2})\). The full field vectors can be coupled to agree except on this event and use the same noise and random seed. Every policy then agrees on the same event, even with discontinuous decisions. By Cauchy–Schwarz and the Gaussian union bound on \(Lk\) sites, the discrepancy in any fixed moment of the scaled maxima or gap is negligible. The same reasoning applies to any fixed Matérn smoothness on the line by replacing the spacing with the solution of \(\rho(d_k)=a/b\), since \(\rho(2d_k)=o(1/b)\). The growing domain and changing within-group spacing are essential features of these examples.

## 2. A finite control problem

In one group draw independent standard normal marks \(Z_i\). When a batch A is chosen, each of its vertices i earns
\[
 w_i(S,Z)=\exp\!\left\{\sum_{j\in S}(t_{ij}Z_j-t_{ij}^2/2)\right\},
 \qquad t_{ij}=a_{ij}/\sqrt{1+\sigma^2},
\]
where S is the set of **earlier** queried vertices. Reveal all marks of A only after scoring. The payoff is its conditional expected contribution to a high threshold, in units of one unobserved site. Stop at any time within R batches. Define \(\lambda_R\) as the maximum ratio of expected total payoff to expected number of sites over rules starting with a nonempty batch. Optimization is local to this one group. In particular \(\lambda_1=1\).

There is an equivalent version using the terminal quantity
\[
 F(S,Z)=\sum_{i\notin S}w_i(S,Z).
\]
At any step the weights of all vertices left unvisited have unchanged conditional expectations after observing the next batch. Thus \(E F=L-E[\text{total payoff}]\). At a price v per visit the smallest expected terminal \(F+v|S|\), allowing an initially empty group, equals L at \(v=\lambda_R\). The mandatory-start optimum equals L exactly there and is strictly increasing through L, since all such rules cost between one and L visits. A finite backwards recursion over subsets, choosing the smallest conditional expected continuation or stopping, attains the optimum. Gaussian marks give finite moments for all possible terminal weights. Root finding on v therefore supplies the ratio and a deterministic optimizing rule. In particular \(1\le\lambda_R\le L\).

## 3. Result

Let \(G_1,G_2\) be independent standard Gumbel variables with cdf \(\exp(-e^{-x})\), and let \(\gamma=E G_1\). For fixed R and L,
\[
 \begin{aligned}
 \sup E H&=b+\frac{\gamma+\log\lambda_R+o(1)}{b},\\
 b^p\inf E[(M-H)^p]&\longrightarrow
 E\!\left[(G_2+\log(L-\lambda_R)-G_1-\log\lambda_R)_+^p\right],
 \qquad 1\le p<\infty .
 \end{aligned} \tag{1}
\]
A zero unvisited intensity gives zero on the second line. Equivalently the limiting positive gap has survival function \((L-\lambda_R)/(L-\lambda_R+\lambda_R e^x)\) at \(x\ge0\), including a possible atom at zero. For \(p=1\) its mean is \(\log(L/\lambda_R)\). The same policy achieves both lines for all fixed p. A fully sequential policy cannot use more than L nonempty local rounds on any group, so its coefficient is \(\lambda_L\) by the upper argument below and an L-round construction.

## 4. Conditional high-site probabilities

Use \(u_x=b+x/b\) for fixed real x. In any group, consider the deterministic mask S of queries already made, with their readings \(Y_S\). For \(i\notin S\),
\[
 k\,\Pr(X_i>u_x\mid Y_S)
      = e^{-x} w_i(S,Y)+o_{L^1}(1). \tag{2}
\]
Indeed the conditional mean times b converges at fixed y to \(\sum_{j\in S}t_{ij} y_j\), and \(b^2\) times the conditional variance reduction converges to \(\sum_{j\in S}t_{ij}^2\). This follows by inverting the fixed-dimensional reading covariance tending to identity. The Gaussian Mills ratio gives (2) pointwise, uniformly on compact y. With \(Y_S\) coupled by positive covariance square roots to standard normals, the nonnegative left side has expectation \(k\Psi(u_x)\to e^{-x}\) matching the integral of the limiting weight. Hence convergence is in \(L^1\). The coupled weights converge in every fixed finite moment, proving the displayed version. For any two distinct vertices, the joint probability of exceeding fixed scaled levels is \(o(1/k)\) by bounding the normal average of the pair, whose variance tends to \(1/2\).

Now condition additionally on all true scores in S being at most \(u_s\), \(s\le t\) fixed. Write \(Q_{S,k}(s,t)\) for the conditional probability, given the readings and this event, that every unvisited true score in this group is at most \(u_t\). When the added condition is impossible given the readings, omit that condition in defining this probability. Then
\[
 k(1-Q_{S,k}(s,t))=e^{-t}F(S,Y)+o_{L^1}(1). \tag{3}
\]
For detail let A be the unvisited exceedance event at t and B a visited exceedance at s. Conditional on the readings write probabilities \(\alpha,\beta,\eta\) for A, B and their intersection. The pair estimate and (2) give \(k\eta\to0\) in mean and uniform integrability of \(k\alpha\). We have \(\beta\to0\) in probability. For \(\beta\le1/2\), the absolute difference between \((\alpha-\eta)/(1-\beta)\) and \(\alpha\) is bounded by \(2(\alpha\beta+\eta)\). For \(\beta>1/2\) one should **not** simply discard the denominator. In uses below the law is restricted to the event of no visited exceedances. The weighted bound
\[
 E[(1-\beta)\, |k(1-Q_{S,k})-e^{-t}F(S,Y)|]=o(1) \tag{4}
\]
always follows from \(E k\alpha\beta=o(1)\), \(E k\eta=o(1)\) and (2). For positive noise the unweighted (3) follows as well since for each visited coordinate the posterior mean given \(Y_S\) has variance tending to \(1/(1+\sigma^2)<1\). If \(\beta>1/2\), some such mean exceeds \(u_s-O_L(1)\), a probability \(o(1/k)\). For noiseless readings, set \(1-Q_{S,k}=\alpha\) on impossible histories, which also yields (3). Only (4) is needed.

There are finitely many masks per group. The estimates can therefore be summed over all possible masks before accounting for selection, without any conditional independence of a mask from its readings. Given a complete policy transcript, including the seed, the posterior factors across groups as the posterior for the visited masks. The policy's choices are functions of the readings already included. This follows by successively conditioning on each batch, or restricting to each realized sequence of masks. On the event \(H\le u_s\), the added condition also factors by group. Let \(S_j\) denote the final masks, and \(F_j=F(S_j,Y^{(j)})\). Set \(D_k=k^{-1}\sum_j F_j\). Equations (3)–(4) give, for any permitted policy sequence,
\[
 \Pr(H\le u_s,\ M\le u_t)
 = E\left[\mathbf1_{\{H\le u_s\}}\exp(-e^{-t}D_k)\right]+o(1). \tag{5}
\]
To see the product approximation using (4), multiply each absolute error by the indicator that the scores of its own fixed mask are below \(u_s\). Its expectation is the left side of (4). Sum over all masks and groups after division by k. This gives a vanishing total mean error on \(H\le u_s\). The sum of squared leading terms has expectation \(O(k^{-1})\) by finite second moments for every mask. Replacing each factor directly by \(\exp(-e^{-t}F_j/k)\) now costs \(o(1)\) by telescoping between factors in \([0,1]\). No independence of the final decisions is used.

## 5. Why cross-group coordination cannot improve the coefficient

We show \(D_k\ge L-\lambda_R-o_P(1)\) uniformly over all permitted policies. This high-probability direction matters. A lower bound in expectation alone does not control (5).

Use a single-group terminal cost \(F(S,Y)+\lambda_R |S|\) under the actual k-dependent law of Y for that group. Its optional minimum expectation \(v_k\) in R rounds tends to L. The full reading vector converges in total variation to the independent standard normal vector in §2 by nonsingular covariance convergence. Every policy's cost is bounded pointwise by the same envelope \(\lambda_R L+\sum_{S}F(S,Y)\) with uniformly bounded second moment under either distribution. Truncation gives convergence uniform over policies. In the limit the optional minimum is L.

Keep the sum of the single-group optimal conditional continuation costs. Start each at \(v_k\). Upon each nonempty local action use up one local round and update its cost by backwards recursion, counting the price of visits in the terminal cost. Local rounds need advance only in groups actually queried. When the policy ends, make every group stop. This replacement cannot reduce its continuation cost. Reveal each joint batch one group at a time with all choices in that batch already fixed. Given the revealed history the other groups' unseen readings supply no extra information about a group's unseen coordinates. Each update has nonnegative conditional drift, regardless of how the action was chosen, by optimality of the local value. Global idling costs no local round.

The sum of expected squared update fluctuations is \(O(k)\). For a fixed local mask S and remaining round count, the value is bounded by the conditional expectation of the envelope given \(Y_S\). Jensen gives a bounded second moment at each fixed mask. Sum over the finitely many masks and round counts per group before taking expectations, and use that there are at most L nonempty updates per group. This bounds squared increments for arbitrary adaptive choices, hence also the sum of conditional variances in expectation. Center the increments by their conditional means. Orthogonality of these martingale differences yields
\[
 kD_k+\lambda_R k\ge k v_k - O_P(\sqrt{k}).
\]
The argument still applies for fully sequential search with R replaced by L. This proves the assertion.

Setting \(s=t\) in (5), the left side converges to \(\exp(-L e^{-s})\) by (2), the joint pair estimate and independence of the groups. Since the exponential in (5) is bounded, the preceding lower bound on \(D_k\) yields
\[
 \liminf\Pr(H\le u_s)\ge\exp(-\lambda_R e^{-s}).
\]
For \(s\le t\), subtract (5) from \(\Pr(H\le u_s)\) to get
\[
 \liminf\Pr(H\le u_s,\ M>u_t)
 \ \ge\ \exp(-\lambda_R e^{-s})\,[1-\exp(-(L-\lambda_R)e^{-t})]. \tag{6}
\]
The upper tail of \(b(H-b)\) is uniformly integrable in every fixed finite power by the union bound on Lk sites. Integrating first on bounded intervals and then taking limits, the cdf bound gives the upper bound on the mean. For the gap moment use Fatou and the nonnegative integral of (6), on \(s=t\) for \(p=1\), and on \(s<t\) with density \(p(p-1)(t-s)^{p-2}\) for \(p>1\). These are exactly the layer integrals for the positive difference of two real numbers raised to power p. This gives the lower bound in (1), without any tail regularity requirement on a badly performing policy.

## 6. Implementable limiting rule

Fix a mandatory optimizing group rule from §2 and write c for its mean number of visits under the independent mark law, \(c_k\) under the true one-group reading law. Thus \(1\le c_k\le L\) and \(c_k\to c\). Run the same rule independently on
\[
 J=\left\lfloor (k-k^{3/4})/c_k\right\rfloor
\]
groups, using their normalized readings as marks. Synchronize their rounds. Stop requesting visits once k is reached, dropping excess sites in a fixed order. In the last allowed batch include enough arbitrary unvisited sites to reach k. A decision to stop locally requires no extra batch. For an implementation avoiding evaluation of \(c_k\), the covariance perturbation is \(O(1/b)\) in fixed dimension, so \(c_k=c+O(1/b)\) by the Gaussian entropy estimate. Using \(\lfloor k(1-b^{-1/2})/c\rfloor\) instead also suffices, or estimate c beforehand to \(o(b^{-1/2})\) independently of the field.

Before truncation the count is a sum of independent bounded variables. Overflow has vanishing probability by concentration, and the number of padding visits is \(o_P(k)\). Before padding, averaging the terminal costs and using the convergence to the independent mark model gives \(D_k\to L-\lambda_R\) in probability. Indeed the J active groups have expected terminal F approaching \(L-\lambda_R c\) and \(J/k\to 1/c\), and untouched groups contribute L. Padding changes a vanishing fraction of masks. Cauchy–Schwarz and the bounded empirical second moment of the group envelopes show that the change in the average is \(o_P(1)\), with no assumption on the padding rule.

Now all bounds in (6) are equalities in the limit by (5) first with \(s=t\) and then with general s and t. Uniform integrability of all required powers follows because the first batch includes a deterministic visited site in each of at least \(c'k\) independent groups for a fixed \(c'>0\). The lower tail is therefore bounded by that of a maximum of that many independent standard normals. For example \(P(b(H-b)<-z)\le\exp(-c'e^{z/2})\) for \(0\le z\le b^2/2\) by the normal hazard bound. Below that point use Cauchy–Schwarz with one site's negative tail. This proves (1) including attainability. The proof gives a first-order rule in the extreme-value scale. It does not certify the practicality of solving the local recursion at large L.

## 7. Strict value of each further round

For the stationary line construction the marks in §2 give a product over earlier neighboring vertices, with common \(t=a/\sqrt{1+\sigma^2}>0\). The [local exchange proof](line_gap.md) shows
\[
 \lambda_{R+1}>\lambda_R \qquad\text{for every fixed }R\ge1,\quad L\ge 2R .
\]
It works after pricing visits at \(\lambda_R\). A proposed simultaneous opening can be divided to allow abandoning a poor continuation. If one vertex alone opens, a sufficiently favorable reading makes the next neighbor worth visiting. The exchange argument follows this obligation down a long enough side of the path, with a strict benefit from the extra round. The proof uses a minimality argument to handle shorter intervals that might already attain the same price.

Consequently for every fixed R there are one-dimensional stationary Matérn catalogs with
\[
 \lim_{k\to\infty} b_k\{\sup E H_{R+1}-\sup E H_R\}
 =\log(\lambda_{R+1}/\lambda_R)>0.
\]
The optimal root p-th mean gap also decreases by a strictly positive multiple of \(1/b_k\), by the survival law in §3. This resolves the order of the residual in the two-batch theorem, even with fixed positive observation noise. The constant need not be large. The statement makes no uniform claim in R, a or the noise level. When \(R=2,L=5,\sigma=1\) it also resolves the [blinded research question](rounds/question.md).
