# How many visits should be spent trying to hit the winner?

## A candidate exact limit for adaptive search

Use the unit circle, one draw from the centered periodic Matérn GP with Fourier weights \((1+4\pi^2j^2)^{-\nu-1/2}\), \(2<\nu<3\), and fresh unit Gaussian noise. The entire iid uniform cloud of \(N\ge T\) sites is known. A policy makes T visits and reports at most \(1\le L\le T\) distinct **visited** sites. It succeeds if the list contains a cloud maximizer. Reporting every visit gives the original best-queried criterion. Define
\[
 a=\frac{\nu-1}{2\nu},\qquad h=T^{-1/(2\nu)},\quad b=T^{-a},
 \qquad \frac{N b}{L}\to c\in(0,\infty),\quad \frac LT\to\lambda\in[0,1].
\]
In this regime \(L\to\infty\), even when \(\lambda=0\). Let \(X=\arg\max f\) and \(A=-f''(X)>0\), a random variable with its **original prior law**.

Define \(C_\nu>0\) by the [slope design problem](SLOPE.md), and \(\phi\) the standard normal density. For a gamma random variable W of shape two and rate two set
\[
 H(x)=\inf_{t\ge0}\Big\{xt+\int_{\mathbb R}
                      \mathbb E(W\phi(z)-t)_+\,dz\Big\}\quad(x\ge0).
\]
The weight W is the normalized width of a typical one-dimensional nearest-site cell. Define \(q_*=\min(1,1/[\lambda(1+a)])\), taking \(q_*=1\) at \(\lambda=0\).

The proposed limit is
\[
 \boxed{\displaystyle
 \lim_{T\to\infty}\sup_\pi\Pr_\pi\{\text{exact winner on the list}\}
   =\mathbb E\, H\!\left(
      \frac{A\,q_*(1-\lambda q_*)^a}{c\sqrt{C_\nu}}
                      \right).}                                      \tag{1}
\]
This is a limiting success probability. It is strictly between zero and one for fixed c. The formula has no unknown policy-specific terms. It involves the law of a random maximum's curvature and a deterministic variational problem. It does not assert a particular finite T success frequency.

For the full list \(L=T\), the fraction of T spent on visits targeting possible winners is \(1/(1+a)=2\nu/(3\nu-1)\). At \(\nu=5/2\), this is \(10/13\). The other \(3/13\) localize the maximum, including a preliminary search of vanishing relative cost. The formula describes an attaining split. It also shows why simply assuming all T readings can give optimal slope information and all T visits can cover candidate winners would overestimate success.

## 1. Three inputs

* **Slope.** For n probes, the best possible posterior variance for \(f'(w)\) at a given w is \((C_\nu+o(1))n^{-2a}\). Finite stencil designs approximate the constant and tolerate \(o(n^{-1/(2\nu)})\) displacements of target and sites. The lower bound uses odd compactly supported RKHS tests. If up to \(D T\) readings are used, while at most \(pT\) occur outside an \(o(h)\) neighborhood of w, it gives
\[
 \frac{\operatorname{sd}(f'(w)\mid\text{data})}{b}
       \ge \sqrt{C_\nu}\,p^{-a}-o(1)                                  \tag{2}
\]
uniformly when \(p\in[p_0,D]\) for fixed \(p_0>0,D<\infty\). Indeed if uniformity failed take a subsequence converging to some p and apply the odd tests at the T scale. On the inside the site contribution divided by T tends to zero because every fixed test vanishes at zero. Outside, its upper bound is \(p\|g\|_\infty^2\). Scaling the test horizontally by \(p^{-1/(2\nu)}\) gives (2). The inequality applies **at each realized design**, including adaptively selected designs and targets measurable at conditioning. Given the cloud, independent coins and full reading transcript, the action kernels add no dependence on f to the Gaussian likelihood. See [SLOPE](SLOPE.md) for the approximation and duality details.
* **Posterior winner.** Suppose the posterior mean m converges to f in \(C^2\) in probability, \(w=\arg\max m\), and \(s=\operatorname{sd}(f'(w)\mid\text{data})\asymp_p b\), where this notation means both ratios are tight. Let \(\widehat A=-m''(w)\). Then the posterior cloud-winner distribution is within \(o_p(1)\) total variation of the masses of the cloud Voronoi cells under the wrapped normal with center w and standard deviation \(s/\widehat A\). See [POSTERIOR](POSTERIOR.md). This needs control in variation because a selected list may have many small, separated intervals. The proof first approximates the continuous maximizer by varying a single conditional Gaussian slope coordinate. The prior probability that the true best site differs from the site nearest to X is \(o(1)\), by local quadratic expansion and the spacing of the closest two sites. The tower property gives the same conclusion for posterior probabilities in probability.
* **Cells.** If \(w-X=O_p(b)\) in a circular lift and \(\tau=s/(\widehat A b)\) and its reciprocal are tight, the sum of the largest K such cell masses is
\[
 H\!\left(\frac{K/L}{c\tau}\right)+o_p(1),\qquad 0\le K\le L.            \tag{3}
\]
This applies to random K, center and scale. The uniformity in [CELLS](CELLS.md) is essential since even the center can depend on the cloud. X is independent of the cloud. The function H is increasing and continuous, vanishes at zero and tends to one at infinity. These follow also from the positive-part representation and the continuous strictly decreasing exceedance integral for positive thresholds.

All probabilistic estimates may be applied to a sequence of different policies. Bounds on posterior expectations of bounded losses pass from convergence in probability to expectations by boundedness.

## 2. Two low-cost localization devices

We first describe a preparatory design useful for both the policy and the converse. A deterministic \(o(T)\) subbudget obtains a site u with \(\|u-X\|=o_p(h)\) and ensures \(C^2\) posterior consistency, using only cloud visits.

For the location take the coarse pilot of [MANIFOLD §4](MANIFOLD.md) down to \(h/\log T\), with cap \(\lfloor T^\beta\rfloor\) for \(2/\nu<\beta<1\). Since \(N\ge T\), a cloud site within \(o_p(h/\log T)\) of X exists. The same cover proof gives cost \(O_p(T^{2/\nu}\log^{7+D/2} T)=o_p(T^\beta)\), using the circle's fixed embedding. The cap is reached with vanishing probability. Pad the pilot to its deterministic cap with arbitrary readings. Lifts use unit arclength. Choose arbitrary admissible actions on any exceptional event.

For global consistency use \(\lfloor T^{1/4}\rfloor\) equispaced targets mapped to nearest cloud sites and \(\lfloor T^{1/4}\rfloor\) repeats each. For every fixed trigonometric frequency the empirical Fourier coefficient using those targets and sample averages tends in \(L^1\) to the true coefficient. Indeed the mesh and snapping error vanish in probability, the path is continuous with integrable sup norm, and noise averages vanish. One also obtains an estimator consistent in mean \(C^2\) norm by fixed Fejér smoothing followed by a slow diagonal increase of its order. For fixed order there are only finitely many coefficients. Fejér smoothing converges uniformly on the continuous second derivative and on lower derivatives and contracts those norms, so dominated convergence applies. The sequence serves only to prove consistency. For **any** transcript containing these readings, conditional Jensen bounds the mean posterior-mean error in \(C^2\) by twice that of this estimator. No assumption that other observations were nonadaptive is used.

Now supplement the pilot with n comparable to T visits at a fixed nearly optimal stencil centered at u, with at least three distinct nodes of nonzero weight. Four-node odd stencils are sufficient for displacement stability, and more nodes may be needed for arbitrary accuracy. Snap locations to nearest cloud sites. The maximum circular spacing is \(O_p(\log N/N)=o_p(h)\), by an interval cover and union bound. Using the stencil for \(f'(u)\) gives conditional standard deviation \(O_p(b)\) after those readings, even if further data are included, by the deterministic design bound. Hence \(f'(u)-m'(u)=O_p(b)\) by conditional Gaussianity. Since \(f'(u)=o_p(h)\), \(m'(u)=o_p(h)\). The posterior mean tends to f in \(C^2\), so with probability tending to one its maximizer w and u are in the same strictly concave neighborhood of X, and its curvature there is bounded below in probability. Thus \(w-u=o_p(h)\). Apply the same stencil perturbation lemma **again at w**. It gives \(s=O_p(b)\) with the same asymptotic constant for that stencil and sample size. Bound (2) with all probes counted outside gives the other inequality. Now \(f'(w)=O_p(b)\) by conditional Gaussianity, hence \(w-X=O_p(b)\) by nondegeneracy. Also \(\widehat A-A=o_p(1)\). All these conclusions remain valid with extra observations if total count is \(O(T)\).

## 3. Upper bound on success for any adaptive policy

Fix \(\varepsilon>0\). Allow an analyst, after seeing the policy's transcript, to take at most \(\varepsilon T\) extra observations for analysis only. Give the analyst the preparatory design above and a fixed displacement-stable four-node slope stencil with \(n=\lfloor\varepsilon T/2\rfloor\) probes. The policy's reports are frozen **before** this augmentation. The posterior for this augmented sequential experiment satisfies all the inputs of §1, with constants possibly depending on \(\varepsilon\). The success probability of the original list is unchanged after averaging over the extra observations.

Take \(d_T=\sqrt{bh}\), so \(b=o(d_T)\), \(d_T=o(h)\). Count the distinct members of the original list within \(d_T\) of the augmented posterior maximizer w. Let their number be K and \(q=K/L\). The posterior contribution of the other list members is \(o_p(1)\) since the actual winner is \(O_p(1/N)\) from X, \(w-X=O_p(b)\), and \(1/N=O(b/L)\). Formally, the unconditional probability of the winner being outside this neighborhood tends to zero, so its conditional probability given the augmented data does too. By the visited requirement at least K original observations lie in this neighborhood. The analyst therefore has at most \((1+\varepsilon)T-K\) observations elsewhere. Apply (2) with the random \(p=1+\varepsilon-K/T\ge\varepsilon\).

By posterior approximation and (3), conditional success is at most
\[
 H\left(\frac{\widehat A}{c\sqrt{C_\nu}}\,
            q(1+\varepsilon-qL/T)^a\right)+o_p(1).
\]
This uses the largest K possible masses to upper bound the actual selected subset. The location of the neighborhood need not be known to the original policy. Maximize over \(0\le q\le1\), average and let T tend to infinity. Taking \(\varepsilon\downarrow0\) is then valid by continuity and boundedness. The maximizer of \(q(1-\lambda q)^a\) is exactly \(q_*\). Applying the proof to a sequence within \(o(1)\) of each supremum proves the required limsup.

## 4. Policy meeting the bound

Reserve \(K=\lfloor q_* L\rfloor\) final visits. One may use the formula with \(L/T\) in place of \(\lambda\). Use the two pilot batches and put all remaining \(n=T-K-o(T)\) observations into a fixed finite slope stencil with at least three distinct nodes of nonzero weight approximating \(C_\nu\) to within \(\eta>0\), centered at the coarse location u. The limit of \(n/T\) is \(1-\lambda q_*>0\), including for \(L=T\). Compute the posterior **before** the final K visits. In the regular case rank the nearest-site cells by probability under the wrapped Gaussian
\[
 N\left(w,\frac{\operatorname{Var}(f'(w)\mid\text{data})}
                              {m''(w)^2}\right).
\]
Use all periodic images when taking the masses. Query and report the K sites with highest probability. A site already visited can be included and its reserved slot filled arbitrarily. This only increases the full-list score. On exceptional singularities use any legal list. Conditional on the pilot and fit, no further readings are required to choose the list.

By §2 applied before the last visits,
\[
 s/b\le (\sqrt{C_\nu+\eta}+o_p(1))(1-\lambda q_*)^{-a}.
\]
The posterior and cells lemmas give expected success at least the right side of (1) with \(C_\nu+\eta\) in place of \(C_\nu\), up to \(o(1)\). Send \(\eta\downarrow0\). This proves the liminf and also gives a single attaining sequence by a slow diagonal choice of increasingly accurate stencils. No unproved convergence rate for that diagonal choice is needed. Optimal exact posterior ranking can replace the approximation if computationally available.

## Interpretation

The policy's final criterion is posterior probability of owning the maximum. The Gaussian cell mass is an approximation to this probability. A noiseless score based on the largest observed reading would not supply the required decision. The finite experiment (archived path `trial/README.md`) used a calibrated Gaussian fit on a truncated prior before this derivation. It motivated this question and did not test the limiting split, the derivative design, or the constant. The result takes T to infinity at fixed positive c. It does not justify using the fixed-c leading constants along arbitrary sequences of growing c.
