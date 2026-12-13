# A fixed noise law with a strict hierarchy of batch values

## Statement and scope

Let \(k=k_n\to\infty\), \(b=b_n=\Phi^{-1}(1-1/k)\), and
\(B=B_n=\lfloor b^\delta\rfloor\) for fixed \(0<\delta<1\).
Use \(k\) groups, each with \(B\) sites spaced \(1/b^2\) apart, with gap
\(4\log k\) between the nearest sites of successive groups. The latent vector
is a centered unit Gaussian process of covariance \(e^{-|x-y|}\).
A policy visits \(k\) distinct sites in at most \(r\) batches, committing all
sites in a batch before any of that batch's observations. The observations
are latent value plus fresh iid noise independent of the process and policy.
Write \(V_r\) for the supremum of the expected **true** maximum visited.
The noise distribution below is fixed across horizons and can be known.

Use independent variables
\[
 W=Z+\sum_{m\ge1} b_m G_m,\qquad
 Z\sim N(0,1),\qquad \Pr(G_m\ge h)=q_m^h,\quad h=0,1,\ldots
\]
where \(0<q_m<1\), \(\sum_m q_m<\infty\), and
\[
 \Pr\left(Z+\sum_{m\ne n}b_m G_m\ge b_n/4\right)=O(q_n).
 \tag{1}
\]
This is a real-valued law by Borel–Cantelli. No finite first moment is
assumed. Concrete heavy-tailed choices follow below. Set \(L_0=B\),
\(L_{j+1}=\log L_j\), \(\lambda=\log(1/q_n)\), and
\[
 d_1=B,\qquad d_r=\max\{1,L_{r-1}/\lambda\}\quad (r\ge2).
\]
Each \(r\) is fixed as \(n\to\infty\). Then
\[
 \boxed{\displaystyle V_r=b+\frac{\log(B/d_r)+O_r(1)}b.} \tag{2}
\]
Constants may also depend on \(\delta\) and (1). The effective sample
size here means the iid Gaussian sample count giving this expected
maximum up to \(O(1/b)\), namely \(\Theta_r(kB/d_r)\). The actual number
of visits is always \(k\). The proof also controls the upper tail at the
relevant levels. This is an existence result for the class of arbitrary
real noise laws. A universal strict separation for every noise law is
not claimed.

### Two choices of scales

* For a designated \(R\ge1\), take \(q_n=L_{R-1}^{-2}\). Then
  \(d_{R+1}=1\), and \(d_R=L_{R-1}/(2L_R)\to\infty\) if \(R\ge2\).
  For \(R=1\) use \(d_1=B\). The gap is
  \((\log d_R+O_R(1))/b\), strictly larger in order than \(1/b\).
  For every fixed \(C\), an \(R\)-batch policy hits
  \(b+(\log B-C)/b\) with probability tending to zero. An
  \((R+1)\)-batch policy hits it with probability bounded away from
  zero and approaching one as \(C\) grows, in the iterated limit.
* A single law and sequence can give strict separation **simultaneously**
  for all fixed adjacent batch counts. Take \(q_n=2^{-n}\) and
  \(L_n\ge n^2\) at horizon \(n\). For each fixed \(r\ge2\),
  \(d_r/d_{r+1}=L_{r-1}/L_r\to\infty\), and \(d_1/d_2\to\infty\)
  too. Here no fixed batch count reaches the full \(kB\) scale.
  Alternatively, to reach that scale at each prescribed \(R+1\) on its
  own subsequence with one law, let the first construction's index \(R\)
  cycle through blocks \((1),(1,2),(1,2,3),\ldots\), taking \(k_n\) sufficiently
  large at each step.

For these choices, choose \(k_n\) recursively so that
\(q_n\le q_{n-1}/2\) and the tail probability in (1) using only \(Z\)
and older summands is at most \(q_n\). This is feasible since the
finite older sum has an exponential moment at some positive argument
and all prescribed probabilities decay at most polynomially in \(b_n\)
at that step. Future nonzero summands have total probability at most
\(q_n\). Finally \(\Pr(W\ge b_n)\ge q_n/2\), so these choices have no
positive exponential moment. The simultaneous example has no finite
positive absolute moment. The construction uses one-sided shifts.

## Proof

### Reduction to independent groups

In the ordered Gaussian Markov representation the only change in replacing
groups by independent copies is to reset the process across each gap.
The relative entropy from the true vector to this independent-group
vector is \(-(k-1)\log(1-k^{-8})/2=O(k^{-7})\), by the chain rule
and the mutual information of two standard normals of correlation
\(k^{-4}\). Thus the total variation distance is \(O(k^{-7/2})\).
The Gaussian union bound gives
\(\mathbb E\max_{g,i}|X_{gi}|^2=O(\log(kB))=O(b^2)\) in either model.
A maximal coupling with shared noise and policy randomness and
Cauchy–Schwarz transfer every expected reward with error \(o(1/b)\),
uniformly in the policy. Work with independent groups henceforth.

### A transcript comparison valid under adaptation

Fix group \(g\). Let \(P\) be the ordinary law, \(P_g^*\) the experiment
replacing its latent vector by the deterministic all-\(b\) vector,
and \(P_{gi,z}\) the ordinary law conditional on \(X_{gi}=z\).
Other groups stay independent with their original laws. Truncate a
transcript before revealing more than \(s\) readings from \(g\).
Batch decisions made before that cap is exceeded are available.
For any event \(A\) measurable with this information,
\[
 P_g^*(A)\ \le\ \exp((\lambda+1/2)s)\,P(A). \tag{3}
\]
Indeed assign iid noises by visit order in \(g\), and condition the
first \(s\) geometric variables at level \(n\) to be positive. This
costs \(q_n^s\). Memorylessness shifts precisely those noises by \(b\)
and leaves their residual law unchanged, including **all** other scales.
This avoids a loss when another noise bump appears among many readings.

Condition on residual non-Gaussian shifts, external randomness including
all other groups, and the policy seed. In the shifted ordinary experiment
relative to the all-\(b\) experiment the transcript density ratio is
\[
 \mathbb E_X \exp\left\{\sum_{t=1}^{h}
        (X_{i_t}e_t-X_{i_t}^2/2)\right\}\ \ge\ e^{-h/2},\qquad h\le s.
\]
Here \(e_t\) is the Gaussian residual under the surrogate and \(i_t\)
is the site chosen on the given transcript. Both are fixed in the
integral against the ordinary latent prior. The formula follows by
multiplying conditional Gaussian densities along that transcript.
The inequality is Jensen's inequality, since each latent coordinate
has mean zero and second moment one. Stopping and adaptive choices
require no extra factor. Integrating proves (3).

For \(b\le z\le b+5\log b/b\),
\[
 |P_{gi,z}(A)-P_g^*(A)|\le C s B/b. \tag{4}
\]
Given the target value, each group coordinate has mean
\(z e^{-|i-j|/b^2}\) and variance at most \(2B/b^2\).
Hence the expected maximum discrepancy from \(b\) is at most
\(C(\log b+B+\sqrt{B\log(2B)})/b=O(B/b)\). Conditional on the full
latent path, couple sequential Gaussian readings up to the first
discrepancy, sharing all shifts. Each step costs at most a constant
times the maximum discrepancy in total variation. This proves (4).
For \(s=O_r(\log B)\), its error is \(o(1/\log B)\).

### Upper bound by counting groups crossing thresholds

The case \(r=1\) follows by a union bound over the \(k\) preselected
sites. Take \(d=d_r\) for every \(r\).
For \(r\ge2\) and \(d\le16\), the union bound
over all \(kB\) sites suffices with a factor at most 16. Otherwise put
\(a_j=L_{r-j}\) for \(1\le j\le r\), so \(a_r=B\) and
\(a_{j+1}=\exp(a_j)\). Define integer thresholds
\[
 m_0=0,\qquad m_j=\left\lfloor a_j/(8\lambda)\right\rfloor
 \ (1\le j<r),\qquad m_r=\lfloor B/d\rfloor.
\]
They are increasing for large \(n\). Let \(N_j(g)\) be the number
assigned to \(g\) through batch \(j\). The event \(A_{gj}\) that
\(N_j(g)>m_j\) for the **first** time at batch \(j\) is determined
with at most \(m_{j-1}\) readings from \(g\). If a previous batch has
already crossed its threshold, stop there and return false. Thus (3)
and the deterministic budget \(\sum_g N_j(g)\le k\) imply
\[
 \frac1k\sum_g P_g^*(A_{gj})
 \le \frac{\exp((\lambda+1/2)m_{j-1})}{m_j+1}.
\]
For \(j=1\) this is \(O(1/d)\). For \(2\le j<r\) it is
\(O(\lambda a_j^{-3/4})=o(1/d)\) since \(\lambda\to\infty\)
and \(a_j\ge e^{a_1}\). For \(j=r\) it is at most \(d B^{-3/4}\),
also \(o(1/d)\) because \(d\le\log B\) eventually.

For site \(i\) let \(D_{gi}\) mean either some threshold crossing
or its visit with no crossing. This event contains the visit and
requires at most \(m_{r-1}\) readings from \(g\). The final batch's
assignment, before any of its readings, suffices. Under the **same**
surrogate for every target \(i\) in \(g\), at most \(m_r\) sites can
be visited without crossing. Therefore uniformly in the window of (4),
\[
 \begin{aligned}
 \frac1{kB}\sum_{g,i}P_{gi,z}(i\text{ visited in }g)
 &\le \frac1{kB}\sum_{g,i}P_g^*(D_{gi}) + O(m_{r-1}B/b)\\
 &\le \frac{m_r}B+\frac1k\sum_{g,j}P_g^*(A_{gj})+o(1/d)
 = O_r(1/d).
 \end{aligned} \tag{5}
\]
The small conditional approximation error is paid **after** the
likelihood comparison, so it incurs no exponential multiplier.

Writing \(H\) for the true maximum visited, integrate (5) against the
standard normal density and sum over sites. For \(b\le x\le u\), with
\(u=b+5\log b/b\),
\[
 \Pr(H\ge x)\le C_r(kB/d)\bar\Phi(x)+kB\bar\Phi(u).
 \tag{6}
\]
Above \(u\) use the unconditional union bound. For
\(x_0=b+\log(B/d)/b\), Mills' ratio gives
\((kB/d)\bar\Phi(x_0)=1+o(1)\) and \(kB\bar\Phi(u)=O(Bb^{-5})\).
Since \(\bar\Phi(x+t)\le e^{-xt}\bar\Phi(x)\) for \(t\ge0,x>0\),
integration yields \(\mathbb E(H-x_0)_+=O_r(1/b)\).

### Matching screening policy

For \(r=1\), take one site per group. For \(r\ge2\) use
\(a_j=L_{r-j}\) and \(d=d_r\) whether or not \(d\le16\).
Start \(M=\lfloor c_r k/d\rfloor\) groups. In each batch
\(j=1,\ldots,r-1\), query
\[
 s_j=\left\lceil 8a_j/\lambda\right\rceil
\]
fresh sites in a fixed order per surviving group. Retain a group only
if **every** new reading is at least \(b/2\). In the final batch
complete every survivor. The screening lengths total \(O_r(\log B)<B\).
If a batch would exceed the remaining budget, truncate the list.
Fill any unused slots arbitrarily.

First analyze the hypothetical policy without a cap. Its query counts
by group are independent and bounded by \(B\). The probability a group
has any latent value above \(b/4\) is at most \(B e^{-b^2/32}\).
Otherwise every reading exceeding \(b/2\) requires noise at least
\(b/4\), with probability \(O(q_n)\) by (1) and
\(\Pr(G_n\ge1)=q_n\). Conditional on the latent path, fresh noises
are independent. The probability a group reaches batch \(j+1\) is
then at most
\[
 B e^{-b^2/32}+(Cq_n)^{s_j}
 \le B e^{-b^2/32}+a_{j+1}^{-4}.
\]
As \(s_1\le 1+8d\) and later batch lengths are bounded by
\(1+8a_{j+1}\), including the final completion, the expected count per
group is \(O_r(d)\). Choose \(c_r>0\) small enough that the expected
total is at most \(k/2\). Its variance is at most \(Bk/2\), so the
overflow probability is \(O(B/k)\) by Chebyshev.

For \(0.9b\le x\le1.1b\), the chance a particular group contains
a value at least \(x\) is at least \(c B\bar\Phi(x)\). To see this,
count its exceedances. For two sites separated by \(h\) mesh steps,
\(\rho=e^{-h/b^2}\), the normalized sum gives
\[
 \Pr(X_i\ge x,X_{i+h}\ge x)
 \le \bar\Phi\left(x\sqrt{2/(1+\rho)}\right)
 \le \bar\Phi(x)e^{-c h},
\]
using \(1-\rho\ge h/(2b^2)\) here. The second moment of the count is
at most a constant times its mean. Cauchy–Schwarz gives the claim.

The chance that the group's range exceeds \(b/8\) is at most
\(2B^2 e^{-c b^4/B}=o(B\bar\Phi(1.1b))\), by the Gaussian increment
bound. Independently, all \(B\) standard Gaussian noise components
are at least \(-b/4\) with probability \(1-o(1)\). All shifts are
nonnegative. Thus with probability at least \(c' B\bar\Phi(x)\) the
group contains a value at least \(x\) and all its readings exceed
\(b/2\). On this event it survives and is completed unless the budget
overflows. Independence across groups gives
\[
 \Pr(H<x)\le \exp[-c_r'(kB/d)\bar\Phi(x)]+O(B/k).
 \tag{7}
\]
The same bound holds for the one-batch policy with \(d_1=B\).

For \(x=x_0-v/b\) in \([0.9b,x_0]\),
\(\bar\Phi(x)\ge e^{0.9v}\bar\Phi(x_0)\). Integrating (7) in this
range costs \(O_r(1/b)\). Below \(0.9b\), use Cauchy–Schwarz, (7) at
\(0.9b\), and \(\mathbb E\max |X_{gi}|^2=O(b^2)\) to get \(o(1/b)\).
This proves the lower half of (2). Bounds (6) and (7) also yield
the asserted hit probabilities, with negligible transfer error.

## Scope of the rate proof

The expansions concern fixed batch counts and a lacunary sequence of
horizons. The proof does not establish uniformity in the number of batches.
Its bounded remainder is sharpened below in the separating regimes.
Gaussian smoothing is part of the constructed law. Simply putting
isolated bumps at the \(b_n\)'s without translated copies of the rest
of the law would not justify the exact transcript domination (3).

## Sharpening at the separating scales

For the two examples above the \(1/b\) correction also follows from the
first batch. Let \(E\) be standard exponential and \(S_j\) a random walk
with independent standard normal steps, independent of \(E\). Define
\[
 \theta=\Pr(E+\sqrt2 S_j-j\le0\text{ for all }j\ge1).
\]
Then \(0<\theta\le1\), and with \(\gamma\) Euler's constant,
\[
 \begin{aligned}
 V_1&=b+(\gamma+o(1))/b,\\
 V_r&=b+\{\log(B/d_r)+\gamma+\log\theta+o(1)\}/b,\qquad r\ge2,
 \tag{8}
 \end{aligned}
\]
for \(d_r\to\infty\) or \(\limsup L_{r-1}/\lambda<1\).
Both cases cover the separating scales. For the designated \(R\ge2\),
in particular, \(b(V_{R+1}-V_R)=\log d_R+o(1)\).
For \(R=1\) it is \(\log B+\log\theta+o(1)\).

### Full groups

For \(x/b\to1\), put \(p_B(x)=\Pr(\max_{i\le B}X_i>x)\) within one
group. Decomposing according to the last exceedance gives
\[
 \frac{p_B(x)}{B\bar\Phi(x)}
 =\frac1B\sum_{h=0}^{B-1}
   \Pr(X_1,\ldots,X_h\le x\mid X_0>x)
 \ \longrightarrow\ \theta. \tag{9}
\]
For fixed \(h\), conditional on \(X_0>x\), the initial overshoot
\(x(X_0-x)\) converges to \(E\) by the Gaussian tail ratio. The
Gaussian Markov recursion for \(x(X_j-x)\) has autoregressive
coefficient \(e^{-1/b^2}\), intercept \(x^2(e^{-1/b^2}-1)\to-1\),
and innovation standard deviation \(x\sqrt{1-e^{-2/b^2}}\to\sqrt2\).
This proves convergence for fixed \(h\). The pair bound in the
screening proof makes the effect of all later steps beyond \(h\)
at most \(\sum_{j>h}e^{-cj}\), uniformly up to \(B\).
This proves (9), and the second-moment lower bound gives \(\theta>0\).

Put \(x_t=b+(\log(B/d_r)+t)/b\) for fixed real \(t\). The chance
that **all** sites of \(M\sim \alpha k/d_r\) prespecified groups are
at most \(x_t\) converges to
\(\exp(-\alpha\theta e^{-t})\), by (9) and independence.
The associated normalized Gumbel limit has mean
\(\gamma+\log(\alpha\theta)\).

### Why the first batch is decisive

Take \(r\ge2\). Suppose first that \(d=d_r\to\infty\). Fix \(0<\eta<1/4\).
In the upper proof replace \(m_j\) for \(1\le j<r\) by
\(\lfloor(1-\eta)a_j/\lambda\rfloor\) and \(m_r\) by
\(\lfloor B/d^2\rfloor\).
Call a group large if its initial allocation exceeds \(m_1\).
This random set is independent of the Gaussian field because it is
chosen before observations. Its size is at most \(k/((1-\eta)d)\).
For the other groups the analog of (5), counting only visits in
groups with initial allocation at most \(m_1\), is **\(o(1/d)\)**.
Indeed the first crossing term is absent, the last noncrossing
contribution is at most \(d^{-2}\), and
\[
 e^{(\lambda+1/2)m_{j-1}}\le a_j^{1-\eta/2}\quad (2\le j\le r).
\]
The intermediate crossing terms are \(O_\eta(\lambda a_j^{-\eta/2})\)
and the final term is at most \(d^2 B^{-\eta/2}\), each \(o(1/d)\).
The approximation (4) still suffices. Consequently the chance of a
visited exceedance above \(x_t\) outside the large groups is \(o(1)\),
uniformly over policies. For the large groups an upper bound is to
reveal every site. This gives the full-groups upper tail with
\(\alpha=1/(1-\eta)\).

In the lower proof replace each \(s_j\) by
\(\lceil(1+\eta)a_j/\lambda\rceil\). The null survival term is
bounded by \(a_{j+1}^{-1-\eta/2}\) for all sufficiently large \(n\).
The expected cost of all batches after the first per initial group
is \(o(1)\). Thus one can start
\(\lfloor k/((1+2\eta)d)\rfloor\) groups with overflow probability
\(O_\eta(B/k)\). The range and noise bounds show that the probability
a given group exceeds \(x_t\) but fails screening is
\(o(B\bar\Phi(x_t))\). Summing over initial groups costs \(o(1)\).
This gives the full-groups lower tail comparison with
\(\alpha=1/(1+2\eta)\).

If \(\limsup L_{r-1}/\lambda<1\), then \(d=1\).
The upper comparison uses all groups. Choose sufficiently small
\(\eta>0\) that the modified first screen has length exactly one.
The expected cost is \(1+o(1)\) and the same lower comparison applies.

### Integrated comparison

Write \(T=b(H-b)-\log(B/d)\) and \(u=b+5\log b/b\). For \(r\ge2\),
\(\log(B/d)\to\infty\), so for each fixed \(A>0\) the entire window
\(x_t\), \(-A\le t\le A\), lies in \([b,u]\) eventually. In particular
the estimates apply also to negative centered levels. In the
\(d\to\infty\) case let \(\epsilon_n/d\) denote the bound from the
modified (5) on small initial groups, where \(\epsilon_n\to0\).
If \(H_{\rm small}\) is their visited maximum (empty maximum
\(-\infty\)), splitting off all sites above \(u\) gives
\[
 \begin{aligned}
 \int_{-A}^\infty \Pr(H_{\rm small}>x_t)\,dt
 &\le \epsilon_n(kB/d)\,b\int_{x_{-A}}^\infty\bar\Phi(x)\,dx
    + kB\,b\,(u-x_{-A}+1/u)\bar\Phi(u)\\
 &\le O_A(\epsilon_n)+O_A(Bb^{-5}\log b)=o(1).
 \end{aligned}
\]
We take \(n\to\infty\) before \(A\to\infty\).
The expectation identity for \(T\) adds the integral of
\(\Pr(T>t)\) over positive \(t\) and **subtracts** the integral of
\(\Pr(T\le t)\) over negative \(t\). For the upper bound, discard
the subtracted part below \(-A\). On the retained interval the
full-groups comparison applies, with negligible error just proved.
By (6) the positive integral above \(A\) is at most
\(C_r e^{-A}+o(1)\). For the lower bound, discard the positive
integral above \(A\). The modified policy still satisfies (7), so
the cost below \(-A\) is at most
\(\int_A^\infty\exp(-c_\eta e^{0.9v})\,dv+o(1)\), using the
earlier Cauchy–Schwarz bound below \(0.9b\). Integration on compact
intervals with the corresponding one-sided comparisons and then
\(A\to\infty\) gives mean bounds \(\gamma+\log(\alpha\theta)\) at
the respective values of \(\alpha\). Sending \(\eta\downarrow0\)
gives (8) for \(r\ge2\).

For \(r=1\), conditional on the prespecified group counts \(n_g\),
the nonexceedance probability is at least
\(\prod_g(1-n_g\bar\Phi(x_t))\to\exp(-e^{-t})\) uniformly, since
\(\sum_g n_g=k\) and \(\max_g n_g\le B=o(k)\). One site per group
attains this limit, and the same tail integration gives (8).

### Wider spacing removes the grid correction

Using within-group spacing \((\log b)^2/b^2\) leaves (2) unchanged
and makes (8) hold with \(\theta=1\). In (4) the discrepancy bound
becomes \(O(sB(\log b)^2/b)=o(1/\log B)\) for \(s=O_r(\log B)\).
The range failure bound becomes \(2B^2\exp[-c b^4/(B(\log b)^2)]\),
still negligible. The pair estimate improves to
\(\bar\Phi(x)\exp(-ch(\log b)^2)\), so the sum of all conditional
later exceedance probabilities in (9) is \(o(1)\). Thus each full
group has exceedance probability \((1+o(1))B\bar\Phi(x)\).
