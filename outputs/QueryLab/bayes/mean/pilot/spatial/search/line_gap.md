# A strict round hierarchy on a finite path

Fix an integer \(R\ge1\). At each of at most \(R\) rounds a policy visits a batch of previously unvisited vertices, then sees their marks. A visited vertex earns a function of the marks of its neighbors visited in strictly earlier rounds. The policy must visit at least one vertex almost surely. Write \(G\) for total reward, \(N\) for total visits and \(c_R(L)=\sup_\pi E_\pi G/E_\pi N\) for a path of \(L\) vertices.

**Theorem.** For every \(L\ge 2R\),
\[
c_{R+1}(L)>c_R(L).
\]
This holds separately in both models below, with independent standard normal \(Z_i\).

* In the product model, marks are \(W_i=\exp(tZ_i-t^2/2)\), \(t>0\) fixed. Reward is the product of earlier neighboring marks, with empty product 1.
* In the sum model, marks are \(Z_i\). Reward is the sum of earlier neighboring marks, with empty sum 0.

Consequently full sequential observation beats any fixed \(R\) on such a path. This is strictness at each fixed \(t>0\) and finite \(R,L\). The argument gives no uniform quantitative gap as \(t\) varies. At \(t=0\) all product rewards equal 1.

## Penalized values

Set \(\lambda=c_R(L)\) in the model under consideration. We maximize \(E[G-\lambda N]\). This value is 0 for the mandatory problem at \(R,L\), and a positive value at \(R+1,L\) proves the result. Indeed, all path rewards have a policy-independent integrable envelope, by summing absolute values of all possible local payoffs. Thus \(\lambda\) is finite, and \(1\le N\le L\) gives the asserted zero supremum by approximating the ratio. Backward induction gives an optimizer. There are finitely many batches at each history, integrable continuation values, and measurable tie-breaking by a fixed ordering. Idle rounds can be compressed or used to synchronize independent components.

We also use optional problems allowing no visits. For the penalized objective, disjoint remaining intervals with fixed already observed boundaries have additive optional values with the same round budget. Independent component policies can run in parallel each round. Conversely, any joint policy restricted to one interval can simulate the rest from independent randomness given the fixed past. It cannot improve that interval's optimal value. The same argument works conditional on a fixed observed boundary shared by two intervals. It is essential here that the objective has been made additive before decomposing.

Let \(n\) be the smallest \(k\le L\) with \(c_R(k)=\lambda\). Shorter paths embed in longer ones by ignoring unused vertices. If \(n<L\), an optimizer on \(n\) visits its right endpoint with positive probability, or else it would achieve the same ratio on a shorter path. For \(n=1\) the visit is mandatory. Adjoin one new vertex on the right. In one extra round visit it just when that endpoint was visited and its mark exceeds \(\lambda\). Its only earlier neighbor is the old endpoint. The event of visiting the old endpoint is independent of its own mark, since the decision precedes revelation. The expected additional penalized reward is strictly positive by the unbounded upper tail. This settles \(n<L\).

Henceforth \(n=L\), and
\[
\delta=\min_{1\le k<L}\{\lambda-c_R(k)\}>0.
\]
For any fresh shorter nonempty path, a mandatory policy with at most \(R\) rounds has expected penalized value at most \(-\delta\), since \(E N\ge1\). The optional value is 0. These statements remain true with an observed boundary mark on one end that is **bad**, meaning \(w\le1\) in the product model or \(x\le0\) in the sum model. For any fixed such mark one can simulate the same choices on a fresh interval, whose rewards are at least as high pointwise. The probability \(p\) of a bad mark is positive.

## One boundary, one extra round

Let \(V_s(m;b)\) be the optional penalized value with at most \(s\) rounds left on an interval of \(m\) fresh vertices numbered from the left. Vertex 1 has a previously observed left neighbor of mark \(b\), and there is no right boundary neighbor. For sufficiently large \(H\), for every \(b>H\),
\[
 V_{s+1}(m;b)>V_s(m;b)
 \qquad (0\le s\le R-1,\ s+1\le m<L).
 \tag{1}
\]
Choose \(H>\lambda\), also positive in the product case, so that for every \(b>H\)
\[
 d(b)<p\delta,\qquad
 d(b)=
 \begin{cases}
 E[(\lambda-b W)_+] &\text{product},\\
 E[(\lambda-b-Z)_+] &\text{sum}.
 \end{cases}
\]
Such a choice follows by dominated convergence since \(W>0\) almost surely and \(Z\) is integrable. At \(s=0\), simply visiting vertex 1 yields \(b-\lambda>0\).

Proceed by induction. For \(s\ge1\), an optimal \(s\)-round policy has a nonempty first batch since visiting vertex 1 alone is profitable. Fix a deterministic optimizer. If that first batch is exactly \(\{1\}\), the remaining interval has boundary mark \(M_1\), where \(M_i\) denotes the corresponding mark in either model. Thus
\[
 V_s(m;b)=b-\lambda+E V_{s-1}(m-1;M_1).
\]
Visiting 1 alone and then using \(s\) remaining rounds improves this strictly by induction on \(\{M_1>H\}\), which has positive probability, and weakly improves it everywhere else.

Otherwise the first batch contains a vertex other than 1. The next three steps give a strict improvement.

1. **Force a visit to 1.** If the old policy never visits 1, append that visit after the old policy stops. This intermediate policy loses at most \(d(b)\) in expectation. If 2 was unvisited, the new reward is \(b>\lambda\). If 2 was visited, the reward is \(bW_2\) or \(b+Z_2\). Dropping the event of omission and taking the unconditional positive part bounds the loss even if the omission depends strongly on the mark of 2.
2. **Move 1 to its own opening round.** Simulate all original batches with 1 removed, hiding its mark from the simulation until the original policy would have observed it. The appended visit is now unnecessary. The policy takes at most \(s+1\) rounds. Its expected reward equals that of the intermediate policy, as verified below. The visit count is unchanged.
3. **Abort on a bad mark of 1.** In the moved policy the original first batch minus 1 is nonempty and fixed. Conditional on any bad mark of 1, the rest is therefore a mandatory policy on \(m-1\) vertices with at most \(s\le R\) rounds. Its conditional penalized value is at most \(-\delta\). Aborting after visiting 1 on this event gains at least \(p\delta>d(b)\).

For the exchange in step 2, let \(\tau_i\) be visit rounds of the intermediate policy, with \(\tau_i=\infty\) for an unvisited vertex. In particular \(\tau_1<\infty\). Only rewards of 1 and 2 can change. In the product model let \(B=W_3\) if 3 exists and was visited before 2, and \(B=1\) otherwise. The change in total reward is
\[
 -b(W_2-1)\mathbf1_{\{\tau_2<\tau_1\}}
 +(W_1-1)B\mathbf1_{\{\tau_2\le\tau_1\}}.
\]
Both terms have expectation zero. Whether 2 is visited strictly before 1 is determined before seeing the mark of 2, because 1 is guaranteed to be visited even if originally skipped. On the event that 2 is visited no later than 1, the factor \(B\) and the event itself are known before revealing the mark of 1. More formally, split each expression by the finite round of the relevant visit and condition on the history and batch choice just before revelation. The corresponding centered mark then has conditional mean zero. This also covers simultaneous visits. In the sum model the change is
\[
 -Z_2\mathbf1_{\{\tau_2<\tau_1\}}
 +Z_1\mathbf1_{\{\tau_2\le\tau_1\}},
\]
with the same justification. This proves (1).

## Starting from a fresh path

Take a deterministic mandatory \(R\)-round optimizer on \(L\) vertices. If its first batch contains at least two vertices, split off one vertex \(i\) into a new opening round, then simulate the original policy without \(i\). Ignoring the early revelation until the end of the original first batch preserves expected payoff. Each originally simultaneous neighbor of \(i\) now earns \(M_i\) in place of the empty reward, equal in expectation. All later payoffs and all counts are unchanged. On a bad mark of \(i\), abort instead. Given that mark, the remaining intervals are shorter and have nonpositive optional values. At least one is mandatory because the original first batch minus \(i\) is nonempty. Aborting thus improves expected penalized value by at least \(p\delta>0\).

If the first batch is a singleton \(\{i\}\), the longer remaining side has length \(m\ge\lceil(L-1)/2\rceil\ge R\). Orient it from \(i\) outward. With the extra round, its optional continuation value increases strictly on \(\{M_i>H\}\) by (1) at \(s=R-1\). On all other marks and on the other side it cannot decrease. The two continuations run in parallel. Hence the mandatory value with \(R+1\) rounds is positive in every case, proving the theorem.
