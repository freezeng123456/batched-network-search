# Two batches for stationary Matérn clouds — prior work check

I found no direct proof or contradiction of the uniform additive comparison. The candidate contribution is access to the extreme values under a visit budget, especially **upper-bounding every adaptive policy on irregular clouds**. The leading coefficient alone has a classical explanation.

## Closest comparisons

- [Kim, Sanz-Alonso & Yang, §2.1, Assumption 2.2, Thm 2.5](https://arxiv.org/pdf/2210.10962). Same Gaussian noise and best **latent** visited value in (2.2)–(2.3). Sequential graph GP-UCB has high-probability guarantees for i.i.d. uniform samples on a fixed smooth compact manifold with an intrinsic GP. [Li, Sanz-Alonso & Yang, Thm 2.4](https://arxiv.org/pdf/2510.27643) study smooth objectives on compact metric graphs.
- [Wüthrich, Schölkopf & Krause, Cor. 1, Lem. 1](https://proceedings.neurips.cc/paper_files/paper/2021/file/3cec07e9ba5f5bb252d13f5f431e4bbb-Paper.pdf). For noiseless sequential search on N sites, the worst-case normalized regret has leading term \(1-\sqrt{\log k/\log N}\). The independent prior witnesses sharpness. This leaves the second-order, policy-to-policy gap unresolved.
- [Kandasamy et al., eq. 2, Thms 1–2](https://proceedings.mlr.press/v84/kandasamy18a/kandasamy18a.pdf) use the exact oracle score. Their synchronous Thompson bound includes \(M\sqrt{\log M}/k\) for M workers. [Nava et al., Thm 4](https://proceedings.mlr.press/v151/nava22a/nava22a.pdf) report a bound without that penalty. Even taking it at face value, maximum information gain can scale linearly in k on widely separated clouds. [Sugiura et al., eq. 11, Thm 4.3](https://arxiv.org/pdf/2603.01470v3) score the posterior-mean recommendation. All three bound regret against the global maximum.

**Proof caution.** Nava et al., Appendix C, Lemma 11, (38)–(39), lose the initial batch when summing. For one site, one batch, two draws, unit prior variance and unit noise variance, (38) requires \(1\le (1+1/\sqrt2)/2\). This refutes the lemma. For simple regret alone one can average batches 2 through T and apply (33) to the preceding batches. When justifying (33), condition on previous completed batches and current locations, excluding unrevealed current responses.

## Extreme-value check

[Dębicki, Hashorva & Michna, Thm 2.3, Remark 2.4, §3](https://arxiv.org/pdf/2510.06930v2) give the scalar box tail \(C T^d v(u)^d\bar\Phi(u)(1+o(1))\) for side T with \(Tv(u)\to\infty,\ \log T=o(u^2)\). Choose \(u^2(1-\rho(1/v))\sim1\). Matérn gives \(v\asymp u^{1/\min(\nu,1)}\), with an extra \(\sqrt{\log u}\) at \(\nu=1\). At \(u=\sqrt{2\log k}\) the log multiplicity divided by u yields the proposed coefficient, plus a \(\log\log\log k/u\) correction at the boundary. Their compound Poisson extension and [Tan & Wang's grid comparison](https://doi.org/10.1016/j.jmaa.2015.04.048) concern deterministic domains and distributional limits. Expectations still require tail control. [Li & Liu](https://arxiv.org/abs/1309.7365) discretize adaptively under an importance-sampling change of measure for simulation.

The decisive step is to bound the value of choosing a new neighborhood *after* seeing distant data. A deterministic box tail alone cannot justify that conditioning.
