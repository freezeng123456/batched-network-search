# Priority check for Gaussian batch selection

The broad hardness claim already appears in print. The potentially distinctive result is an inverse-polynomial gap for selecting an explicit subset of planar integer sites under one fixed stationary Matérn prior, even after a single prescribed noiseless observation. I did not locate that restricted theorem in the papers below. Priority remains uncertain.

## Closest statements

* [Azimi, Fern and Fern, NeurIPS 2010, p. 6, “Baseline Batch Policies”](https://proceedings.neurips.cc/paper/2010/file/e702e51da2c0f5be4dd354bb3e295d37-Paper.pdf#page=6) explicitly state NP-hardness immediately after defining Gaussian posterior EMAX, \(E[\max_{i\in S}F_i\mid D]\), with \(|S|=k\). The paragraph gives no reduction or direct citation for hardness. Its [7] supports greedy approximation and [20] concerns [bounds for the value of a given Gaussian maximum](https://emunix.emich.edu/~aross15/q/papers/bounds_Emax.pdf). EMAX can be negative on a realization. With incumbent zero, qEI instead clips the maximum at zero.
* [Wilson, Hutter and Deisenroth, NeurIPS 2018, §3.2 and App. A.3](https://arxiv.org/pdf/1805.10196#page=6) treat expected maxima of pointwise utilities, including qEI. They justify greedy selection for normalized monotone submodular objectives and [distinguish simple regret from EI](https://arxiv.org/pdf/1805.10196#page=15). The greedy guarantee is compatible with inverse-polynomial hardness.
* [Kleinberg and Raghu, §4](https://arxiv.org/pdf/1506.00147#page=19) reduce Set Cover using dependent indicators. [Mehta, Nadav, Psomas and Rubinstein, Theorems 1–2](https://arxiv.org/pdf/2012.07935#page=3) give hardness and a PTAS for independent discrete scores and acknowledge earlier work on K-MAX. Neither construction gives Gaussian scores.
* [Bergman, Cardonha, Imbrogno and Lozano, Theorem 1](https://arxiv.org/pdf/2112.07002#page=4) optimize two binary linear combinations of Gaussian scores. The family of possible combinations can be exponential. Choosing two coordinates from an explicit list permits enumeration. [Liu, Liu and Teo, Theorem 3](https://iora.nus.edu.sg/wp-content/uploads/2024/04/PickingWinners.pdf) concern a distributionally robust portfolio of constructed lineups.

## Source for the geometric restriction

[Bringmann, Cabello and Emmerich, SoCG 2017, §3.1, Lemma 3.1](https://drops.dagstuhl.de/storage/00lipics/lipics-vol077-socg2017/LIPIcs.SoCG.2017.22/LIPIcs.SoCG.2017.22.pdf#page=4) prove NP-completeness of Independent Set on Induced Triangular Grid. The [full proof, pp. 3–5](https://arxiv.org/pdf/1803.00849v1#page=4), gives polynomial-size drawings and turns each edge of a subcubic planar graph into an induced path with an even number of internal vertices. Each pair of subdivisions increases the independence number by one. The hard instances retain maximum degree three. In general the grid has degree six.

For integer indices \(i,j\), the original embedding is \((i+j/2,\sqrt3 j/2)\). A displacement \((a,b)\) in index space gives squared distance \(a^2+ab+b^2\equiv(a-b)^2\pmod 3\). Thus edges have length 1 and nonedges have length at least \(\sqrt3\). For integer input coordinates take \((8i+4j,7j)\). This stretches each direction by at least 8, so nonedges have length at least \(8\sqrt3\). Edge lengths are 8 or \(\sqrt{65}\).

## Independent check of a quantitative version

Take \(2\le k\le n\), \(m=\lceil\log_2 n\rceil\), sites \(m(32+8i+4j,7j)\) with nonnegative indices, and unit-variance Matérn-\(1/2\) kernel \(K(d)=e^{-d}\). Define
\[
 \epsilon=e^{-\sqrt{65}m}\ge 2^{-12m}\ge 2^{-12}n^{-12},
 \qquad \delta=e^{-8\sqrt3m}\le \epsilon n^{-8}.
\]
Every edge has correlation at least \(\epsilon\). Nonedge correlations and correlations with a pilot at the origin are at most \(\delta\). Every off-diagonal entry is at most \(e^{-8m}\), hence the joint covariance is well conditioned by the row sum bound.

Write \(A_k\) for the independent standard-normal value, with clipping at zero for qEI and without clipping for EMAX. Before conditioning, an independent set has value at least \(\sqrt{1-\delta}A_k\ge A_k-k\delta\). Use [Slepian comparison](https://link.springer.com/content/pdf/10.1007/s004400100176.pdf#page=1) with equicorrelation \(\delta\) and Jensen's inequality over the common noise.

A set containing an edge has value at most the value for a single correlated pair at \(\epsilon\) and otherwise independent coordinates, by the same comparison. For \(u\ge0\), [Plackett's identity, Eq. (2.5)](https://arxiv.org/pdf/0912.2816#page=3) gives
\(\Phi_2(u,u;\epsilon)-\Phi(u)^2\ge\epsilon\phi(u)^2\)
since \(\phi_2(u,u;r)\ge\phi(u)^2\) for \(0\le r\le\epsilon\). The CDF difference is nonnegative on the entire real line. Integrating just the positive half and using \(\phi(u)\ge\sqrt{2/\pi}(1-\Phi(u))\), which follows by shifting the Gaussian tail integral, gives a loss of at least
\[
 \epsilon\int_0^\infty\phi(u)^2\Phi(u)^{k-2}du
 \ge \epsilon\sqrt{2/\pi}\int_{1/2}^1(1-v)v^{k-2}dv
 =\epsilon\sqrt{2/\pi}\frac{1-(k+1)2^{-k}}{k(k-1)}
 \ge \frac{\epsilon}{6k^2}.
\]

For the noiseless observation \(F_0=0\), couple the posterior scores as \(F_i-K_{i0}F_0\) from the prior. These residuals are independent of \(F_0\). The expected change of either maximum is at most \(\delta E|F_0|\le\delta\). This avoids applying an equal-variance comparison directly to the posterior.

YES has a set worth at least \(A_k-(k+1)\delta\). In NO every set is worth at most \(A_k-\epsilon/(6k^2)+\delta\). Since \((k+2)k^2 n^{-8}\le1/16\), the gap exceeds \(2^{-16}n^{-14}\). In YES, every returned set within that additive accuracy must be independent, so checking the returned indices suffices for search hardness. For value hardness the midpoint substitute \(A_k-\epsilon/(12k^2)\) has slack at least \(\epsilon/(32k^2)\) on each side. A rational approximation is computable in polynomial time by integrating \(1-\Phi^k\) on the positive half-line and, for EMAX, subtracting the integral of \((1-\Phi)^k\). Truncate at \(O(\sqrt{\log n})\) with tail error bounded by \(2k\phi(L)\) at cutoff \(L\), then use monotonicity for inverse-polynomial mesh error and a Taylor expansion for \(e^{-x^2/2}\) to inverse-polynomial accuracy.

This construction uses a growing domain and variable batch size. It yields neither hardness of constant-factor approximation nor hardness for a fixed compact domain with fixed lengthscale. A fixed observed pilot and an unevaluated random pilot define different objectives.
