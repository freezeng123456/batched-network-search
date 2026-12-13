# Fixed-batch Matérn source audit

**Question.** Does prior work settle \(2/d+2a_{R-1}\) for expected best true visit under unit Gaussian noise? I found no matching theorem.

**Scope.** [Kim, Sanz-Alonso & Yang](https://arxiv.org/pdf/2210.10962), (2.4), define this continuum loss. Theorem 2.5 and Corollary 2.7 give sequential graph-UCB probability bounds. Proposition 2.3 requires \(d\ge2,\ s=\nu+d/2>3d/2-1/2\). [Sugiura et al.](https://arxiv.org/pdf/2603.01470), (11), Theorem 4.3, evaluate a posterior-mean recommendation.

**Precedents.** [Duchi, Ruan & Yun](https://proceedings.mlr.press/v75/duchi18a/duchi18a.pdf), Theorems 2(2), 3(2), obtain \([1-(d/(d+4))^M]/2=2a_M\) at formal \(\nu=2\) for strongly convex recommendations. [Akhavan et al.](https://jmlr.org/papers/volume25/22-1396/22-1396.pdf), Theorems 5–6, 9, give the passive \(a_1\) location exponent. [Belitser et al.](https://arxiv.org/pdf/1302.4561), Theorem 1, §4, iterate \(a\mapsto(\nu-1)a\) until saturation. [Zhang et al.](https://arxiv.org/pdf/2610.00276), Theorem 3.2, give fully adaptive strongly convex objective exponent \((\nu-1)/\nu\).

**Conflict.** [Nava et al.](https://proceedings.mlr.press/v151/nava22a/nava22a.pdf), Theorems 4–5, imply one-batch \(O(\sqrt{\gamma_T\log T/T})\). Lemma 11 drops the first-batch term summing (39), as in [Contal et al.](https://arxiv.org/pdf/1304.5350), Lemma 3. Splitting [torus Fourier modes](https://arxiv.org/pdf/2006.10160) (Theorem 5) at \(L=T^{1/(2\nu+d)}\) gives \(\gamma_T\lesssim L^d\log T+TL^{-2\nu}\). This violates \(\Omega(T^{-2/d})\) when \(d(\nu-2)>4\nu\). A small \(C^2\) neighborhood of \(\sum_j\cos(2\pi x_j)\) has positive prior mass and uniformly quadratic peak separation. Translation averaging gives probability at least half of missing radius \(c_dT^{-1/d}\) by a volume bound.

**Open test.** For later batches, control conditional maximizer concentration under the fixed GP prior. Worst-case localization alone cannot supply that lower bound.
