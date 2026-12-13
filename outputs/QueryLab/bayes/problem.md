# A sampled objective and the best visit

Consider the known unit flat torus of fixed dimension \(m\ge1\). The objective f is one draw from the real, centered stationary Gaussian process with spectral weights
\[
 \lambda_j=(1+4\pi^2\|j\|^2)^{-(m/2+\nu)},\qquad j\in\mathbb Z^m,\quad 2<\nu<3
\]
in the usual complex Fourier basis. Smoothness is known and fixed. A learner gets T adaptive queries with independent \(N(0,1)\) noise added to each value, one site per round, repetitions allowed. The learner knows the prior and horizon. Performance uses the **largest true value at a queried site**, without requiring a recommendation. Probability includes the objective, noise, design if random, and learner coins. For nonnegative loss R use \(\inf\{r\ge0:\Pr(R\le r)\ge0.9\}\).

1. With access to the entire torus, determine the asymptotic order, up to fixed multiplicative constants, of the optimal quantile of the gap from the global maximum. Prove an attainable upper bound and a converse against all adaptive algorithms.
2. Now restrict queries to a revealed iid uniform cloud, drawn independently of f, of size \(N=N(T)\ge T\). The benchmark is the best site in this cloud. Identify a threshold order \(N_*(T)\) such that \(N/N_*\to0\) allows querying a maximizing site with probability tending to one, while \(N/N_*\to\infty\) forces that probability to tend to zero for every algorithm. Give the optimal quantile order in the latter regime. No constant-window characterization is required.

You may assume as facts that f is almost surely \(C^{2,\alpha}\) for any \(0<\alpha<\nu-2\) and has a unique global maximum with negative definite Hessian there. Standard Fourier, Gaussian conditioning, probability and calculus results may be used with their hypotheses checked. No deterministic bound on the path's RKHS norm is available.

Provide a mathematical argument or state the first gap. Use this question alone, without browsing, listing files, searching, experiments, outside code, or collaboration. Include no process or authorship clues in your submission.
