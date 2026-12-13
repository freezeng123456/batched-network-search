# The expected value of the best visit

Fix any integer \(m\ge2\) and any real \(2<\nu<3\). On the flat torus \(\mathbb R^m/\mathbb Z^m\), draw a centered, real, continuous Gaussian process with covariance operator \((1+\Delta)^{-(\nu+m/2)}\) using the nonnegative Laplacian. Make T adaptive point evaluations anywhere on the torus, receiving true value plus independent standard Gaussian noise on each visit. Repeats count. The procedure may randomize independently. Loss is
\[
 D_T=\max_x f(x)-\max_{1\le i\le T}f(x_i).
\]
True visit values determine the score. There is no requirement to identify the winner. Write \(a=(\nu-1)/(2\nu)\), \(r=T^{-a-1/m}\).

Prove or disprove that some procedure satisfies
\[
 \big(\mathbb E D_T^{\,1+\delta}\big)^{1/(1+\delta)}
       \le C r^2(\log T)^B
\]
for all sufficiently large T, for some constants \(\delta>0,C,B<\infty\) depending only on \(m,\nu\). Give the procedure and proof, or a rigorous obstruction for at least one admissible pair. The expectation includes the prior and the observations. If you can, obtain the same assertion with \(B=0\). A weaker result should state the first obstruction and its scope.

You are given that the best attainable 90th percentile has order \(r^2\), with no tail bound provided. You may use that sample paths are almost surely twice continuously differentiable with a unique nondegenerate maximum, the Cameron–Martin norm is the periodic Sobolev norm of order \(\nu+m/2\), and the Hessian's increments have standard deviation at most \(C d^{\nu-2}\) at torus distance d. You may use standard results, stating hypotheses and checking applicability. There is no computational time bound. Use only this question and your own derivations. No web, other files, simulations, collaboration or search. Give mathematical content only. Leave out names, process clues and review notes.
