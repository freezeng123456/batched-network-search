# Full Kirchhoff Matérn sampler and an interpolation bound

Run `venv/bin/python test_exact_graph_draw.py` from `work` to reproduce the deterministic covariance checks. The bridge decomposition is known. See Bolin, Simas and Wallin on [Markov properties](https://arxiv.org/abs/2304.03190) and [bridge representations](https://arxiv.org/abs/2609.18375). Below is the specific derivation used for exponent three.

```python
import numpy as np
from exact_graph_draw import make
sampler = make([(0, v, 8) for v in range(1, 6)], kappa=7, rate=1024)
jets = sampler.draw(np.random.default_rng(17), 32)
coarse = [edge[:, ::16] for edge in jets]  # exactly the embedded rate-64 grid
```

Each edge triple \((v,w,n)\) has length \(n/8\). Each output array has shape \((m,1+nR/8,3)\) at rate \(R\), including both endpoints. Channels are \(f,f',f''\) in physical arclength from \(v\) toward \(w\). The centered Gaussian field has covariance operator \((\kappa^2+\Delta)^{-3}\) for the nonnegative Kirchhoff Laplacian in arclength measure. There is no variance normalization, spectral truncation or added measurement noise. A fixed graph needs a single endpoint factorization. The draw cost per trajectory is \(O((|V|+|E|)^2+N)\) with \(N\) total mesh intervals, and memory for \(m\) simultaneous trajectories grows as \(O(m(N+|E|))\) apart from the saved plan and factors.

## Endpoint law

Write \(A=\kappa^2+\Delta\). The Cameron–Martin space is \(D(A^{3/2})\), requiring \(f\in D(A)\) and \(Af\in D(A^{1/2})\). Thus its elements are edgewise \(H^3\), have shared values and second derivatives at each vertex, and have outgoing first derivatives summing to zero. This follows from continuity of \(f\) and \(\kappa^2 f-f''\) and the Kirchhoff law for \(f\). Expanding \(\|A^{1/2}Af\|^2\) and integrating by parts cancels the vertex terms by those conditions. The energy is
\[
  \sum_e\int_e(\kappa^6 f^2+3\kappa^4 f'^2+3\kappa^2 f''^2+f'''^2)\,dx .
\]
These are requirements on the Cameron–Martin functions. Individual field paths admit continuous second derivatives on each closed edge, and need not have square-integrable third derivatives.

Set \(t=\kappa x,\ u(t)=\kappa^{5/2} f(t/\kappa)\), \(z=(u,u',u'')^\top\). The energy becomes the same expression for \(u\) at \(\kappa=1\). On each edge of scaled length \(T\), direct expansion gives
\[
 E_e=\int_0^T |(D+1)^3 u|^2 dt + z(0)^\top Bz(0)-z(T)^\top Bz(T),\qquad
 B=\begin{pmatrix}3&3&1\\3&8&3\\1&3&3\end{pmatrix}.
\]
For input \(w=(D+1)^3u\), the state equation is \(\dot z=Fz+e_3w\) with companion matrix \(F\) having bottom row \((-1,-3,-3)\). Its transition and input Gramian are
\[
 A_t=e^{-t}(I+t(F+I)+t^2(F+I)^2/2),\qquad
 Q_t=\int_0^t e^{-2s}p(s)p(s)^\top ds,\quad
 p=(s^2/2,s-s^2/2,1-2s+s^2/2)^\top .
\]
For fixed endpoint jets \(a,b\), the minimum squared norm of the input is \((b-A_Ta)^\top Q_T^{-1}(b-A_Ta)\), by projecting onto the rows of the endpoint input map. Add \(a^\top Ba-b^\top Bb\) to obtain the endpoint energy. The minimum Cameron–Martin energy for prescribed linear measurements is exactly the inverse-covariance quadratic form on their support, by orthogonal projection onto their representers. This proves the endpoint precision without any assumption of stationary initial jets on separate edges.

The implementation assembles this quadratic form in a basis with two shared coordinates and \(d-1\) free outgoing slopes per degree-\(d\) vertex. The last outgoing slope equals minus the sum of the others. At the right end of an edge the outgoing slope is minus the arclength derivative. A Cholesky solve gives the map from \(|V|+2|E|\) independent normals to all \(6|E|\) endpoint coordinates.

## Conditional draws and numerical behavior

Given the jets at all ends the remaining components are independent bridges, since the subspace with zero endpoint jets splits orthogonally by edge. Splitting one edge at scaled distances \(l,r\) gives a middle jet \(y\) with density proportional to
\[
 \exp\big[-(\|Q_l^{-1/2}(y-A_la)\|^2+\|Q_r^{-1/2}(b-A_ry)\|^2)/2\big].
\]
The two boundary corrections at \(y\) cancel. The same argument recursively supplies the entire grid. The code batches splits of equal widths, first constructing the grid of eighths and then refining. With the same generator state and batch size the power-of-two refinements share earlier draws. Slicing one fine sample is the most direct way to preserve that coupling.

The small-step noise scales are \(h^{5/2},h^{3/2},h^{1/2}\). The implementation integrates polynomial moments with the lower incomplete gamma function, avoiding cancellation between large state covariances. Whitening and rescaled QR solve the three-variable bridge regression. Very small \(\kappa L_e\) can make the endpoint form ill-conditioned. Extremely fine grids also amplify roundoff in the second-derivative update. The checks below concern \(\kappa=7\), lengths at least \(1/8\) and rates through 1024. No diagonal regularization is applied.

## Independent covariance checks

The test sends each independent input basis vector through the actual sampling code and forms the Gram matrix of the outputs. In dimensionless variables let \(K(s)=e^{-|s|}(s^2+3|s|+3)/16\), the inverse Fourier transform of \((1+\omega^2)^{-3}\). For length \(T\), sum the images
\(K(x-y+2jT)+K(x+y+2jT)\) over integers \(j\) for Neumann–Neumann boundaries. For Dirichlet–Neumann use \((-1)^j[K(x-y+2jT)-K(x+y+2jT)]\). These correspond to even reflection at the right end and the indicated parity at the left. The five-arm star separates into the constant arm direction with the first kernel and its orthogonal complement with the second. Differentiating through order two in each argument checks all nine channel pairs. The test retains images past a scaled distance of 60.

| Configuration | Rate | Largest absolute error in rescaled jet covariance |
|---|---:|---:|
| Interval of length 1 | 64 | \(1.03\,10^{-14}\) |
| Interval of length 5 | 16 | \(1.73\,10^{-15}\) |
| Interval of length 1/8 | 1024 | \(1.04\,10^{-11}\) |
| Five unit arms | 64 | \(1.05\,10^{-14}\) |
| Interval split four ways with two reversed edges | 40 | \(1.36\,10^{-14}\) |

A separate synthetic graph with a loop also passed exact agreement of grids at rates 8, 16, 64 and 512 against slices at rate 1024, shared values and curvatures, and outgoing slope residuals below \(10^{-14}\). These checks use neither policy trials nor held-out data.

## Continuous scoring by quintic Hermite interpolation

Let \(Hf\) match the three jets at both ends of every cell of length \(h=1/R\), using a polynomial of degree at most five per cell. For \(N\) cells across the graph, any integer \(q\ge1\), and any \(0<\delta<1\), the following holds for one draw in raw units, ignoring floating point error.
\[
 \Pr\left\{\|f-Hf\|_\infty >
 h^{5/2}\left(\frac1{\sqrt{20480}}+\frac1{q\sqrt{24}}\right)
 \sqrt{2\log(4qN/\delta)}\right\}\le\delta .
\]

To prove this, take a unit Cameron–Martin function \(g\). On each cell \(e=g-Hg\) has zero endpoint jets and \(e'''\) is orthogonal to all quadratics by integration by parts. Hence \(\|e'''\|_2\le\|g'''\|_2\le1\). At relative position \(t\in[0,1]\) the squared norm of the evaluation functional is bounded by \(h^5\) times the squared distance from \((t-s)_+^2/2\) to the quadratics on \([0,1]\). With indices \(i,j=0,1,2\), \(G_{ij}=1/(1+i+j)\) and \(m_i=t^{i+3}/[(i+1)(i+2)(i+3)]\), this distance squared is
\[
 t^5/20-m^\top G^{-1}m=t^5(1-t)^5/20\le1/20480.
\]
Integrating the third derivative twice from the nearer endpoint gives \(|e'|^2\le(h/2)^3/3=h^3/24\). Therefore the pointwise standard deviations of \(X=f-Hf\) and \(X'\) are bounded by \(s_0=h^{5/2}/\sqrt{20480}\) and \(s_1=h^{3/2}/\sqrt{24}\), by Gaussian duality.

Split each cell into \(q\) equal segments of length \(b=h/q\). For each segment with left end \(a\),
\[
 \sup_{x\in[a,a+b]} |X(x)| \le
 \int_0^1 (|X(a)|+b|X'(a+bt)|)\,dt .
\]
For \(\lambda>0\), exponentiate, use Jensen's inequality, and sum over all \(qN\) segments and four sign pairs. Each signed sum is centered Gaussian with standard deviation at most \(s_0+bs_1\), giving
\(\mathbb E e^{\lambda\|X\|_\infty}\le4qN e^{\lambda^2(s_0+bs_1)^2/2}\). Optimizing the Chernoff bound proves the claim.

At total length 5, \(q=256\), \(\delta=10^{-8}\), the upper bounds rounded up are \(1.07\,10^{-8}\) at rate 512 and \(1.911\,10^{-9}\) at rate 1024. Divide \(\delta\) by the number of trajectories for simultaneous coverage. The bound applies to a continuous maximum of \(Hf\), which requires checking endpoints and all real in-cell roots of its quartic derivative, or a separately bounded optimization error. A gap between two maxima, or a maximum and a recommendation, changes by at most twice the bound for the same realized choices, even adaptive ones. A grid-only maximum, cubic interpolation, or the effect on future decisions of rerunning a noisy policy with changed observations needs its own check.

## Evaluating adaptive designs

`net_quintic.evaluate(paths, rate, loc)` accepts zero-based edge indices and physical distances in a shared \((C,2)\) or trajectory-specific \((m,C,2)\) array, returning \((m,C)\). `net_quintic.peak(paths, rate)` returns four length-\(m\) arrays with peak value, edge index, distance and negative second derivative of the interpolant. Knot locations win ties against interior roots. The peak routine first finds the greatest observed knot and discards cells where none of the four internal Bernstein control values can exceed it. The convex-hull property justifies this screening. For a single positive-to-negative sign variation in the quartic derivative's Bernstein controls, Descartes' rule after \(s=t/(1-t)\) gives exactly one interior zero. We bisect it 38 times. For mixed signs in other orders, a polynomial root solve supplies candidates. Floating-point handling of repeated or nearly coincident roots is an approximation.

Run `venv/bin/python test_net_quintic.py` for a check against independently constructed SciPy BPoly polynomials and every PPoly derivative root, without screening. Across 48 synthetic smooth paths at rates 128 and 512, the largest discrepancies were below \(9\cdot 10^{-19}\) for value, \(1.6\cdot10^{-13}\) for distance and \(2.2\cdot10^{-12}\) for negative second derivative, with no edge disagreements. The check also passed 256 rough synthetic cases and exact leaf-atom tests.

The preceding interpolation bound alone concerns a fixed trajectory. There is an additional distributional check for adaptive policies using at most \(B\) measurements, each with independent Gaussian noise of standard deviation \(\sigma>0\). Fix \(f\) with \(\|f-Hf\|_\infty\le\epsilon\). Suppose both runs use the same policy kernel at each possible history and see the field only through those noisy observations. By the relative entropy chain rule the conditional transcript divergence is at most \(B\epsilon^2/(2\sigma^2)\), even for adaptive locations. At a common history the next location law is identical and each scalar observation mean changes by at most \(\epsilon\). Pinsker's inequality bounds total variation by \(\min(1,\sqrt B\,\epsilon/(2\sigma))\). Averaging over latent fields and allowing the interpolation event to fail adds at most \(\delta\). For fixed \(f\) on the good event, the expected best-visited gap or recommendation gap changes by at most \(2\epsilon\) plus this conditional total variation times the range of \(f\). This concerns one policy's law. It does not by itself couple paired policies using shared noises, certify pathwise agreement of their decisions, or control the effect of fitting a policy from a different training sample.
