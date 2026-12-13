# Independent check of the network prior

**No discrepancy detected on the rate-8 grid.** For each graph all 8,192 evaluation paths from `net.sample(8,64,5,1,j)` matched rate 512 at shared sites, including both derivatives. This check excludes off-grid accuracy and policy outcomes.

| Graph | Sites | Max absolute mean | Max relative variance error | RMS / max correlation error | Joint p |
|---|---:|---:|---:|---:|---:|
| Star | 41 | .02186 | 2.44% | .01033 / .03718 | .187 |
| Asymmetric | 40 | .03501 | 3.16% | .00996 / .03507 | .193 |

Across 1,762 Gaussian mean, chi-square variance and conditional noncentral-t correlation tests, minimum p was .000813 versus Bonferroni cutoff .0000284. Joint tests combine whitened means and independent Bartlett scatter coordinates by Fisher's method.

Maximum absolute covariance errors against the kernel were $2.00\times10^{-15}$ for the sampler's unit-input Gram matrix and $7.55\times10^{-15}$ for the independent spectrum. Relative scale error was $2.22\times10^{-16}$.

Subdivide into 40 segments of length $h=1/8$. With degree matrix $D$ and normalized adjacency eigenpairs $(\cos\theta_j,v_j)$, periodize the nodal resolvent and take half its second derivative in $s^2$ at $s=7$,
$$C=\frac{2}{h}D^{-1/2}\Big[\sum_j S_j v_jv_j^T\Big]D^{-1/2},\quad S_j=\sum_{n\in\mathbb Z}[49+((\theta_j+2\pi n)/h)^2]^{-3}.$$
The flux determinant cancels one Dirichlet factor per node. For $p$ nodes the arclength-average variance is $(\sum_j S_j+(40-p)\sum_{n\ge1}[49+(\pi n/h)^2]^{-3})/5$.

`python -B network_prior_check.py` used 35.18 CPU and 339.11 wall seconds including startup and shutdown. See [details and internal timings](records/network_prior_check.json).
