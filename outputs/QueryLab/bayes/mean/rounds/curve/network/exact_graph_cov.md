# Continuum graph covariance

`exact_graph_cov.make(edges, kappa=7.)` takes triples `(v,w,n)` with length
(n/8). Each location is a row `[zero_based_edge_index, arclength_from_v]`.
`model.matrix(x, y)` and `model.matrix(x)` give raw cross and symmetric
covariances. For unit arclength-averaged variance divide the field by
`model.scale()`, hence its covariance by `model.scale()**2`. Shared vertices
are canonicalized. Duplicate points can make the raw matrix singular.
No nugget or clipping is added.

## Resolvent and normalization

Write Δ for the nonnegative Kirchhoff Laplacian (edgewise −d²/dx²).
Use the parameter $p=κ\sqrt{1+h}$ and construct the resolvent of $p^2+Δ$.
For every edge of length $L$, set

$$
 B_e=\begin{pmatrix}1&e^{-pL}\\ e^{-pL}&1\end{pmatrix},
 \qquad D_e(s)=(e^{-ps}, e^{-p(L-s)}).
$$

Assemble $B$ diagonally by edge and zero-extend $D_e$ across other edges.
Let $U=B^{-1}$ and let $R$ lift vertex values to the incident edge ends.
The homogeneous solution with prescribed endpoint values $a$ is $D(s)Ua$,
since evaluation at the endpoints gives $BUa=a$. Its outward normal
derivatives are $p(2U-I)a$. Thus the vertex flux matrix is
$M=R^T p(2U-I) R$.

The free kernel $F$ equals $e^{-p|s-t|}/(2p)$ on the same edge and zero
across edges. Subtracting the homogeneous extension of its boundary
values gives the Dirichlet Green kernel $F-D(s)U D(t)^T/(2p)$.
By integration by parts, its negative vertex flux for a source at $t$
is $R^TU D(t)^T$. Solving for vertex values that cancel flux gives

$$
 G_p(s,t)=F(s,t)+D(s)\left[UR M^{-1}R^T U-U/(2p)\right]D(t)^T.
$$

The coefficient of $h^2$ in $G_p$ is exactly $κ^4(κ^2+Δ)^{-3}$ by
resolvent expansion. The code uses matrix Taylor coefficients through
order two, with the resulting coefficient divided by $κ^4$. The free
part reduces to $e^{-q}(q^2+3q+3)/(16κ^5)$ for $q=κ|s-t|$. The remainder
uses one precomputed matrix of size six times the number of edges and
ordinary matrix products. No spatial mesh or eigenmode cutoff enters the
covariance evaluator. The normalization uses 24-point Gauss–Legendre
quadrature on each piece of length at most $12/κ$ to integrate the
diagonal, then divides by total length and takes the square root.

## Independent numerical checks

Run from the workspace root with
`VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 work/venv/bin/python work/check_exact_graph_cov.py`.
The test uses an independent 2,048-term eigenfunction expansion. For m arms
of length L, a unit symmetric arm vector has a Neumann–Neumann interval
kernel N. Each of the other m−1 directions has a Dirichlet–Neumann interval
kernel H (zero at the center). Therefore the kernel between arms i and j is
$N/m+(\mathbf 1_{i=j}-1/m)H$. Frequencies are $nπ/L$ and $(n+1/2)π/L$,
respectively, for n ≥ 0. The trace is the corresponding sum of spectral
weights with multiplicities 1 and m−1. On the cases below, the omitted
diagonal tail of either channel is bounded by
$2L^5/[5π^6(2048-1)^5]$ via an integral test.

Each encoded edge includes both endpoints and 34 interior sites, including
near-endpoints. Errors below at κ=7 are maximum absolute errors divided
by the reference mean variance. The last column gives relative error in
the standard deviation.

| Graph | Scale | Symmetric | Cross | Scale error |
| --- | ---: | ---: | ---: | ---: |
| Unit interval | 0.003925237094012871 | 5.94e-15 | 4.84e-15 | 2.22e-16 |
| Same interval, three edges, one reversed | 0.003925237094012872 | 1.69e-14 | 1.69e-14 | 0 |
| Five arms, L = 1 | 0.003464845976580061 | 7.62e-15 | 4.45e-15 | 4.44e-16 |
| Five arms, L = 1, mixed orientations | 0.003464845976580061 | 2.12e-14 | 2.12e-14 | 4.44e-16 |
| Five arms, L = 1/8 | 0.003785438374817579 | 3.07e-15 | 2.60e-15 | 2.22e-16 |
| Five arms, L = 2 | 0.003403095489380289 | 3.36e-14 | 1.83e-14 | 7.99e-15 |

The smallest eigenvalue over the tested matrices, including duplicated
locations, was at least −1.31e−15 times the respective matrix's average
diagonal. The test script also prints short wall-time measurements for
100, 200 and 350 locations. These vary substantially with host load.
The tests verify the kernel and scale separately from any trial, sampler,
allocation policy or search discretization.
