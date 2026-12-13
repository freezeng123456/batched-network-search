# A bound on the number of places requiring a local fit

Use the law in the [moment problem](problem.md) and let \(\alpha=\nu-2\in(0,1)\). The argument also works on a fixed closed manifold in finitely many smooth charts with compact inner boxes. Use coordinate gradients and coordinate Hessians, and assume a uniform constant in the Hessian increment bound and equivalence of the Cameron–Martin norm to \(H^{\nu+m/2}\). The constants below may depend on the fixed geometry. Use \(A=(\log T)^2\) and cubes of dyadic side \(T^{-1}\le s\le s_0\) in a box. Count a cube if at some point in it
\[
                  |\nabla f|\le C_0 A s^{1+\alpha}.
\]
For every fixed D the count at every such scale is at most \((\log T)^{B_m}\) except with probability \(O_D(T^{-D})\). The exponent can be chosen independent of D. This does not assume independent neighboring candidates.

## 1. Conditional shifts

On a ball of radius \(cR\) inside the chart we can add a constant gradient
\(R^{1+\alpha}Z\) with \(Z\) a nondegenerate Gaussian of uniformly fixed isotropic covariance, independent of the remaining process, leaving the process outside a ball of radius \(2cR\) unchanged. Here \(R\le1\) and c is any sufficiently small fixed constant. Indeed the functions
\[
 g_i(x)=R^{1+\alpha}(x_i-y_i)\chi((x-y)/R)
\]
with \(\chi=1\) on the inner ball and supported on the outer one have Cameron–Martin norms bounded by a common constant. The amplitude is \(R^\nu\) and Sobolev scaling gives the bound. Subtracting a sufficiently small fixed multiple of \(\sum g_i\otimes g_i\) preserves covariance positivity by Cauchy–Schwarz in the Cameron–Martin space. This proves the claimed decomposition in law, with a continuous residual having the stated derivatives by finite-rank Gaussian projection. Use a separate decomposition for each estimate of an expectation. There is no assertion of simultaneous independence.

For any \(R\ge s\) used below, oscillation of the Hessian on all balls of diameter \(O(R)\) is at most \(C A R^\alpha\) except with probability \(\exp[-c'(\log T)^4]\), simultaneously over the dyadic scales. For example, control increments on neighboring lattice pairs of scale \(R2^{-j}\) by \(C(A+j)R^\alpha 2^{-\alpha j}\). The union bound costs \(O((2^j/R)^m)\) pairs at that scale, dominated by the Gaussian tail. Sum over j and use continuity. We may also bound the global Hessian sup norm by \(C A\) on this event.

## 2. One patch costs only a power of the logarithm

Consider any subcollection of s-cubes fully in the inner ball, with \(s\le R\). Conditional on the residual, the Hessian oscillation on the ball is independent of Z because the shift there is affine. Restrict to this *local* oscillation at most \(CA R^\alpha\). The conditional expectation of the number of counted cubes in this subcollection is bounded by \(C(1+A)^{2m}\).

To check this, diagonalize the Hessian at the center y of the ball with eigenvalues \(\lambda_i\), and use its eigenbasis. Write \(l_i=1+|\lambda_i|/R^\alpha\) and \(u=R/s\). Work on shells \(j\le |Z|<j+1\) for integers \(j\ge0\). If x witnesses a counted cube, Taylor expansion around y gives
\[
 |g_i^0+\lambda_i(x-y)_i|\le C(A+j+1)R^{1+\alpha}
\]
where \(g^0\) is the residual gradient at y. In each direction the allowed length is at most \(C(A+j+1)R/l_i\), also using the ball constraint. The number of possible cubes on this shell is at most
\[
 C\prod_i[1+(A+j+1)u/l_i]
\]
by enclosing those cubes in the rotated rectangle enlarged by their diameters and using disjoint interiors. For any one cube of center z, expansion instead from x to z shows
\[
 |\partial_i f(z)|\le C A s R^\alpha l_i .
\]
Since the residual can be fixed, this constrains \(Z_i\) to an interval of length at most \(CA l_i/u\). The Gaussian density on the shell is bounded by \(C e^{-c j^2}\) times a Gaussian density with twice the covariance. Thus the probability for that cube on the shell is at most
\[
 C e^{-c j^2}\prod_i\min(1,CA l_i/u).
\]
Multiplying the two products cancels every possibly large ratio, even for an almost singular Hessian. Summation proves the patch bound.

## 3. High moments without conditioning away the shift

Let M count the cubes in a chart at one scale. Expand \(M^k\) over ordered tuples, allowing repetition. Given the first \(k-1\) cube indices, group remaining candidates according to dyadic distance R from a nearest previous center. Within a sufficiently large constant times s there are only \(O(k)\) choices. For the other shells partition the candidate cubes into at most \(Ck\) subcollections per shell, each contained in an inner ball as above with outer ball disjoint from the previous cubes. Indeed use a grid of mesh a small constant times R in each annulus, with s sufficiently small compared with R. Truncate large distance scales at a fixed chart margin and cover the remaining box by finitely many small balls. When \(k=1\) use just that finite cover.

The global good event implies the local oscillation bound on every selected patch. Inside each expectation discard the global restriction in favor of that local bound alone. The first \(k-1\) cube indicators are measurable in the residual since the added affine bump vanishes there. Section 2 therefore bounds the sum of expectations for this patch by a polylogarithm times the *unrestricted* expectation of those previous indicators. In particular no information from a previously used patch needs to be kept. The global bad event adds at most \((Cs^{-m})^k e^{-c(\log T)^4}\). For \(k\le\lceil\log T\rceil\) we get
\[
 E M^k\le C k(\log T)^{4m+1} E M^{k-1}+e^{-c'(\log T)^4}.
\]
With \(k=\lceil\log T\rceil\) Markov's inequality gives the claim, for instance with \(B_m=4m+4\), including a union bound over all scales and charts.

The conditional shift can be much smaller than the deterministic gradient variation across a patch. Counting the possible cubes before multiplying by the single-cube probability is essential. A pointwise small-ball density bound alone would lose a power of the resolution.
