# Small gradients on a deterministic lattice

Let \(f\) be the centered real Gaussian field on the unit flat torus with covariance \((I+\Delta)^{-(\nu+d/2)}\), \(\Delta\ge0\), \(2<\nu<3\). Write \(g=\nabla f,\ H=D^2f,\ \alpha=\nu-2\). On a translate of the full dyadic lattice of spacing \(h\), let the vector estimates \(Y_z\) form a jointly Gaussian family and satisfy
\[
   \|Y_z-g(z)\|_{L^2}\le B\tau,\qquad
   N=\sum_z 1_{\{|Y_z|\le\tau\}},\qquad a=(\tau/h)^d.
\]
The family may have biases and dependent errors. For \(1\le p<2\),
\[
   \mathbb E N^p\le \frac{C}{2-p}(a+a^p).
   \tag{1}
\]
Here \(C\) depends only on \(d,\nu,B\). In particular \(h\le\tau\) gives the desired \(C_p a^p\), also valid for \(0<p<1\) by Jensen. For \(h\le\tau\) and sufficiently small \(\tau>0\),
\[
   \mathbb E N^2\asymp a^2\bigl(1+\log(1/\tau)\bigr).
   \tag{2}
\]
Both conclusions apply to exact gradients. The estimates need only be jointly Gaussian among themselves. Replace the finite collection \((Y,g,H)\) on the lattice by a jointly Gaussian vector of the same mean and covariance. This preserves the law of the entire estimate vector, all second moments of differences and the Gaussian jet law. No joint assertion about the original non-Gaussian coupling is needed for (1) or (2).

## Uniform covariances

Given distinct sites \(z,y\), let \(rv\) be a shortest periodic displacement from \(z\) to \(y\), where \(|v|=1\). For the exact pair
\[
   U_0=(g(z),(g(y)-g(z))/r)
\]
the covariance eigenvalues are bounded above and away from zero uniformly. Indeed, the Fourier series for each Hessian entry gives
\[
 \mathbb E\|H(z+t)-H(z)\|^2
 \le C\sum_{k\ne0}|k|^{-d-2\alpha}\min(1,|k|^2 |t|^2)
 \le C |t|^{2\alpha}.
\]
Split the sum at \(1/|t|\), using \(0<\alpha<1\). Integrating along the segment gives
\[
 \big\|(g(y)-g(z))/r-H(z)v\big\|_{L^2}\le Cr^\alpha.
\]
The single-site jet \((g(z),H(z))\) with distinct Hessian entries and the two gradients at distinct sites each have positive definite covariance. A variance-zero linear functional of those jets would vanish on every Fourier mode by positivity of every spectral weight, hence on every smooth periodic function. Smooth localized polynomials realize the jets freely. The map \(H\mapsto Hv\) is onto for symmetric matrices. Thus the small-\(r\) limit \((g(z),H(z)v)\) is uniformly nondegenerate by compactness of directions, and compactness off the diagonal covers the other pairs.

Fix a large constant \(A\) and a small \(\tau_0>0\), depending only on the displayed parameters. For \(\tau\le\tau_0\) and \(r\ge A\tau\), the two vectors
\[
  U=(Y_z,(Y_y-Y_z)/r),\qquad (Y_z,H(z))
\]
also have covariance eigenvalues in a fixed compact subinterval of \((0,\infty)\) and bounded means. Indeed the \(L^2\) perturbations are \(O_B(\tau+\tau/r)\) and \(O_B(\tau)\). Apply the triangle inequality for standard deviations of unit linear forms. The one-site statement needs no second site. Set \(E_z=\{|Y_z|\le\tau\}\). Gaussian densities on bounded sets now give
\[
   \mathbb P(E_z)\asymp\tau^d,\qquad
   \mathbb P(E_z\cap E_y)\asymp \tau^{2d}r^{-d}\quad(r\ge A\tau).
   \tag{3}
\]
For the second relation the region in \(U\) coordinates has exactly the product-ball volume times \(r^{-d}\), and is bounded since \(2\tau/r\le 2/A\).

## Two bounds on one shell

Fix \(z\) and write \(\mathbb E_z,\mathbb P_z\) for conditioning on \(E_z\) alone. For \(s\ge A\tau\) put \(X_s=\sum_{s\le r<2s}1_{E_y}\) and \(\epsilon=\tau/s+s^\alpha\). By (3) and at most \(C(s/h)^d\) sites in a nonempty shell,
\[
 \mathbb E_z X_s\le Ca.
\]
Let \(D=\{\sigma_{\min}(H(z))\le 4\sqrt\epsilon\}\). Then
\[
 \mathbb P_z(D)\le C\sqrt\epsilon,\qquad
 \mathbb E_z[X_s 1_{D^c}]\le Ca\epsilon .
 \tag{4}
\]
For the first inequality write \(H(z)=uI+H_0\) with traceless \(H_0\). Conditional on \(Y_z,H_0\), the Gaussian \(u\) has variance bounded below by uniform nondegeneracy of the jet. For fixed \(H_0\), the event lies in a union of \(d\) intervals of length \(8\sqrt\epsilon\) for \(u\).

For the second inequality fix a site in the shell and put \(R=(Y_y-Y_z)/r-H(z)v\). Its \(L^2\) norm is at most \(C\epsilon\) by the increment estimate and the error bound. For bounded \(U\), Gaussian regression gives
\[
 \mathbb E[|R|^2\mid U]\le C\epsilon^2.
\]
In detail, the cross-covariance is \(O(\epsilon)\), the inverse covariance of \(U\) is bounded, and conditioning can only reduce the residual covariance. On \(E_z\cap E_y\), \(U\) is bounded and \(|(Y_y-Y_z)/r|\le 2\tau/s\le 2\sqrt\epsilon\). Thus \(D^c\) forces \(|R|>2\sqrt\epsilon\) there. Markov gives \(\mathbb P(D^c\mid E_z\cap E_y)\le C\epsilon\). Multiply by \(\mathbb P_z(E_y)\) and sum. This argument avoids a union bound over the lattice and requires no spatial regularity of the estimates.

## Summation and the endpoint

For \(1<p<2\) let \(q=p-1\). Hölder on \(D\) and Jensen on its complement give
\[
 \mathbb E_z X_s^q
 \le (\mathbb E_z X_s)^q \mathbb P_z(D)^{1-q}
     +(\mathbb E_z[X_s 1_{D^c}])^q
 \le C a^q(\epsilon^{(1-q)/2}+\epsilon^q).
\]
Sum over \(s=2^j A\tau\) up to the torus diameter. For \(0<b\le1\), \(\sum_s(\tau/s+s^\alpha)^b\le C/b\) by two geometric series. The central ball \(r<A\tau\) contains at most \(C(1+a)\) sites deterministically. By subadditivity and \(N^p=\sum_z1_{E_z}N^q\),
\[
  \mathbb E N^p\le Ca\left[(1+a)^q+
              a^q\left(\frac1q+\frac1{1-q}\right)\right].
\]
This proves (1) for \(3/2\le p<2\). For \(1\le p<3/2\), interpolate moments at 1 and \(3/2\) using \(\mathbb E N\le Ca\) from (3). For \(\tau>\tau_0\) simply use \(N\le h^{-d}\le \tau_0^{-d}a\).

For \(p=2,\ h\le\tau\), the central ball and the conditional first-moment bound per shell immediately give the upper bound in (2). For the lower bound enlarge \(A\) so each shell with \(A\tau\le s\le 1/8\) contains at least \(c(s/h)^d\) sites, by fitting a fixed relative box in the annulus. Each contributes at least \(ca\) to \(\mathbb E_z N\) by (3). Summing disjoint dyadic shells and then summing over \(z\) proves (2). In particular a uniform second-moment assertion fails even with perfect observations.

The upper bound also holds for any subset of this lattice, including a data-dependent subset if its tests use the same globally coupled Gaussian array. Arbitrary adaptive refitting requires its own justification. Covariance alone without a Gaussian field assumption does not suffice, as multiplying the centered field by an independent scalar taking \(0,\sqrt 2\) equiprobably preserves its covariance and makes every site stationary half the time.
