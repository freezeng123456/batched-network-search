# Independent check of the two mean bounds

I found no counterexample or missing hypothesis for \(B=0\) in either submission. The endpoint \(s=1/(a+1/m)\) remains open by these arguments. Throughout, \(s\) is the desired loss moment and \(p\) is an auxiliary occupation moment.

## The apparent logarithm

Let \(V_u=u^{-m}|\{|\nabla f|\le u\}|\). A second-moment calculation really does incur a logarithm. For \(u\le d\le d_0\), the density of the gradient and the gradient difference divided by \(d\) is bounded above and below on fixed compact balls uniformly in the direction. The limiting covariance is nonsingular by jet prescription and compactness. Integrating the two-gradient small-ball probability of order \(u^{2m}d^{-m}\) yields a contribution of order \(\log(d_0/u)\) to \(\mathbb E V_u^2\).

Fern avoids this endpoint. Given a gradient of size at most \(u\) at the center, a normalized shell contribution \(X_D\) has bounded first moment and can be positive only if the least Hessian singular value is at most \(2u/D+C L D^\beta\). The scalar identity component of the Hessian has bounded conditional density even given the traceless part and the gradient. Splitting at \(L=D^{-\beta/2}\) gives
\[
 \mathbb E[X_D^{p-1}\mid \nabla f(x)=z]
 \le C (u/D+D^{\beta/2})^{2-p}.
\]
Both terms are geometrically summable for every fixed \(1<p<2\). Reed's alternative truncation also works. On \(|\det H|\ge z^{-1}\) and \(\|H\|\le z\), the least singular value is at least \(z^{-m}\). The near-pair bound therefore costs at most \(C z^{1-v}\) for \(p-1<v<1\), since the gradient and Hessian are independent at one point. Dividing by \(z^2\) and adding the omitted first-moment tail gives an integrable bound against \(z^{p-1}\,dz\).

## Conditioning and cost

Preassigning independent noises to every possible dyadic stencil is legitimate. Both rules select tests before revealing their noises. Only the final sampling proposals require independence after conditioning on all stencil data and the field. Conditional approximation bounds apply at deterministic points before selection. In Reed, the indicator that a cube contains the maximum implies \(|\nabla f(c)|\le C h M\). Integrating the conditional error moment times this indicator costs \(O(h^m)\) by the displayed conditional bound with \(n>m\). This cancels the cube count. The extra logarithms in coarse tests cost \(o(T)\) deterministically, including the rejected children, since \(h_J^{2\nu-4}\log^2 T\to0\). Fern caps each level before testing, and the grid and both geometric allocations fit the budget. Rejection proposals use no observations.

## Strict slack and a common range

Fix \(1<s<1/(a+1/m)\) and \(2s(a+1/m)<p<2\). Write \(w=2s/m\). Reed's first summation exponent is exactly \(-2\nu[p-2s(a+1/m)]\). The large-distance remainder \(O(T^{-p}\log T)\) is smaller than \(r^{2s}\). Products with Hessian or local error factors use occupation moments strictly between \(p\) and \(2\).

Fern can attain this same range. On \(I=J+1\), replace Cauchy–Schwarz by
\[
 \mathbb E[M^s{\bf1}_{I=J+1}]
 \le \|M\|_{s k}^s\,\Pr(I=J+1)^{1-1/k}.
\]
As \(b,\epsilon\downarrow0\) and \(k\to\infty\), the three normalized exponents tend to
\[
 2s(\nu-1)-2\nu(p-w),\qquad
 2s(\nu-1)-2\nu p,\qquad
 2s(\nu-1)-2\nu p.
\]
All are strictly negative. Choose finite \(k\) and fixed positive \(b,\epsilon\) by continuity. This improvement is optional for Fern's original existential result. Divergence of the occupation second moment alone does not establish a lower bound on the loss at the endpoint.
