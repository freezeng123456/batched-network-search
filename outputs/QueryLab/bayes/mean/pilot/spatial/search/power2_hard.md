# Hardness of choosing the last batch under squared best-visit regret

**Working brief.** Can the degree term in squared regret prevent a planar independent-set reduction? On expanding planar clouds it can be canceled exactly at first order. Replace each cubic-graph edge by an odd path with alternating covariance weights \(2/3,4/3,\dots,2/3\). Every weighted degree becomes 2. A small lateral displacement realizes those weights with a single fixed exponential kernel. The nearest unwanted pairs are far enough that their *total* weight is negligible. This yields inverse-polynomial additive hardness both after a zero reading and for the ex ante optimal policy value. The proof uses a finite benchmark and a growing domain. It leaves open the same precision on a fixed bounded domain with fixed length scale. The decisive obstruction there is that the construction needs separation of order \(\log n\).

## Statement

Let \(X\) be the centered stationary Gaussian field on \(\mathbb R^2\) with covariance \(\exp(-\|x-y\|_2)\), the unit-variance exponential Matérn. At a fixed pilot site \(x_0\) observe \(T=X_0+\xi\) with independent standard Gaussian noise. Given \(T=y\), choose exactly \(k\) of \(n\) further sites in a single batch. With \(X_i=X(x_i)\), put
\[
 H_S=\max_{i\in S\cup\{0\}}X_i,\quad M=\max_{0\le i\le n}X_i,\quad
 R_y(S)=E[(M-H_S)^2\mid T=y],\quad
 B_n=16\lceil\log_2(2n+2)\rceil .
\]
Conditioning means the everywhere continuous Gaussian posterior. The pilot counts at its true value. Further reading noise is immaterial.

**Claim.** On rational planar inputs with \(O(\log n)\) bits per coordinate, finding a subset within \(n^{-7}\) of \(\min_{|S|=k}R_0(S)/B_n\) in normalized risk is NP-hard. So is approximating that minimum to additive \(n^{-7}\), or approximating the ex ante value \(E_T[\min_{|S|=k}R_T(S)]/B_n\) to the same accuracy. The inputs have \(k/n\to 1/2\) if the number of grid units per original edge grows without bound, which can be ensured by an extra polynomial grid dilation. No such dilation is required. The pilot may be fixed at the origin by translation.

Both normalized objectives are in \([0,1]\). For the zero posterior or the unconditional field, all coordinates are centered with variance at most one, so \(E\max_i |X_i|^2\le 2\log(2n+2)+2\) by integrating the union tail bound. The squared gap is at most four times this maximum squared, pathwise. The ex ante optimum is attained by pointwise minimization with a deterministic tie rule, since the finite menu has continuous risk functions.

## 1. An independent-set instance with constant weighted degree

Start from a 2-connected cubic planar graph \(G\) and target \(K\) by [Mohar, Theorem 4.1(a)](https://www.sfu.ca/~mohar/Reprints/2001/BM01_JCT82_Mohar_ApexGraphs.pdf#page=10). Use a polynomial-time orthogonal grid drawing. [Clark, Colbourn and Johnson, Lemma 2.1 and Theorem 4.1](https://cs.du.edu/~snarayan/sada/research/docs/res/unitdisk.pdf#page=4) give the drawing ingredient and the even-subdivision idea for unit disk graphs. Alternatively take the [Didimo–Liotta–Ortali–Patrignani algorithm](https://arxiv.org/abs/2502.03309) and replace distinct vertex and bend coordinates by their ranks along each axis. Rank compression preserves incidence and disjointness of orthogonal segments and gives polynomial grid dimensions. Split the drawing at each integer point.

Orient each original edge \(e\) arbitrarily. If its grid path has \(h_e\) units, replace it by \(2m_e+1=1000h_e+1\) steps, with 1001 on the first unit and 1000 on each later unit. Denote the resulting graph by \(F\), set \(n=|V(G)|+2\sum_e m_e\) and \(k=K+\sum_e m_e\). For a set \(U\) of original vertices, the most internal vertices an independent set extending that choice can use on path \(e\) equals \(m_e\) unless both endpoints are selected, when it equals \(m_e-1\). Therefore
\[
 \alpha(F)=\sum_e m_e+\max_U\{|U|-|E(G[U])|\}=\sum_e m_e+\alpha(G).
\]
Deleting one endpoint of every remaining internal edge of \(G[U]\) proves the last equality. All dimensions are polynomial.

The essential change from unit disk hardness is to assign successive steps of each path weights
\[
 2/3,\;4/3,\;2/3,\ldots,\;4/3,\;2/3 .
\]
Write \(W\) for the symmetric zero-diagonal weight matrix, zero off the edges of \(F\). Each original vertex sees three weights \(2/3\), each internal vertex one of each kind. Thus \(W\mathbf1=2\mathbf1\) exactly, and \(\sum_{i<j}W_{ij}=n\).

## 2. Realizing the weights in the plane

Set \(D=4\log n,\ \tau=e^{-D}=n^{-4}\), and scale each grid unit to \(1000D\). The ideal step lengths are
\[
 a=D+\log(3/2),\qquad b=D-\log(4/3).
\]
Thus their covariances are exactly \((2/3)\tau,(4/3)\tau\). On the first unit take one initial axial step of length \(a\). Fill the remainder of that unit by 500 equal axial spans \(d=(1000D-a)/500\). On every later unit use 500 spans \(d=2D\). Each span carries a pair of steps of lengths \(b,a\) in this order. Since \(a+b=2D+\log(9/8)>2D\) and \(|a-b|<d\), the intermediate point can be placed at
\[
 u=(d^2+b^2-a^2)/(2d),\qquad v=\sqrt{b^2-u^2}
\]
in local axial and perpendicular coordinates from the span's start. This also keeps every grid junction exactly at its prescribed location.

For sufficiently large \(n\), each axial step is at least \(0.99D\) and each lateral deviation at most \(0.06D\). Indeed \(u/D\) and \((d-u)/D\) tend to \(0.999\) or \(1\), and \(v/D\) tends to \(\sqrt{1-0.999^2}<0.045\) or zero. On one unit, nonneighbors have axial separation at least \(1.98D\). Points on perpendicular units sharing an endpoint, both different from that endpoint, have separation at least \(\sqrt2(0.99-0.06)D>1.31D\). Opposite units give at least \(1.98D\), and disjoint grid units have axial segments at distance at least \(1000D\). A pair including the junction itself is covered by the one-unit case.

Round every site to Euclidean error at most \(n^{-4}\). Logs and square roots here require only polynomial time, for example by range reduction and series for logs and bisection for roots, with logarithmically many guard bits for polynomial-size multipliers. The radicand grows at least on the order of \(D\) since \(a+b-d\ge\log(9/8)\). Use a pilot an integer distance \(n\) to the left of the minimum rounded abscissa, with the same ordinate as a leftmost site. Then all pilot distances exceed \(4D\) for large \(n\). One may translate to set the pilot at zero. All coordinates have polynomial magnitude and \(O(\log n)\)-bit rational representations. Any fixed finite initial range can be removed by a fixed extra grid dilation.

Let \(K_X\) be the actual candidate covariance and \(b_0\) its vector of covariances with the pilot. We have
\[
 K_X=I+\tau W+E,\quad E_{ii}=0,\quad
 \max_i\sum_j |E_{ij}|=O(\tau n^{-4}+\tau^{1.30}),\qquad
 \|b_0\|_\infty\le\tau^4 .
\]
Rounding changes edge covariances by \(O(\tau n^{-4})\). Nonedges after rounding are separated by \(1.30D\) or more. All sites are separated by at least \(0.9D\). Disjoint radius-\(0.45D\) disks bound the number of sites in each annulus of radii \((1.30+j)D\) to \((2.30+j)D\) by \(O((j+3)^2)\). Summing their exponential weights over \(j\ge0\) proves the row bound. In particular, \(\sum_{i<j}|E_{ij}|=o(\tau)\), a stronger requirement than a small *individual* nonedge covariance.

## 3. The linear term under squared loss

Start with independent standard candidates, independent of \(C=X_0\sim N(y/2,1/2)\), the baseline posterior pilot. Write \(P_y(s)=\Phi(\sqrt2(s-y/2))\), \(m=n-k\), and \(r(s)=\phi(s)/\Phi(s)\). Assume \(k,m\ge2\), automatic in this reduction. The identity
\[
 (M-H_S)^2=2\int_{s<t}\mathbf1\{H_S\le s,\ \max_{i\notin S,\,i\ne0} X_i>t\}\,ds\,dt
\]
expresses the baseline risk \(R_y^*\) as the integral of \(2P_y(s)\Phi(s)^k[1-\Phi(t)^m]\). For each candidate pair, the derivative at zero covariance of its joint CDF at \((u,v)\) is \(\phi(u)\phi(v)\), by differentiating the bivariate density at independence. Gaussian density derivatives are integrable against the squared gap, so Fubini applies also to the signed derivatives. With all integrals on \(s<t\), write \(d\mu_y=2P_y(s)\Phi(s)^k\Phi(t)^m\,ds\,dt\). The three covariance coefficients, for both selected, exactly one, and neither, respectively, are
\[
 A=\int r(s)^2(\Phi(t)^{-m}-1)d\mu_y,\quad
 L=-\int r(s)r(t)d\mu_y,\quad
 J=-\int r(t)^2d\mu_y.
\]
Here and below these coefficients depend on \(y,n,k\). Since \(r\) decreases strictly, \(A>0,\ L<J<0\). Indeed \(r'(s)=-r(s)(s+r(s))<0\) follows from \(s\Phi(s)+\phi(s)=\int_{-\infty}^s(s-u)\phi(u)\,du>0\). Setting \(\omega=L-J\), \(Q=A-2L+J\) gives
\[
 \omega<0,\quad Q=A+|J|+2|\omega|,\quad
 \max(|A|,|L|,|J|)\le Q .
\]
The coefficient of pair \(i,j\) is \(J+\omega(\mathbf1_{i\in S}+\mathbf1_{j\in S})+Q\mathbf1_{i,j\in S}\). Thus for the ideal perturbation \(\tau W\) the linear correction is
\[
 \tau[nJ+2k\omega+Q\, w(S)],\qquad
 w(S)=\sum_{i<j,\ i,j\in S}W_{ij}.
\]
The degree term has become independent of the chosen set. The linear contribution of \(E\) is \(o(\tau)Q\) uniformly. The same formulas apply with the unconditional pilot CDF \(P(s)=\Phi(s)\).

For \(y=0\), uniformly for \(|y|\le1\), and for the unconditional pilot, \(Q\ge c/(n^2\log n)\). In \(|J|\) take \(z=\sqrt{2\log n}\), \(s\in[z,z+1/z]\), \(t\in[z+1/z,z+2/z]\). On this rectangle \(\Phi(z)^n\) and the pilot CDF stay bounded below by positive constants and \(r(t)\ge\phi(t)\ge c'/n\). The area is \(1/z^2\).

## 4. Uniform posterior and Taylor errors

The exact posterior mean and covariance in pilot-first order are
\[
 (y/2,y b_0/2),\qquad
 \begin{pmatrix}1/2& b_0^\top/2\\ b_0/2& K_X-b_0 b_0^\top/2\end{pmatrix}.
\]
Replacing \(b_0\) by zero in these formulas changes every risk by \(O((1+|y|)(\sqrt{\log n}+|y|)\sqrt n\,\tau^4)\). To see this, couple the two Gaussian vectors with the same standard normal vector and the positive square roots of their covariance matrices. Both covariance spectra are bounded below by \(1/4\) by the row bounds. The Frobenius distance of their square roots is bounded by the covariance Frobenius distance \(O(\sqrt n\,\tau^4)\). Indeed, with square roots \(U,V\) the identity \(U(U-V)+(U-V)V=U^2-V^2\) can be evaluated in the left eigenbasis of \(U\) and the right eigenbasis of \(V\). The gap is 2-Lipschitz in Euclidean norm and its second moment is \(O(\log n+y^2)\). Cauchy–Schwarz now gives the claim.

For the remaining covariance path \(V_t=\operatorname{diag}(1/2,I+t(\tau W+E))\), \(0\le t\le1\), set \(H=V_t^{-1/2} V'_t V_t^{-1/2}\). Its operator norm is \(O(\tau)\) by the row bounds. At a draw with standard coordinates \(Z\), the first and second derivatives of the log density at fixed argument are
\[
 \ell'=(Z^\top HZ-\operatorname{tr}H)/2,\qquad
 \ell''=\operatorname{tr}(H^2)/2-Z^\top H^2 Z.
\]
Diagonalization and the independent centered variables \(Z_i^2-1\) give \(E|\ell'|^4=O(n^2\tau^4)\) and \(E|\ell''|^2=O(n^2\tau^4)\). The density second derivative is the density times \((\ell')^2+\ell''\). The \(L^2\) norm of squared gap is \(O(\log n+y^2)\) by the Gaussian maximum tail. Hence Taylor's remainder is \(O(n\tau^2(\log n+y^2))\), uniformly over batches. Differentiation is justified at each finite \(n\) by the uniformly nonsingular Gaussian density and polynomial growth of the loss.

## 5. Decoding the optimizer and the value

Let \(D_y^*=R_y^*+\tau(nJ+2k\omega)\) and \(w_*=\min_{|S|=k}w(S)\). For some deterministic \(\eta_n=o(1)\) and absolute \(C\), the preceding bounds give
\[
 \left|R_y(S)-D_y^*-\tau Q_y w(S)\right|
 \le \eta_n\tau Q_y+C n\tau^2(\log n+y^2).
\]
At zero the last term divided by \(\tau Q_0\) is \(O(n^{-1}\log^2 n)=o(1)\). The error is uniform over all subsets. In a yes instance \(w_*=0\), while in a no instance \(w_*\ge2/3\). Thus the gap in unnormalized risk is at least a constant times \(n^{-6}/\log n\) for large \(n\). A normalized \(n^{-7}\)-accurate search procedure must return an independent set in every yes instance, recognizable directly from \(F\).

For ex ante value, minimize the same two-sided estimate pointwise in \(y\). The coefficient \(Q_y\) is positive everywhere, so the middle expression always uses the same \(w_*\). Integrating the bounds uses \(E T^2=2\) and \(E P_T(s)=\Phi(s)\). The integrated center and coefficient are therefore exactly the baseline formulas with the unconditional pilot, by Tonelli applied separately to each signed term of fixed sign. Their errors again total \(o(\tau E Q_T)\). This handles arbitrary response-dependent batch choices and avoids drawing an ex ante conclusion from a single zero-probability reading.

For either value problem put \(D^*,Q\) equal to the relevant baseline center and coefficient. Use the threshold \((D^*+\tau Q/3)/B_n\). It is separated from the two cases by \(\Omega(n^{-6}/\log^2 n)\) after normalization. A rational approximation with error \(o(n^{-7})\) is computable deterministically in polynomial time. Here are explicit details.

* For the baseline and each derivative, restrict the two-threshold integral to \([-n,n]^2\). The omitted portion in absolute value is bounded by \(E[(M-H_S)^2(1+|X_iX_j|)\mathbf1\{\max_l|X_l|>n\}]\) at independence, using the independent-pair density score \(X_i X_j\). This is exponentially small by Cauchy–Schwarz, the Gaussian tail and moment bounds.
* Cancel all inverse CDF factors algebraically. For example \(A\) has integrand \(2P(s)\phi(s)^2\Phi(s)^{k-2}(1-\Phi(t)^m)\). Every integrand and its first partial derivatives on the box are bounded by \(O(n)\). Midpoint integration on a triangular mesh of size \(n^{-16}\) therefore has error \(O(n^{-13})\). Computing \(\Phi,\phi\) to absolute error \(O(n^{-20})\) at mesh points suffices. One elementary polynomial-time method integrates the Taylor polynomial of \(\exp(-x^2/2)\) from zero, with degree \(O(n^2+\log n)\) in \(x^2\) and a sufficiently large constant. The factorial remainder is uniformly small on the box including arguments \(\sqrt2 s\). Rational arithmetic with polynomial guard bits accommodates the intermediate terms. This complexity bound is deliberately loose. No general multivariate Gaussian integration oracle is used.

Consequently an additive scheme with running time polynomial in input size and reciprocal accuracy would imply \(\mathrm P=\mathrm{NP}\). This is a fine-precision result. It gives no constant-error obstruction or performance comparison between heuristics.

## 6. Other fixed stationary kernels

All three conclusions hold for every fixed rational \(\nu>0\) with unit-variance Matérn \(f(r)=2^{1-\nu}r^\nu K_\nu(r)/\Gamma(\nu)\), and for \(f(r)=e^{-r^2}\). Each kernel stays fixed throughout its reduction. In §2 take \(\tau=n^{-4}\) and set
\[
 D=f^{-1}(\tau),\qquad a=f^{-1}(2\tau/3),\qquad b=f^{-1}(4\tau/3).
\]
For the Matérn family see [Rasmussen and Williams, (4.14)](https://gaussianprocess.org/gpml/chapters/RW4.pdf#page=6). The [large-argument expansions of \(K_\nu,K'_\nu\)](https://dlmf.nist.gov/10.40#E2) give \(f(r)\sim c_\nu r^{\nu-1/2}e^{-r}\) and \((\log f)'(r)\to-1\). Thus \(D\sim4\log n\), \(a-D\to\log(3/2)\), \(b-D\to-\log(4/3)\), and \(a+b-2D\to\log(9/8)>0\). All geometric limits still hold. The annulus sum is \(O_\nu(\tau^{1.30}(1+\log n)^{c})\) for some fixed \(c\), by factoring out \(e^{-1.30D}\) and summing the polynomial in \(j\) against \(e^{-jD}\). This gives the required \(o(\tau)\) after summing over all sites. Rounding costs \(O(\tau n^{-4})\) per edge by the log derivative. The pilot is at least distance \(n\) away.

For precision, solve for the three radii on \([3\log n,5\log n]\) by bisection for sufficiently large \(n\). If an approximate function value overlaps the target, stop once its absolute uncertainty is \(o(\tau n^{-A})\) for the desired radius tolerance \(n^{-A}\). The log derivative is bounded away from zero there. Any fixed polynomial accuracy is available in deterministic polynomial time. In the [integral representation of \(K_\nu\)](https://dlmf.nist.gov/10.32#E9) truncate \(\int_0^\infty e^{-r\cosh u}\cosh(\nu u)\,du\) at \(\log n\). The tail is exponentially small from \(\cosh u\ge e^u/2\). For \(\nu=p/q\) with positive integers \(p,q\), use \(\Gamma(\nu)=q\int_0^\infty u^{p-1}e^{-u^q}\,du\) truncated at \(n\). On each truncated interval the integrands and first derivatives are polynomially bounded, so polynomial meshes suffice. The exponential arguments have polynomial magnitude and rational powers use fixed-degree roots. As in §5, polynomial-time Taylor evaluation with guard bits and bisection suffice. The final coordinates are rounded to \(O(\log n)\) bits.

For the squared exponential \(D=2\sqrt{\log n}\), \(a=\sqrt{D^2+\log(3/2)}\) and \(b=\sqrt{D^2-\log(4/3)}\). Here \(a+b-2D\sim\log(9/8)/(2D)>0\), so the perpendicular displacement still exists and the smallest squared displacement stays bounded away from zero. The annulus sum is \(O(\tau^{1.30^2})\), and rounding costs \(O(D\tau n^{-4})\) per edge. Both estimates suffice.

## 7. Other powers and relation to prior results

For every fixed real \(p>1\), the same **search** reduction for the unnormalized loss \(E[(M-H_S)^p\mid T=0]\) works at additive \(n^{-7}\). Replace the factor 2 in the two-threshold formulas by \(p(p-1)(t-s)^{p-2}\), which is locally integrable at the diagonal. All signs persist. In the lower-bound rectangle shrink the \(s\) and \(t\) intervals to their outer halves, giving \(Q\gtrsim_p n^{-2}(\log n)^{-p/2}\). The Taylor error is \(O_p(n\tau^2(\log n)^{p/2})\). The coupling bound follows from \(|u^p-v^p|\le p|u-v|(u+v)^{p-1}\) for \(u,v\ge0\). For \(p=1\), the benchmark expectation is batch-independent, and the only batch-dependent derivative comes from \(-E H_S\), with coefficient \(\int P_0(s)\Phi(s)^{k-2}\phi(s)^2\,ds\) on selected pairs. The same interval bound gives \(\gtrsim n^{-2}(\log n)^{-1/2}\). Normalizing by a fixed multiple of \((1+\log n)^{p/2}\) also preserves \(n^{-7}\) hardness.

[Kim, Sanz-Alonso and Yang, §2.1, equation (2.3)](https://arxiv.org/pdf/2210.10962#page=4) use the true best-visited gap on a cloud. This result studies the computational cost of optimizing its squared posterior expectation on worst-case planar inputs. Their random manifold assumptions and algorithmic regret bounds are separate. [Wilson, Hutter and Deisenroth](https://arxiv.org/abs/1805.10196) analyze greedy maximization of submodular batch acquisition functions. The gain \(R_y(\varnothing)-R_y(S)\) here is itself monotone submodular since pathwise it is a maximum of singleton gains, so constant-factor gain approximation is compatible with the hardness result.

[Mehta et al., §2](https://arxiv.org/pdf/2012.07935#page=3) treat independent order-statistic selection. [Bergman et al., Theorem 1](https://arxiv.org/pdf/2112.07002#page=4) optimize the expected maximum of two binary linear forms of a Gaussian vector, with the coefficients as decision variables. [Mahalanabis and Štefankovič](https://arxiv.org/abs/1209.5991) prove Gaussian-field subset selection hardness for total squared prediction error. These results concern other decision classes or losses. The comparisons establish scope only.
