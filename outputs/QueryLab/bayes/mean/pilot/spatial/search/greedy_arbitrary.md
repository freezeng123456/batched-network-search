# A greedy exchange trap for a planar stationary Matérn field

## Claim and scope

Fix a power of two \(k\ge4\), a stationary isotropic centered unit-variance Gaussian field in the plane with Matérn correlation \(\rho\) of fixed smoothness \(\nu>0\) and inverse scale \(\lambda>0\), and constants \(\delta,\varepsilon>0\). Let \(I=\mathbb Z/(2k)\) and set
\[
 X=\{i=0\pmod4\},\qquad Y=\{i=2\pmod4\},\qquad
 A=X\cup Y,\qquad B=I\setminus A .
\]
Thus \(X\) is the distinguished even class \(A^*\). Site \(i\) is at
\[
 (R-b_i)(\cos(\pi i/k),\sin(\pi i/k)),\qquad
 b_X=\delta+\varepsilon,\quad b_Y=\delta,\quad b_B=0.
\]
Write \(Z_i\) for its field value. The pilot at \(-6R e_1\) has true field value \(P\) and observed reading \(T=P+\xi\), with independent \(\xi\sim N(0,\tau^2)\), \(0<\tau<\infty\). The pilot is scored using its true value. Conditional on \(T=t\), optimize over batches, with no further observations during construction. For \(S\subset I\), define
\[
 W_S=\max(P,\max_{i\in S} Z_i),\qquad
 L_p(S)=\mathbb E[(W_I-W_S)^p\mid T=t].
\]

There are \(t_0>0\) and \(R_0<\infty\) such that for every \(|t|\le t_0\), \(R\ge R_0\), and \(p\in\{1,2\}\), greedy additions minimizing the exact loss at the next cardinality reach \(A\) after \(k\) steps, under every tie rule. For every other \(k\)-set \(M\ne A,B\),
\[
 L_p(B)<L_p(A)<L_p(M).
\]
Consequently \(B\) is uniquely optimal and \(A\) permits no strict improvement replacing fewer than \(k\) sites. This holds on a positive-probability reading event, and persists under sufficiently small absolute perturbations of all locations. Smallness of \(\varepsilon\) is unnecessary. All asymptotics fix \(k\) first.

## Geometry and Gaussian expansions

Let \(D_l=2\sin(\pi l/(2k))\) for cyclic index distance \(1\le l\le k\), and \(a_l=\rho(D_l R)\). Write \(c_{ij}\) for site correlations and \(h_i\) for correlations with the pilot. For a pair at distance \(l\) in the index cycle,
\[
 d_{ij}=D_l R-\tfrac12D_l(b_i+b_j)+O(R^{-1}),\qquad
 c_{ij}=a_l\big[\exp(\lambda D_l(b_i+b_j)/2)+o(1)\big].
\]
Indeed the squared distance is \((b_i-b_j)^2+D_l^2(R-b_i)(R-b_j)\). The Matérn tail is \(C d^{\nu-1/2}\exp(-\lambda d)(1+o(1))\) with \(C>0\). This follows directly from the representation proportional to \(z^\nu\int_0^\infty e^{-z\cosh u}\cosh(\nu u)\,du\), \(z=\lambda d\). After factoring out \(e^{-z}/\sqrt z\) from the integral and scaling \(u=s/\sqrt z\), the limiting integrand is \(e^{-s^2/2}\), dominated for \(z\ge1\) by \(e^{-s^2/2}\cosh(\nu s)\).

In particular \(a_{l+1}=o(a_l)\), \(a_1^2=o(a_2)\) since \(D_2=2D_1\cos(\pi/(2k))<2D_1\), and \(\max_i|h_i|=o(a_k)\) since every pilot distance is at least \(5R\). Define
\[
 E(S)=\sum_{\{i,j\}\subset S}c_{ij},\qquad d_i=\sum_{j\ne i}c_{ij},
 \qquad u=e^{\lambda D_1(\delta+\varepsilon)/2},\quad v=e^{\lambda D_1\delta/2}.
\]
Here \(E(S)\) counts unordered pairs once. Nearest edges have weights \((u+o(1))a_1\) or \((v+o(1))a_1\), with \(u>v>0\). Thus
\[
 d_i/a_1=
 \begin{cases}
 2u+o(1)&i\in X,\\
 2v+o(1)&i\in Y,\\
 u+v+o(1)&i\in B .
 \end{cases}
\]
Both \(A\) and \(B\) contain \(k\) unordered pairs at cyclic distance two, and every such pair in \(A\) joins \(X\) to \(Y\). Hence
\[
 E(A)-E(B)=k\big(e^{\lambda D_2(\delta+\varepsilon/2)}-1+o(1)\big)a_2>0.
\]
Every mixed \(k\)-set and its complement contain adjacent pairs, since cyclic gaps summing to \(2k\) and all at least two would have to equal two. Thus both mixed internal sums are of order \(a_1\), whereas both alternating sums are of order \(a_2\).

For the analytic justification, condition first on the reading. The pilot then has mean \(m=t/(1+\tau^2)\), variance \(s^2=\tau^2/(1+\tau^2)\), and cdf \(G\). Conditional on \(P\), the candidate vector has mean \(hP\) and covariance \(C-hh^\top\), where \(C\) has diagonal one and off-diagonals \(c_{ij}\). Taylor expansions about \((C,h)=(\mathrm{Id},0)\) are uniform for bounded \(t\). In a small neighborhood covariance eigenvalues stay bounded above and away from zero. Differentiating densities up to second order gives integrable polynomial times Gaussian bounds even after multiplying by the losses or maxima. This also works for a deterministic pilot by fixing \(P=t\). At independence the derivative in a single pair correlation has density score \(Z_i Z_j\). Terms involving pilot correlations may be discarded with error \(O(\|h\|_\infty)\). The joint first-order expansion then has total error \(O(a_1^2+\|h\|_\infty)=o(a_2)\). Write \(\phi,\Phi\) for the standard normal density and cdf.

## Linear loss

Minimizing \(L_1(S)\) is maximizing \(\mathbb E[W_S\mid T=t]\). The first gain is the expectation of the positive part of a Gaussian with mean \((h_i-1)m\) and variance
\[
 1+s^2-2s^2 h_i-(1-s^2)h_i^2.
\]
Its derivative in \(h_i\) at zero is
\[
 m\Phi(-m/\sqrt{1+s^2})-
 \frac{s^2}{\sqrt{1+s^2}}\phi(m/\sqrt{1+s^2}).
\]
This is strictly negative at zero reading, uniformly negative on a sufficiently small closed reading interval and for all sufficiently small \(h_i\). The farthest site from the pilot is uniquely index zero for large \(R\), since its leading distance is \(7R\) and all competitors have strictly smaller leading coefficients. The Matérn tail separates these distances, so the first pick is zero.

At independence a selected pair contributes derivative
\[
 C_j=\int_{\mathbb R}G(w)\phi(w)^2\Phi(w)^{j-2}\,dw>0
\]
to linear loss at cardinality \(j\ge2\), omitting its set-independent global term. Indeed the derivative of the cdf of \(W_S\) in that correlation is the integrand, using \(\int_{-\infty}^w z\phi(z)dz=-\phi(w)\). The derivative of the expected maximum has the opposite sign.

For the sequential argument, **hold the old selected correlations fixed**. A global second-order bound could obscure the tiny correlations for distant insertions. Give the new variable zero correlations with the old variables and pilot as a common baseline, then integrate the row derivatives along the segment to its actual row. With \(S\) the old set and \(j=|S|+1\), the candidate-dependent loss above that baseline is
\[
 (C_j+o(1))\sum_{i\in S} c_{ix}+O(|h_x|).
\]
All row derivatives have the claimed limits by continuity at independence, uniformly over the finite choices and reading interval. Positivity of the correlations allows the common relative error. The pilot term is negligible even at the diameter scale. The sum has order \(a_l\) where \(l\) is the nearest cyclic distance from \(x\) to \(S\). Greedy therefore maximizes that nearest cyclic distance.

Starting at zero, the sole gap has length \(2k\). A longest gap of power-of-two length has a unique midpoint attaining half the gap length. Splitting it produces two half-length gaps. While fewer than \(k\) sites have been selected there is always a gap of length at least four, and shorter gaps cannot attain its midpoint distance. Every chosen midpoint is even, for any order among tied longest gaps. The final set is \(A\).

At size \(k\) the joint expansion gives \(L_1(S)=\mathrm{const}+C_k E(S)+o(a_2)\). The geometric comparisons give both strict inequalities.

## Squared loss

Put \(j=|S|\in[1,k]\), \(U=I\setminus S\), \(n=2k-j\), and \(V=\max_{i\in U} Z_i\). The identity
\[
 L_2(S)=2\int_{w<z}\Pr(W_S\le w,\ V>z\mid T=t)\,dw\,dz
\]
is the area formula for \((V-W_S)_+^2\). The same identity with the Gaussian density score inserted differentiates it at independence. Absolute integrability follows from the score times the squared loss. Let \(H=2G(w)\Phi(w)^j\Phi(z)^n\) and \(q(x)=\phi(x)/\Phi(x)\). Integrals below are over \(w<z\), with measure \(dw\,dz\). The three pair derivatives are
\[
 \begin{aligned}
 D_{SS}&=2\int G(w)\phi(w)^2\Phi(w)^{j-2}(1-\Phi(z)^n)>0,\\
 D_{SU}&=-\int H q(w) q(z),\\
 D_{UU}&=-\int H q(z)^2.
 \end{aligned}
\]
Set \(D_{SS}=0\) when \(j=1\), since no such pair occurs. The formulas follow by subtracting the joint lower-tail probability from the selected lower-tail probability. The inverse Mills ratio \(q\) decreases strictly, since \(q'=-q(x)(x+q(x))\) and \(x\Phi(x)+\phi(x)=\int_{-\infty}^x(x-y)\phi(y)dy>0\). Hence \(D_{SU}<D_{UU}<0\). Define
\[
 \omega=D_{SU}-D_{UU}<0,\qquad Q=D_{SS}-2D_{SU}+D_{UU}.
\]
The key strict margin is \(Q+2\omega=D_{SS}-D_{UU}>0\), so \(Q>2|\omega|\). These signs hold uniformly on the compact reading interval at every needed cardinality.

Collecting the three types of edges gives, up to a common term at size \(j\),
\[
 L_2(S)=\mathrm{const}_j+\omega\sum_{i\in S}d_i+Q E(S)+o(a_2).
\]
For a candidate \(x\) added to the old set \(S_0\), the varying first-order term is \(\omega d_x+Q\sum_{i\in S_0}c_{ix}\), with coefficients at **new** size \(j\). Until \(X\) is exhausted, every remaining member of \(X\) has strictly highest leading degree and no adjacent selected neighbor. The degree advantage has order \(a_1\), and the internal-edge cost for such a member is only \(O(a_2)\). Thus all of \(X\) is selected first.

Once \(X\) is selected and \(S_0\subseteq A\), each odd candidate has an edge to \(X\) of weight \((u+o(1))a_1\). Each remaining \(Y\) candidate has only \(O(a_2)\) internal-edge cost. The odd candidate's excess loss over that of a \(Y\) candidate is at least
\[
 [Q u-|\omega|(u-v)+o(1)]a_1>0.
\]
This forces completion of \(A\), regardless of ties within classes.

For fixed cardinality, the exact identity \(\sum_{i\in S}d_i=E(I)+E(S)-E(U)\) yields
\[
 L_2(S)=\mathrm{const}'_j+(Q+\omega)E(S)-\omega E(U)+o(a_2).
\]
Both displayed internal sums have strictly positive coefficients. Every mixed \(k\)-set therefore loses to \(A\) by order \(a_1\), while
\[
 L_2(A)-L_2(B)=(D_{SS}-D_{UU})(E(A)-E(B))+o(a_2)>0.
\]
The cancellation of cross edges is exact in the linear term, including subleading changes to their distances. Merely matching their leading asymptotics would be insufficient at scale \(a_2\).

## Stability, noise, and limitations

Moving each point by at most \(\eta\) changes each distance by at most \(2\eta\). The scaled edge weights change by factors in \([e^{-2\lambda\eta},e^{2\lambda\eta}]\) up to uniform \(o(1)\). All strict leading margins persist for a sufficiently small fixed \(\eta>0\), by compactness in the reading and finiteness of the comparisons. Angular scales in the linear greedy proof stay separated. In particular symmetry-breaking perturbations need no tie convention. This assertion concerns absolute displacements, without a uniform claim for fixed angular offsets as \(R\) grows.

For a noiseless pilot the squared proof still holds. For linear loss at exactly \(t=0\) the gain is \(\phi(0)\sqrt{1-h_i^2}\), strictly decreasing for \(h_i>0\). For \(t\le0\) near zero the gain also decreases. At fixed \(t>0\), for sufficiently large \(R\) it increases, picking the nearest pilot site \(k\), also even. There is a genuine failure of uniformity on a two-sided noiseless interval. For any odd site with correlation \(h_*\), take \(t=2\phi(0)h_*\). The derivative of the gain in \(h\) at this reading is
\[
 t\Phi\!\left(\frac{(h-1)t}{\sqrt{1-h^2}}\right)
 -\frac{h}{\sqrt{1-h^2}}\phi\!\left(\frac{(h-1)t}{\sqrt{1-h^2}}\right)
 =\phi(0)(h_*-h)+o(h_*+h).
\]
After integration from zero the gain change at \(h_*\) is \((\phi(0)/2+o(1))h_*^2\). Every even site's correlation is either \(o(h_*)\) or asymptotically much larger, because pilot distances have distinct leading coefficients across parities. Even sites thus give smaller gains, forcing an odd start and ultimately \(B\). Positive fixed noise avoids this issue.

The construction gives a strict local obstruction for arbitrarily large exchange radii by choosing a larger power of two. The suboptimality gap is of order \(a_2\) and tends to zero. It gives no uniform lower bound on the relative loss of greedy search. The argument makes no assertion for adaptive reobservation during selection.

## Extension to every batch size and every fixed real power at least one

The same strict obstruction is available at **each** integer \(k\ge2\) for every fixed \(1\le p<\infty\). The geometry below is common to the powers, with thresholds allowed to depend on \(p\). For any prescribed finite list of powers, the reading interval and radius threshold can be shared.

For \(p>1\), multiply the triangular probability integral in the squared proof by replacing the constant density 2 with
\[
 p(p-1)(z-w)^{p-2}.
\]
Indeed integrating this on \(W_S\le w<z<V\) gives \((V-W_S)_+^p\). The integrable diagonal singularity for \(1<p<2\) presents no problem since inserting an absolute Gaussian score gives a finite moment. Every derivative integral has the same positive weight change and the same strict signs. Thus \(Q>2|\omega|\) and the entire argument for squared loss carries over at each fixed \(p>1\). For \(k=2\) the regular geometry above works with one diametrical pair per alternating set in place of the factor \(k\) in the formula for \(E(A)-E(B)\).

For \(k\) strictly between two powers of two, set \(n=2^{\lfloor\log_2 k\rfloor}\), \(m=k-n\), so \(1\le m<n\). Arrange \(n\) base sites around the circle, starting at angle zero. Choose any \(m\) of the \(n\) base arcs to split. Set \(\gamma=1/(4n)\) and put
\[
 \ell=\frac{2\pi}{2m+(2-\gamma)(n-m)}.
\]
Give split arcs length \(2\ell\) in angle, and the other arcs length \((2-\gamma)\ell\). Add one center site to bisect each split arc. The base and center sites form \(A\), with \(k\) elements. Insert one site of \(B\) at the midpoint of each resulting gap. Assign every center inward shift \(b_c=\delta+\varepsilon\), every base site a distinct shift \(b_i\in(\delta,\delta+\varepsilon)\), and odd sites shift zero. The pilot remains at \(-6R e_1\).

**Scale separation and final comparison.** The short and long adjacent angles are \(\alpha=\ell/2\) and \(\beta=(1-\gamma/2)\ell\). For small \(0<\gamma<1\), \(\alpha<\beta<2\alpha=\ell<\pi\). With \(D(x)=2\sin(x/2)\), use the scales
\[
 a=\rho(RD(\alpha)),\qquad b=\rho(RD(\beta)),\qquad c=\rho(RD(2\alpha)).
\]
Then \(c=o(b)\), \(b=o(a)\), and \(a^2=o(c)\). Every nonadjacent pair has shortest angular separation at least \(2\alpha\). The joint expansion error is \(o(c)\). There are exactly \(2m\) pairs in \(A\) at angle \(2\alpha\), each with weight strictly above \(c\) by a fixed leading factor because of its shifts. Such pairs in \(B\) occur once per split center and once per base site incident to two split arcs. Since at least one arc is unsplit there are at most \(2m-1\) such pairs, each of weight \(c\). All remaining internal pairs have weight \(o(c)\). This gives \(E(A)-E(B)=\Theta(c)>0\). Every mixed set and its complement have an adjacent edge of weight at least a fixed positive multiple of \(b\). The same final strict comparisons follow for all the powers.

**Linear greedy.** The first site is the base site at zero. At \(\gamma=0\) the base sites are a regular dyadic grid. Starting with zero, as long as a base site remains, every farthest angular insertion is a midpoint of a longest gap and is a base site. Measure lengths in units of \(\ell\) before normalizing the circumference to \(2\pi\). At \(\gamma=0\) all distances are half-integers, so the margin over any nonmaximizer is at least \(1/2\). Shortening the unsplit arcs decreases any directed arc length by at most \(n\gamma=1/4\) and increases none. This bound carries through minima over the two directions and all old sites. Inductively every maximizer remains among the original maximizing midpoints. Taking \(R\) sufficiently large preserves these strict comparisons in the exact gain by the row argument above. Once all base sites have been chosen, each remaining center has nearest selected angle \(\ell\), each odd site in an unsplit arc at most \(\beta<\ell\), and each odd site in a split arc at most \(\alpha\). The centers are therefore chosen before any odd site.

**Greedy for fixed \(p>1\).** At each insertion compare \(\omega d_x+Q\sum_{i\in S_0}c_{ix}\) as before. Define
\[
 u=e^{\lambda D(\alpha)b_c/2},\qquad
 w_i=e^{\lambda D(\alpha)b_i/2}<u,\qquad
 v_i=e^{\lambda D(\beta)b_i/2}
\]
for base indices \(i\). Suppress little-oh errors at the indicated scales.

1. Each center has degree \(2ua\). A short-edge odd site has degree \((u+w_i)a\). A base site has at most \(2w_i a\) at that scale, and a long-edge odd site has degree of order \(b\). Centers have no adjacent centers. This strictly forces all centers first.
2. Each short-edge odd site now pays at least \(Qua\) against its degree benefit \(|\omega|(u+w_i)a\), hence has strictly positive leading cost. Every base site touching a split arc has strictly negative cost of order \(a\) because it has no adjacent selected neighbor. All remaining sites have cost of order at most \(b\), except for the excluded short-edge odd sites. This forces every base site touching a split arc.
3. If any base sites remain, they each have two long edges. The one with maximum remaining \(v_i=v_{\max}\) has cost \(-2|\omega|v_{\max}b+o(b)\). An odd site in an unsplit arc with endpoints \(i,j\) has, in units of \(b\), one contribution per endpoint. An unselected endpoint contributes \(-|\omega|v_i\), and a selected endpoint contributes \((Q-|\omega|)v_i>0\). The sum is strictly greater than \(-2|\omega|v_{\max}\), since the two endpoints are distinct and their shifts differ. Short-edge odd sites remain strictly disfavored. Only base sites are chosen until \(A\) is complete.

All leading comparisons used for this extension have finite strict margins at fixed \(k,p\), so the same local stability conclusion applies. The geometry exploits two length scales of adjacent edges. Choosing \(\gamma=0\) would lose the strict separation of the long adjacent and short nonadjacent scales.
