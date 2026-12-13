# Posterior law of the best cloud index on a circle

## Claim and quantifiers

Write the circle as $\mathbb T=\mathbb R/\mathbb Z$, with geodesic distance $d$ and a fixed orientation. Let $f$ have a fixed law on $C^2(\mathbb T)$ and, almost surely, a unique maximizer $W$ with $-f''(W)>0$. At each $T$ let $X_1,\ldots,X_N$ be iid uniform sites independent of $f$, where $N=N_T$ is deterministic. Let $\mathcal D=\mathcal D_T$ contain the cloud and all data and coins being conditioned on. Assume a regular conditional Gaussian law for $R=f-m$ given $\mathcal D$, centered at zero, where $m=m_T$ is the posterior mean, and
$$
\|R\|_{C^2}=o_P(1)
$$
under the joint law. Use the maximum of the three derivative sup norms, including order zero. No independence from the cloud is assumed for $m$, the posterior covariance, the sampling design, or the readings. The Gaussian conditional law must hold given the actual full $\mathcal D$.

Use measurable tie rules everywhere, choosing the smallest site index in a tie. Put
$$
w=\arg\max m,\quad a=-m''(w),\quad
s^2=\operatorname{Var}(R'(w)\mid\mathcal D),\quad
I=\arg\max_i f(X_i),\quad J(x)=\arg\min_i d(x,X_i).
$$
Let $V_i=J^{-1}(i)$. For a standard normal $Z$ independent of the data, let $G$ be the conditional law of $(w+(s/a)Z)\bmod 1$ when $w$ is unique and $a>0$. Use a point mass at $w$ for $s=0$ on this event, and any measurable probability kernel on the exceptional data. Set $p_i=G(V_i)$.

**For every such sequence with $N_T\to\infty$,**
$$
E\left[\tfrac12\sum_{i=1}^{N_T}
  \left|P(I=i\mid\mathcal D_T)-p_i\right|\right]\longrightarrow0.
$$
In particular the random total variation error tends to zero in probability, uniformly over all subsets of indices at each realized dataset. This is a sequencewise assertion, with no common convergence speed over models or datasets. The stated conditions $b_T\to0$, $Nb_T\to\infty$, and tightness of $s/b_T,b_T/s$ suffice. In fact only $N\to\infty$ is needed from them. The result also permits a posterior derivative known exactly, with the point-mass convention above.

## 1. Regression on a single posterior derivative

For every fixed $\epsilon>0$,
$$
D_\epsilon=P(\|R\|_{C^2}>\epsilon\mid\mathcal D)
\longrightarrow 0\quad\text{in }L^1
$$
by the tower property. On $s>0$ set $Z=R'(w)/s$ and
$q(x)=E[R(x)Z\mid\mathcal D]$. On $s=0$ use an auxiliary independent standard normal $Z$ and $q=0$. Write
$$
R=H+qZ.
$$
Conditionally on $\mathcal D$, $Z$ is standard normal and independent of $H$, with $q'(w)=s$ and $H'(w)=0$ almost surely. All regression identities are for fixed data. In particular derivatives are jointly Gaussian by limits of difference quotients, and pointwise Gaussian independence gives independence of the random function by separability. The conditional Gaussian random element in $C^2$ has finite second norm moment by Gaussian integrability, so the conditional covariance function $q$ can be differentiated through order two. Equivalently, convergence of centered Gaussian difference quotients in probability implies convergence in mean square.

When $D_\epsilon<2\Phi(-1)$, every conditional standard deviation of $R^{(j)}(x)$ for $j=0,1,2$ is at most $\epsilon$, since a larger one would violate this tail bound. Conditional Cauchy–Schwarz thus yields
$$
s=o_P(1),\qquad \|q\|_{C^2}=o_P(1),\qquad
\|H\|_{C^2}\le\|R\|_{C^2}+|Z|\|q\|_{C^2}=o_P(1).
$$
These estimates require no lower bound for $s$. In particular, dividing by a very small $s$ in the regression does not require a contraction rate for the Hessian.

## 2. Total variation for the continuous maximizer

For any fixed $0<M<\infty$ consider, given $(\mathcal D,H)$,
$$
F_z=m+H+zq,\qquad Y(z)=\arg\max F_z,\qquad |z|\le M.
$$
Under the original joint coupling $F_Z=f$. We have
$$
\sup_{|z|\le M}\|F_z-f\|_{C^2}
\le\|m-f\|_{C^2}+\|H\|_{C^2}+M\|q\|_{C^2}=o_P(1).
$$
With probability tending to one, $w$ and every $Y(z)$ are unique, nondegenerate, and in a common strictly concave neighborhood, with $Y(0)=w$. Here strict concavity refers to each objective on that arc. To see this quantitatively, for any $\delta>0$ choose deterministic $0<r<1/8$, $c,\eta>0$ such that with probability at least $1-\delta$,
$$
-f''\ge 2c\text{ on }d(x,W)\le 2r,\qquad
f(W)-\max_{d(x,W)\ge r/2}f(x)> 3\eta .
$$
This follows first by continuity and nondegeneracy, then by compactness and uniqueness. On this event and uniform $C^2$ errors below $\min(c,\eta)$, all the maximizers lie within $r/2$ of $W$, and all negative second derivatives there and on the intervening arcs are at least $c$. Since $F_0'(w)=0$, $Y(0)=w$. The same argument with arbitrarily small $r$ gives $\sup_z d(Y(z),w)=o_P(1)$. The proof uses $f$ to bound the probability of good geometry. The geometry needed for the change of variables itself is a property of $(\mathcal D,H)$ alone.

Use the signed lift $y(z)=Y(z)-w$ in $(-1/2,1/2)$ on this good geometry. The implicit function theorem and uniqueness give a $C^1$ function on $[-M,M]$. From $F_z'(w)=sz$ and $F_z'(Y(z))=0$ we have
$$
|y(z)|\le s|z|/c,\qquad
y'(z)=\frac{q'(Y(z))}{-F_z''(Y(z))}.
$$
If $s=0$, all these maximizers equal $w$. For $s>0$, set $U(z)=a y(z)/s$. Then $U(0)=0$ and
$$
\sup_z\left|\frac{q'(Y(z))}{s}-1\right|
\le (M/c)\|q''\|_\infty,\qquad
\sup_z|-F_z''(Y(z))-a|
\le 2\|m-f\|_{C^2}+\|H\|_{C^2}+M\|q\|_{C^2}
 +\omega_{f''}\left(\sup_z |y(z)|\right),
$$
where $\omega$ is the modulus of continuity. The last term vanishes in probability by continuity and the fixed law of $f$. The denominator $-F_z''(Y(z))$ is bounded below by $c$ on the preceding event. Taking $T\to\infty$ and then $\delta\downarrow0$ gives
$$
\sup_{[-M,M]}|U'-1|+\sup_{[-M,M]}|U(z)-z|=o_P(1).
$$
For this convergence use $U(z)=z$ on $s=0$ and on exceptional geometry, counting the latter separately as an error. For example, the good event can be defined solely from $(\mathcal D,H)$ by requiring unique nondegenerate maximizers for $m$ and all $F_z$, lifts of length below $1/4$, and $Y(0)=w$, with $Y(z)=w$ for all $z$ if $s=0$. These are measurable by compactness and continuity. The extra condition $\inf U'>0$ also holds with probability tending to one.

Here is the step that yields total variation even for extremely fine cells. Let $B=[-M,M]$ and $\phi$ be the standard normal density. On the good event with $s>0$ and $U'>0$, the $L^1$ difference of the densities of the pushforward of $\phi\mathbf 1_B\,dz$ under $U$ and the original truncated measure is at most
$$
\int_B |\phi(z)-\phi(U(z))U'(z)|\,dz
 + \int_{U(B)\triangle B}\phi(t)\,dt=o_P(1).
$$
This follows by substitution and uniform convergence, including convergence of both endpoints. The discrepancy is bounded by two. Affine rescaling and wrapping contract total variation. For $s=0$ the two truncated pushforwards onto the circle coincide. Conditional on $(\mathcal D,H)$ the tail costs at most $P(|Z|>M)=2\Phi(-M)$ in the supremum-over-events convention. Thus, by mixture convexity and bounded convergence in probability,
$$
\limsup_T E\big\|\mathcal L(W\mid\mathcal D)-G\big\|_{\rm TV}
\le 2\Phi(-M).
$$
Let $M\to\infty$. This proof never conditions the normal coordinate on an event involving the realized truth. Such conditioning could bias that coordinate.

## 3. Passing from a continuous maximizer to the actual best site

Condition **only on $f$** for this step. The numbers $2d(X_i,W)$ are iid uniform on $[0,1]$. Write $D_1,D_2$ for the two smallest distances, $N\ge2$. The ratio $D_1/D_2$ is uniform on $[0,1]$ by conditioning on $D_2$, and $D_1\to0$ in probability. For almost every $f$ and each $0<\epsilon<1$, in some positive neighborhood of $W$,
$$
(1-\epsilon)\tfrac{-f''(W)}2 d(x,W)^2
\le f(W)-f(x)\le
(1+\epsilon)\tfrac{-f''(W)}2 d(x,W)^2 .
$$
The exterior has a strictly positive loss gap. With probability tending to one the nearest point is in the neighborhood and beats the entire exterior. It also beats all other interior sites strictly whenever $D_1/D_2<\sqrt{(1-\epsilon)/(1+\epsilon)}$. Consequently the conditional limsup of the mismatch probability is at most $1-\sqrt{(1-\epsilon)/(1+\epsilon)}$, which tends to zero. Bounded convergence gives $P(I\ne J(W))\to0$, covering possible value ties as well.

Now $J$ is fixed given $\mathcal D$, hence
$$
\big\|\mathcal L(I\mid\mathcal D)-(p_i)_i\big\|_{\rm TV}
\le P(I\ne J(W)\mid\mathcal D)
 +\big\|\mathcal L(W\mid\mathcal D)-G\big\|_{\rm TV}.
$$
The expectation of the first term is exactly the unconditional mismatch probability. This proves the claim without assuming iid gaps around the data-dependent $w$, and without a union bound over cells.

## Boundaries of the conclusion

- The result is averaged over the original joint experiment and implies convergence in probability over data. It gives neither a bound for every fixed cloud and dataset nor relative error on individual rare cells. No rate or leading constant follows from qualitative $C^2$ contraction.
- Multiple or flat maxima remove the stability or curvature step. Non-Gaussian posteriors need their own total variation argument. Independence of the cloud and the truth entered only through the nearest-site comparison. More generally it suffices that $P(I\ne J(W))\to0$.
- A bounded cloud can genuinely fail. For example let $f$ have independent standard Gaussian coefficients on $\cos t,\sin t,\cos 2t,\sin 2t$ with $t=2\pi x$. Observe the four coefficients with independent additive Gaussian noise of standard deviation $\sigma_T\downarrow0$. This gives $C^2$ contraction and $s=2\pi\sqrt5\,\sigma_T/\sqrt{1+\sigma_T^2}$. Almost sure uniqueness follows by fixing the second harmonic and differentiating the convex Lipschitz maximum as a function of the first two coefficients, differentiable Lebesgue-a.e. Each maximizer gives the subgradient $(\cos t,\sin t)$, which identifies the site. Degeneracy would put the first two coefficients on the smooth curve obtained by solving $f'=f''=0$ at each $t$, a null set. For $N=2$ consider a neighborhood of the coefficient vector of $g(t)=\cos t+e(\sin 2t-2\sin t)$ with $0<e<1/2$. Since $g(0)-g(t)=(1-\cos t)(1+2e\sin t)$, the maximum is uniquely at zero. Sites near $u$ and $-u-h$, for fixed $0<u<\pi/2$ and sufficiently small $h>0$, have the first site closer but the second strictly better. These strict inequalities persist on an open event of positive probability. As noise vanishes, posterior mass concentrates on the better index while the Voronoi approximation concentrates on the closer one there. Thus contraction by itself cannot replace cloud refinement in general.
