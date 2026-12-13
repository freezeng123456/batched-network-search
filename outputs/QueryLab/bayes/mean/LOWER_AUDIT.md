# Audit of the expected-loss converse and a higher-moment obstruction

I found no failure in [SHARP §§1–2](SHARP.md) under its stated assumptions. This audit addresses the lower bound only. The argument also gives two distinct bounds for higher moments. The second is a restriction on any sequence attaining the sharp mean, including divergence of the normalized \(p\)-th moment at \(p=1+m/2\).

## Conditioning and the extra experiment

Write \(h=T^{-1/(2\nu)}, b=T^{-a}, a=(\nu-1)/(2\nu), r=bL^{-1/m}\). I take \(L\to\infty,\ L/T\to\lambda\). The polynomial growth assumption on L is unnecessary for this direction. Keep the original list fixed after T. The analyst can add at most \(\epsilon T\) continuum observations even if original actions were restricted to a cloud. This just defines a joint extension whose original marginal, including the original loss, is unchanged. For the continuous benchmark the lower bound then needs no mesh condition. The cloud benchmark requires the final comparison below.

Given independent learner coins, cloud and all realized readings, the likelihood of the path is proportional to the product of Gaussian observation densities at the successive realized actions. This follows by conditioning successively on the past, and applies to the added readings too. Thus posterior Gaussian regression at a transcript-measurable point is valid. Conditioning on the realized action list alone can introduce selection bias. The bound does not require uniform accuracy conditional on each original transcript.

Here is a direct sublinear pilot for the analyst, independent of the more delicate upper-bound construction. Fix \(0<\alpha<\nu-2\). The given Hessian increment estimate and Gaussian moments give a.s. \(C^{2,\alpha}\) regularity by Kolmogorov, taking a large enough moment. Put
\[
 \rho_j=h^{(1+\alpha)^{j-k}},\qquad j=0,\dots,k .
\]
For fixed sufficiently large k, use a full grid of spacing comparable to \(\rho_0\) and at each site take \(\lceil\rho_0^{-4-2\alpha}\rceil\) readings. This costs \(O(\rho_0^{-m-4-2\alpha})=o(T)\). The maximum noise of the averages is \(O_p(\rho_0^{2+\alpha}\sqrt{\log T})\). Hence the grid winner loses \(O_p(\rho_0^2)\) and lies within \(O_p(\rho_0)\) of X by uniqueness and local quadratic growth. The same data give uniformly consistent estimates of all derivatives through order two via finite differences and nearest grid extrapolation. Given any augmented transcript containing this batch, a conditionally independent posterior draw and the path are \(o_p(1)\) apart in \(C^2\) via their common estimates and identical joint laws with the data. Their difference has the law of \(\sqrt{2}(f-\bar f)\).

At each scale j use fresh quadratic interpolation near the current center with offsets of order \(\rho_j\) and \(\lceil\rho_j^{-4-2\alpha}\rceil\) readings per node. This still costs \(o(T)\), since \(4+2\alpha<2\nu\). For a fixed unisolvent layout the gradient and Hessian errors are \(O_p(\rho_j^{1+\alpha})\) and \(O_p(\rho_j^\alpha)\) by Taylor and fresh noise. A Newton update therefore takes error \(O_p(\rho_j)\) to \(O_p(\rho_j^{1+\alpha})\) by local invertibility at X, using arbitrary fallback for a singular estimate. The final location u has \(u-X=o_p(h)\).

Give \(\lfloor\epsilon T/2\rfloor\) observations to a fixed stable gradient stencil at u. The deterministic covariance upper bound in [GRADIENT](../GRADIENT.md) gives \(\nabla\bar f(u)-\nabla f(u)=O_p(b)\). The global consistency and local invertibility above imply \(w-u=o_p(h)\) at the posterior mean maximizer. Recenter the covariance bound at w, use \(\nabla\bar f(w)=0\), and conclude \(w-X=O_p(b)\). The precision bound supplies the lower spectral bound for \(S/b^2\).

The conditional TV argument of [DENSE §3](../tolerance/DENSE.md) works here. On a fixed rescaled location ball the critical-point inverse map, conditional on the data and the Gaussian residual independent of the standardized gradient, is close in \(C^1\) to an invertible linear map on spectral truncations. The event giving injectivity uses just that residual and the data. Change of variables gives the critical-point subdensity. The difference from the maximizer measure there is bounded by the conditional mass of maximizers outside the ball on the event of injectivity, since there is at most one critical point inside. Errors from failed injectivity and from points outside the ball vanish after averaging and exhausting the ball. Thus no random condition involving the true X is silently added to the posterior.

## Uniformity and constants

The benchmark references [Kim, Sanz-Alonso and Yang, (2.3)](https://arxiv.org/pdf/2210.10962#page=4) and [(2.4)](https://arxiv.org/pdf/2210.10962#page=5) check out for the all-visit score. For distortion order \(2p\), let \(J_{2p,m}\) denote the uniform-cube coefficient of the powered distance, so \(J_{2,m}=J_m\). For the \(N(0,\Gamma)\) density g,
\[
 \int g^\theta=(2\pi)^{m(1-\theta)/2}
           (\det\Gamma)^{(1-\theta)/2}\theta^{-m/2}\quad(\theta>0).
\]
The Zador formula in [Graf, Luschgy and Pagès, (2.3)–(2.4)](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=4) applies since all Gaussian moments exist. The limiting \(n^{2p/m}\)-scaled distortion is
\[
 Z_{m,p}(\det\Gamma)^{p/m},\qquad
 Z_{m,p}=(2\pi)^p J_{2p,m}(1+2p/m)^{(m+2p)/2}.
\]
At \(p=1\) this agrees with SHARP. Transport by \(\Gamma'^{1/2}\Gamma^{-1/2}\) and its inverse gives uniform convergence on positive spectral compacts for every fixed p.

Let \(P\) be the K inner reports in SHARP coordinates. Use \(d(y,\varnothing)=+\infty\). Add the \(\lceil\delta L\rceil\) safety budget in §1, obtaining \(P^+\) of cardinality at most \(n=K+\lceil\delta L\rceil\). In the dyadic construction the grid budget sums to at most half the available count \(k=\lceil\delta L\rceil\). If the first containing ball has zero budget, then either the count is bounded or \(|z|\gtrsim k\), where the origin suffices. Thus on a fixed spectral compact the scaled squared distance to \(P^+\) is at most \(U=C_\delta(1+|z|)^4\) in standard Gaussian coordinates. Its p-th power is bounded by
\[
  \min(M,L^{2/m}d(y,P)^2)^p + U^p\,1_{\{U>M\}}.
\]
The last expectation vanishes uniformly at fixed compact and \(\delta>0\). Zador applies uniformly to n since \(n\ge\delta L\), and the ceiling incurs \(O_\delta(1/L)\) in the ratio factor.

Since \(b\ll\sqrt{bh}\ll h\), an outer report has gap bigger than \(Mr^2\) except on an event of vanishing probability, simultaneously over the reports. This uses \(bh/r^2=(h/b)L^{2/m}\to\infty\) and the pathwise gap off a neighborhood. The inner quadratic comparison is relative, by the Hessian modulus and \(B-A=o_p(1)\). Therefore the positive part of the deficit of \((D/r^2)^p\) below \(2^{-p}\min(M,L^{2/m}d(Y,P)^2)^p\) is bounded and tends to zero in probability. This gives the expectation inequality before switching to the conditional Gaussian by TV. Restricting to any data-measurable spectral truncation G, for \(s=1,p\) define
\[
 H_{s,T}=1_G\,2^{-s} L^{2s/m}\int d(y,P^+)^{2s}g_\Gamma(y)\,dy .
\]
Set this to zero on failed positivity. We have
\[
 E(D/r^2)^s\ \ge\ E H_{s,T}-o_T(1)-e_{G,\delta,s}(M),\qquad
 \lim_{M\to\infty} e_{G,\delta,s}(M)=0.                         \tag{A}
\]
The spectral event G before the TV switch involves only observed variables B and \(S/b^2\). A cutoff involving the latent A at this point could invalidate conditional Gaussianity.

With \(q=K/L,\ R=S/b^2,\ d_T=1+\epsilon-q L/T\ge\epsilon\), the deterministic precision argument gives
\[
 \operatorname{tr} R^{-1}\le(m/C)d_T^{2a}+o(1),\qquad
 (\det\Gamma)^{1/m}=(\det R/\det B)^{1/m}
 \ge (C d_T^{-2a}-o(1))(\det B)^{-1/m}.
\]
Indeed each distinct inner report consumes at least one original observation there. The signed-permutation test in GRADIENT vanishes at the center, so its normalized cost from all inner observations vanishes uniformly. The dilation \(d_T^{-1/(2\nu)}\) gives exponent \(2a=1-1/\nu\), and trace-to-determinant uses the harmonic-geometric mean inequality in the correct direction.

For fixed \(\epsilon,\delta\), send T then M to infinity. To remove G, keep a bounded continuous cutoff of \((\det B)^{-s/m}\) first, controlling its lost expectation by its bound times \(\Pr(G^c)\). Tightness at fixed \(\epsilon\) suffices. Use \(B-A=o_p(1)\) on this cutoff and then monotone exhaustion. Finally let \(\epsilon,\delta\) decrease to zero. The allocation reduces to maximizing \((q+\delta)(1+\epsilon-q L/T)^{am}\), which converges uniformly to \(q(1-\lambda q)^{am}\), with unique maximizer \(q_*\) including the endpoints.

## Higher moments for arbitrary policies

Write \(W=(\det A)^{-1/m}\) and
\[
 F=\frac C2 q_*^{-2/m}(1-\lambda q_*)^{-2a}.
\]
The preceding proof gives for every fixed \(1\le p<\infty\)
\[
 \liminf_T \frac{\|D\|_p}{r^2}
 \ \ge\ F\,\|W\|_p\, 2\pi J_{2p,m}^{1/p}(1+2p/m)^{1+m/(2p)} .        \tag{B}
\]
For \(p>1\) this strictly improves the bound from applying Jensen to the mean converse. Indeed \(J_{2p,m}^{1/p}\ge J_{2,m}\) by monotonicity of norms on the unit cube, and \(x\mapsto(1+x)^{1+1/x}\) strictly increases for \(x>0\) since \(x-\log(1+x)>0\).

The curvature factor is finite at least for \(p<2m\). In the gradient change of variables and Fatou argument of [INSURANCE](INSURANCE.md), use \(|\det H|^{-p/m}\) at the maximizer. The remaining integral has weight \(|\det H|^{1-p/m}e^{-c\|H\|^2}\) on symmetric matrices. For exponent \(-t\) with \(0<t<1\), write H as a leading block D, last column v and last diagonal u. Outside a null set,
\[
 |\det H|^{-t}=|\det D|^{-t}|u-v^\top D^{-1}v|^{-t}.
\]
The u integral against Gaussian decay is uniformly bounded over translations. Integrate v, then induct on the dimension. Nonnegative exponents are immediate. This does not prove divergence at \(2m\).

For the cloud benchmark, the nearest-site distance to X given f has \(2p\)-th moment \(O(N^{-2p/m})\) by the uniform small-ball volume bound. Taylor and the Hessian supremum moments give an \(L^p\) benchmark difference \(O(N^{-2/m})=o(r^2)\) whenever \(Nb^m/L\to\infty\). The reverse triangle inequality transfers both moment converses.

## A stricter obstruction for policies attaining the mean constant

Suppose a sequence satisfies \(E D/r^2\to F Z_{m,1} E W\). For every fixed \(p>1\), it satisfies
\[
 \boxed{\displaystyle
 \liminf_T \frac{\|D\|_p}{r^2}
 \ \ge\
 \begin{cases}
 F\,\|W\|_p\, 2\pi J_{2p,m}^{1/p}
   (1+2/m)\big(1-2p/(m+2)\big)^{-m/(2p)},&p<1+m/2,\\
 +\infty,&p\ge1+m/2 .
 \end{cases}}                                                     \tag{C}
\]
The finite part strictly exceeds (B). This restriction concerns a single mean-optimal sequence. A family with a fixed positive safety fraction and a subsequent limit as that fraction vanishes need not have uniform higher-moment bounds across that limit.

**Passing from the observed loss to random Gaussian quantizers.** Couple all horizons with a common f. For a fixed p take a sufficiently slow deterministic diagonal in (A) for both \(s=1,p\). At stage j take \(\epsilon=\delta=1/j\), choose a compact spectral truncation \(G_j\) so \(\limsup_T\Pr(G_j^c)<1/j\), then M large enough to make both tail errors below \(1/j\). Delay the stage until all later horizons have (A) with total error at most \(3/j\), \(\Pr(G_j^c)<2/j\), \(B-A=o_p(1)\) to accuracy \(1/j\), and the uniform Zador and precision errors after multiplying by all fixed stage factors below \(1/j\). Each requirement holds eventually by the fixed-stage arguments. In particular, on the diagonal and on G,
\[
 H_{1,T}\ \ge\ \frac{Z_{m,1}}2 (n/L)^{-2/m}
             (\det R/\det B)^{1/m}-o(1)
 \ \ge\ \frac{C Z_{m,1}}2 (n/L)^{-2/m}d_T^{-2a}
                   (\det B)^{-1/m}-o(1).                           \tag{D}
\]
The last expression is bounded below by \(H_* - o_p(1)\), with \(H_*= F Z_{m,1}W\), by the same uniform allocation optimization. Thus \((H_*-H_{1,T})_+\to0\) in probability, and in mean by domination by \(H_*\). Mean optimality and (A) give \(E H_{1,T}\le E H_*+o(1)\). Consequently \(H_{1,T}\to H_*\) in \(L^1\).

Both intermediate bounds in (D) must converge in probability to \(H_*\). The unique allocation optimum forces \(q\to q_*\) in probability, since outside any neighborhood of \(q_*\) the limiting allocation objective falls by a fixed amount, and \(W>0\) a.s. It follows that
\[
 n/L\to q_*,\qquad
 (\det R)^{1/m}\to c_*:=C(1-\lambda q_*)^{-2a},\qquad
 R\to c_* I,\qquad \Gamma\to\Gamma_*:= c_* A^{-1}
\]
in probability. For the matrix limit, the precision eigenvalues have sum at most \(m/c_*+o_p(1)\) and product converging to \(c_*^{-m}\). Equality in AM–GM forces each to converge to \(1/c_*\).

**Applying distortion mismatch.** Take a subsequence realizing the liminf of the normalized p-th moments. Extract a further subsequence with the above convergences almost sure and G eventually true almost surely. At each such sample point transport \(P^+\) by \(\Gamma_*^{1/2}\Gamma^{-1/2}\), whose norm and inverse norm tend to one. For the fixed law \(N(0,\Gamma_*)\) the transported lists have budget n and scaled mean squared distortion converging to \(2 q_*^{2/m}H_*=Z_{m,1}(\det\Gamma_*)^{1/m}\). Thus they are asymptotically squared-error optimal. This argument is pathwise for a deterministic Gaussian integral. It never conditions the actual posterior on the latent A.

Use [Graf, Luschgy and Pagès, Theorem 1 and (2.7)–(2.8)](https://www.numdam.org/article/PS_2008__12__127_0.pdf#page=5) at distortion orders \(2,2p\). The law has a positive density and all moments. The theorem applies to a sequence of budgets tending to infinity even with skips or repetitions. If it failed one could extract a strictly increasing violating subsequence and fill missing budgets with asymptotically optimal squared-error quantizers. With \(g_*\) the limiting Gaussian density this gives pathwise
\[
 \liminf H_{p,T}
 \ \ge\ 2^{-p}q_*^{-2p/m}J_{2p,m}
 \left(\int g_*^{m/(m+2)}\right)^{2p/m}
 \int g_*^{\,1-2p/(m+2)} .
\]
The second integral diverges at and beyond \(p=1+m/2\). Below the threshold the product of integrals equals
\[
 (2\pi)^p(\det\Gamma_*)^{p/m}
       (1+2/m)^p\big(1-2p/(m+2)\big)^{-m/2}.
\]
This factor strictly exceeds the ordinary order-\(2p\) Gaussian density factor for \(p>1\) by strict Hölder, since the Gaussian density is nonconstant. Fatou and (A) give (C). Neither matching attainment of (C) nor a general higher-moment rate obstruction for all policies follows from this proof.
