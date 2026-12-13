# Removing the analyst from the posterior conclusion

This continues the [allocation review](ALLOCATION_AUDIT.md), using its notation, hypotheses, and necessary coverage result.

In fact, for every optimal sequence there are a center \(\widetilde w\) and scale \(\widetilde\tau>0\) measurable in the **original** transcript \(\mathcal F\), including the cloud and coins, with
\[
 \widetilde\tau-\frac{\sqrt{C_\nu}}{A r^a}=o_p(1),\qquad
 E\left\|\mathcal L(X\mid\mathcal F)-
       N_{\rm wrap}(\widetilde w,b^2\widetilde\tau^2)\right\|_{\rm TV}\longrightarrow0 .
\]
The original posterior on cloud winners therefore has the corresponding Gaussian cell approximation in mean total variation. This conclusion concerns the location and says nothing about global \(C^2\) contraction of the unaugmented experiment.

In the slow diagonal above also retain the continuous-location TV conclusion of POSTERIOR. Use \(\theta=(w,\tau)\) for the augmented Gaussian parameters, choosing any valid pair on exceptional data. Equality for \(x\) in the budget bound implies
\(\tau-\sqrt{C_\nu}/(A r^a)=o_p(1)\). Hence \(\tau,1/\tau\) are tight and \(d(w,X)=O_p(b)\) by the continuous-location TV bound. Given \(\mathcal F\), draw two independent copies of the joint conditional law of the latent function and the augmentation. Give each copy a subscript \(j=1,2\). Each marginal recovers the original joint experiment, in particular \(X_1\) is independent of the cloud marginally. The reports \(\mathcal R\) are shared. The two top sets \(B_j\) of size \(m=\lfloor q_*L\rfloor\), ranked by their respective augmented Gaussian cell masses, satisfy
\[
 \left|B_j\triangle\{i\in\mathcal R:d(U_i,w_j)\le d_T\}\right|=o_p(L)
\]
by the preceding coverage result and \(K_{w_j}=m+o_p(L)\). Use the same index rule to break ties at every count. Therefore \(|B_1\cap B_2|\ge (2q_*-1)L-o_p(L)\), with \(2q_*-1>0\).

Most of each \(B_j\) must lie within a sufficiently large multiple of \(b\) of \(w_j\). More precisely, for every \(\epsilon>0\) the limsup chance of more than \(\epsilon L\) exceptions tends to zero as this multiple grows. Indeed the empirical cutoffs on the \(n_c p_i\) scale stay bounded away from zero in probability. The largest cell diameter is \(O_p(\log N/N)=o_p(b)\) since \(N\ge T\). The mass of all cells centered outside a radius \(Rb\) is bounded by a Gaussian tail at \((R-o_p(1))/\tau_j\). Thus the overlap forces \(d(w_1,w_2)=O_p(b)\). Since \(b=o(d_T)\), all but \(o_p(L)\) members of \(B_1\) belong to the common report set and lie within \(d_T\) of \(w_2\), and conversely. It follows that \(|B_1\triangle B_2|=o_p(L)\).

Here is the identification step for the two Gaussian parameters. Use the common anchor \(X_1\), write \(z_i=(U_i-X_1)/b\), \(v_j=(w_j-X_1)/b\) in signed lifts, and \(f_\tau(y)=\phi(y/\tau)/\tau\). Both \(v_j\) are tight. Let \(u_j\) be the empirical cutoff on the \(n_c p_i\) scale for \(B_j\), taking the \(m\)-th largest score. The cutoffs and reciprocals are tight by the count argument. For \(|z_i|\le1\) let \(D_i=N|V_i|\). Uniformly over compact ranges of \(v_j,\tau_j,u_j\), with positive scales and cutoffs bounded below, the number of disagreements there divided by \(n_c\) equals
\[
 \int_{-1}^1\left|
 \overline F_W\!\left(\frac{u_1}{f_{\tau_1}(z-v_1)}\right)-
 \overline F_W\!\left(\frac{u_2}{f_{\tau_2}(z-v_2)}\right)
 \right|\,dz+o_p(1),
\]
where \(\overline F_W\) is the survival function of the shape-two, rate-two mark.

For detail, the local marked measure \(n_c^{-1}\sum_{|z_i|\le1}\delta_{(z_i,D_i)}\) converges weakly in probability to \(dz\,\mathcal L(W)(dD)\) on this interval. The two spacing blocks of CELLS with \(A=2\) suffice. For bounded Lipschitz tests use the uniform position approximation, mean bounded marks to remove \(N/R\) in the spacing representation, then the one-dependent variance bound and a Riemann sum. Only \(o_p(n_c)\) indices can change membership at the endpoints. Tightness in the mark follows from its block second moment. The mean absolute discrepancy of the scores from \(D_i f_{\tau_j}(z_i-v_j)\), summed here and divided by \(n_c\), is uniformly \(o_p(1)\) by the cell integral estimate. On bounded mark sets the latter functions vary uniformly continuously in their parameters. The limiting mass within \(\delta\) of any cutoff is \(O(\delta)\) uniformly, since the mark has bounded density and these Gaussian densities have a common positive lower bound on the compact range. A finite parameter net, followed by removal of the mark truncation, therefore gives the displayed disagreement law, including ties and random cutoffs. The absolute difference of survival probabilities occurs because both scores use the same cell mark.

The integral is continuous and vanishes only when the two ratios \(u_j/f_{\tau_j}(z-v_j)\) agree throughout the interval. Indeed the survival function is strictly decreasing there. Comparing quadratic coefficients, then linear and constant terms of their logarithms gives \(\tau_1=\tau_2,\ v_1=v_2,\ u_1=u_2\). Compactness and the vanishing disagreement fraction yield
\[
 \Delta(\theta_1,\theta_2):=\min\{1,d(w_1,w_2)/b+|\tau_1-\tau_2|\}\ \longrightarrow 0
 \quad\text{in mean}.
\]

Finally, over a countable dense set of center and positive-scale pairs take the first \(\widetilde\theta\) within \(1/T\) of the infimum of \(E[\Delta(\theta_1,\cdot)\mid\mathcal F]\). This measurable rule has mean discrepancy at most \(1/T+E\Delta(\theta_1,\theta_2)\) by continuity and conditional independence. It thus approximates the actual augmented parameters as well. Tightness away from scale zero and continuity in the lifted Gaussian location and scale give \(E\|G_\theta-G_{\widetilde\theta}\|_{\rm TV}\to0\), where \(G\) denotes the wrapped Gaussian. Mixture convexity gives
\[
 E\|\mathcal L(X\mid\mathcal F)-G_{\widetilde\theta}\|_{\rm TV}
 \le E\|\mathcal L(X\mid\mathcal D_{\rm aug})-G_\theta\|_{\rm TV}
       +E\|G_\theta-G_{\widetilde\theta}\|_{\rm TV}\to0 .
\]
The prior nearest-site mismatch bound then transfers this to the winner. The same local disagreement law and the uniform strict-count limit transfer the near-report ranking conclusion to \(G_{\widetilde\theta}\). The construction is existential and claims no efficient estimator of these parameters.
