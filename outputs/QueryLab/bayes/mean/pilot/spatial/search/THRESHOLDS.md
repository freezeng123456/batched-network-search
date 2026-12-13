# A threshold policy with a certified gain

Use the [stationary line](BLOCKS.md), any fixed \(L\ge5\), fixed \(t=a/\sqrt{1+\sigma^2}>0\) and marks \(W=\exp(t Z-t^2/2)\), with \(Z\) a standard normal in the limiting problem. At deployment Z is the normalized noisy reading. Write
\[
 h_t(x)=E(W-x)_+=\Phi(t/2-\log(x)/t)-x\Phi(-t/2-\log(x)/t).
\]
In the formulas a price is a dimensionless count of extreme-value opportunities per visit. It is unrelated to the observed function's units.

**Two batches.** The exact optimal coefficient \(c_2\) solves \(c_2=1+2 h_t(c_2)\). Start at any interior vertex of a fresh group. Visit both neighbors in the second round if \(W>c_2\).

**Three batches.** Let \(c_3\) solve \(c_3=1+2h_t(c_3-h_t(c_3))\). Start at an interior vertex with two neighbors on each side. In batch two take the two immediate neighbors if \(W>c_3-h_t(c_3)\). In batch three take the next site on either side whose immediate neighbor was taken and has own mark above \(c_3\). Both equations have unique solutions above one by monotonicity. At price \(c_3\), each second visit offers an expected additional option value \(h_t(c_3)\), giving expected net gain zero for this policy. Since substituting \(c_2\) in the right side gives strictly more than \(c_2\), this proves a strict gain for every t. This gives an attainable coefficient. A different three-batch rule might do better.

Use independent copies on a number of groups asymptotic to k divided by the mean local visit count, with the deterministic slack and final truncation or padding of [§6](BLOCKS.md). Convergence holds for a fixed rule, including for the terminal credit average. No finite-k performance is implicit in the limit.

## Why no other two-batch policy improves the coefficient

After a fixed first batch S, an unvisited vertex with j earlier neighbors, \(j=0,1,2\), offers expected net option value \(0,h_t(c_2),h_{\sqrt2 t}(c_2)\), respectively. There are at most \(2|S|\) incident edges to unvisited vertices. It suffices to show \(h_{\sqrt2 t}(c_2)\le 2 h_t(c_2)\). This step rules out the benefit of activating an intermediate site through *both* neighbors.

For fixed \(c>1\), differentiating the displayed formula in t gives
\[
 h_t(c)=\sqrt c\,\phi(0)\int_0^t
 \exp[-v^2/8-(\log c)^2/(2v^2)]\,dv.
\]
Set \(c=c_2,\ y=\log c/t\). The equation gives
\[
 y/2\le \sinh(\log c/2)/t=h_t(c)/(t\sqrt c)\le
 F(y)=\phi(0)\int_0^1 e^{-y^2/(2u^2)}du=\phi(y)-y\Psi(y).
\]
Since \(F\) decreases and \(F(1/2)<1/4\), we have \(y<1/2\). In the integral for \(h_t\), bound \(e^{-v^2/8}\) from below by \(e^{-t^2/8}\). For the extra piece from t to \(\sqrt2t\) this is an upper bound. Hence
\[
 \frac{h_{\sqrt2 t}(c)-h_t(c)}{h_t(c)}
 \le \frac{(\sqrt2-1)\phi(0)}{F(1/2)}<1 .
\]
For instance \(0.35<\phi(1/2)<0.36,\ \phi(0)<0.4\) give \(0.1875<F(1/2)<0.21\) by integrating the density between zero and \(1/2\). Therefore every initial set yields nonpositive net expected payoff at this price. The one-interior-vertex policy attains zero. The [block theorem](BLOCKS.md) handles all ways of coordinating the groups.

## A concrete size of the effect

Take a five-site path, unit observation noise and \(a=\sqrt2\), so \(t=1\). The [interval calculation](thresholds.py) checks the signs at both endpoints of each bracket using Arb arithmetic. [Output](thresholds.log)

| Asymptotic quantity | Two-batch optimum | Three-batch rule |
|---|---:|---:|
| Coefficient | 1.520186134813–1.520186134814 | 1.589941073395–1.589941073396 |
| Fraction of groups to start | 0.73628 | 0.66724 |
| Probability of visiting the true maximum | 30.404% | 31.799% |

The rule reduces the leading expected gap by **3.768%** and raises the limiting probability of visiting the true best site by **1.395 percentage points**. The difference in expected maxima, multiplied by b, tends to 0.04486417. This is a small but positive improvement. The [unvisited-maximum proof](blocks_falsify.md) justifies exact visitation including the atom at zero gap. It also works for this fixed rule, whose terminal intensity is \(L-c_3\) by the same construction. The results do not say which site to recommend after observing noisy readings.
