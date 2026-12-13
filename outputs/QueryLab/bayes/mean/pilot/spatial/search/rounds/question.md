# Is a third batch ever worth the extreme-value scale?

Let X be a centered Gaussian field on the real line, with covariance \(\exp(-|x-y|)\). Let \(b_k\) be the standard normal upper \(1/k\) quantile. For large k the available catalog consists of the \(5k\) locations
\[
  j k^2+i\log(b_k/a),\quad j=1,\ldots,k,\qquad i=0,1,2,3,4 ,
\]
for a fixed constant \(a>0\) of your choice. You know the prior. You visit exactly k distinct sites. A visit returns the field there plus independent standard Gaussian error. Auxiliary policy randomness is independent. Every batch, including its size, is chosen from previous completed batches' data. No observations from within a batch are available until it ends. Score the best true value visited. Denote the supremum of its expectation over policies using at most R batches by \(U_R(k,a)\). This is equivalent to minimizing expected simple regret relative to the best true value in the catalog.

Resolve whether some fixed a satisfies
\[
 \liminf_{k\to\infty} b_k[U_3(k,a)-U_2(k,a)]>0 .
\]
Supply a rigorous proof or a precise partial result giving a usable bound and identifying the first gap. Include an implementable policy if establishing a separation. Distinguish possible advantages of operating on independent blocks from conclusions for the given field, and expectations from a single exceedance probability. A further nontrivial consequence, if you have one, should come with an argument. No outside references are required. Write a standalone anonymous answer without process details, filenames or attribution.
