# Second calculation of the household bounds

Run **sh run.sh /path/to/household-certificate-directory** with the directory containing t330, t310, t300, t290, Vbad and V300 as argument. Standard output should match results.txt. The command needs Python 3.10 or newer and g++ with 128-bit integer arithmetic and undefined-behavior sanitizer support.

This extends the earlier independent arithmetic implementation to eleven wage levels. The calculation uses the same six witnesses as the new household proof. It chooses the slope pair by feasible intervals without constructing convex hulls. It uses prices in units of $10^{-10}$ and surface comparisons in units of $10^{-13}$. The displayed residual thresholds are deliberately the same as in the first program. They are feasible lower bounds.

For the two recession witnesses, the second check applies the unit wage-value intervals to both ceilings. This yields a tighter employment gap under ceiling 290 than the single interval used in the main proof. The drift table columns are test name, upper bound on mean stock, contradicted lower bound, difference and the smallest negative of a tail slope. Slight differences from the first implementation reflect the new rounding precision.

All tests passed. The calculation verifies the conditional bounds, including the bad drift threshold under ceiling 300. It does not show that ceiling 300 holds. That step requires a separate argument. This was an internal cross-check with access to the first calculation and reuse of the previous independent implementation.
