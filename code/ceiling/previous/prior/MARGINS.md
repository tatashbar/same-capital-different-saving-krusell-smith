# Numerical margins and rounding conventions

All decimals used as thresholds are exact terminating decimals. Unless indicated, slacks are conservative lower bounds. Full rowwise outputs are stored beside the checkers. A comparison permitting equality has no positive slack requirement. The scripts use integer or rational endpoint tests. A floating proposal for a power comparison in the aggregate example is corrected and checked by exact powers.

## Main RMS calculation

| Item | Value and margin |
|---|---|
| Fitted mean squared error, squared ppm | At most 4,172,892.3115351. Slack to 2,043 squared is 956.6884649. |
| Adjusted mean squared error, squared ppm | At most 2,423,738.8920056. Slack to 1,557 squared is 510.1079944. |
| Extremal stock cells, previous B and G | Fitted 1883 and 2323. Adjusted 1934 and 1817. Divide by 50 for left stock levels. Both sectors and both stock endpoints are included. |
| Negative curvature bound in next capital | Cost at most 19,835.734 against 22,000. The mesh correction in the squared score is 0.0016784667969, rounded up. |
| Negative curvature bound in current capital | Cost at most 3,818.246 against 5,000. The mesh correction is exactly 0.00390625. |
| Continuum checks | The knot residual is below 0.001. Adding 0.102/400 leaves 0.003745 to the threshold 0.005. The branch width is tested strictly between zero and 0.4. |
| Directed operations | One rounding unit is 1e-13. The binomial remainder is below 4e-16 and the log remainder below 8e-18. Each receives a full unit in both directions. The spline knot check requires the entire interval to be inside one closed polynomial piece. |

The mesh maxima, including the negative adjusted G value, appear in proof/checked.txt. The four multipliers can vanish. Coefficient and slope bounds allow equality. The verifier never differentiates the minimum of planes. The two ratios printed to two decimals compare the fitted upper bound to the rounded 3.4 and original 3.366388 ppm benchmarks. Only the latter uses the precise previously certified lower endpoint.

## Household and distribution certificates

- **Stock.** The numerator in the transformed-capital calculation is at least 724519/850000. The curvature slack is 7042687/42006150000, greater than 0.0001676. The first landing 50.300470 misses 50.3 by 0.000470. It warrants only 50.4. The second and third landings clear 50.3 by 0.019626 and 0.019782.
- **Potential and mean.** The lower-predictor interpolation charge of 1e-7 exceeds the curvature cost by 3.5e-8. The log chord charge of 4e-8 exceeds its cost by more than 1.4e-9. The mean log bound 3.689471392765 is below 3.689472 by 6.07235e-7. Use the full certified number. The edge comparisons are weak, including the limiting products at zero cash. Tail slopes at 95, allowable asset adjustments, type mass, coefficient zero and coincident asset knots permit equality.
- **Inherited assets.** Distribution labels round down. CDFs round up at 1e-12 and then 1e-8. The 19,084 refined drift entries use upward rounding at 1e-10. Every entry is no larger than its earlier weighted counterpart. Endpoint ties are allowed, and zero coefficients are compared to the scalar table over the support of the aggregate example.
- **Cash MPC.** The stock-step allowance 0.45 exceeds the earlier largest increment 0.449364 by 0.000636. The 25th-power return and wage tests use 1.0038 and 2.898. The risk-tolerance propagation is monotone and uses weak comparisons. The last grid index includes the entire infinite ray. MPCs and ratio excesses round up to millionths.
- **Low assets.** The employed-cash derivative factor exceeds 11 for the tested labels. The lowest denominator bound for aggregate consumption exceeds 2.41. The slack of the left stock endpoint over a cutoff where used is at least 1.23. Population, wealth and consumption answers round up separately. The optional stronger average population bound uses the imported level ceiling 40.456720625749 relaxed to 40.456721, a difference of 3.74251e-7.
- **History.** The recession and expansion spread slacks are at least 4.513e-6 and 1.023e-6. The minimum return slack is 1.6306e-5. The wage-scaling power comparison clears by 0.003984530. The two contraction tests clear by 2.18503e-7 and 2.78000e-7. The consumption ratio is at most 0.074813 against 0.075, normalized wealth at most 17.578093 against 18, and the employment-law distance at most 3.684574 against 3.7. History powers round up at 1e-22. Its replay bounds require the stated price information.
- **Seven spreads.** Wage floors at 36 leave more than 2.626e-6 and 6.575e-6 by the 25th-root bracket. Each spread target is rounded down and reduced by another 1e-9. The least human wealth slack is 0.040123. The least price ratio slack is 0.000156835. Loss margins in BB, BG, GB, GG order are at least 38216, 10936, 47550 and 11711 trillionths. The penalty coefficient is at most 0.039302 against 0.04. After a 12.5e-9 interpolation allowance the Euler comparison retains at least 16.031e-9 and 15.914e-9. The polynomial coefficient differences alone imply improvements of at least 0.000012616672 and 0.000011969567 over the earlier stock floor.

## Aggregate obstruction

- The scheduled increment inequality clears its rounding allowance by 3.564e-7. The slope of the polygon is at least 0.9625045 and stays at least 0.0019105 below 0.969. The upper bands clear by 0.0015802. Jump margins are 0.01242366 to the upper test and 0.08965216 to the lower test.
- The harmonic base clears 0.000002 by 6.97959e-7 before a 4.5e-7 interpolation charge. The input derivative clears −0.9998 by at least 0.000446743057. The comparison uses 1 − 0.9998 × 1.00008 = 0.000120016.
- The coupling probability is at most 5.5448e-8 against 1e-7. The missing mass is at most 4.50e-10 against 3e-9. The lower drift integral is at least 0.0001606572. After subtracting 2e-7 and 3e-9, it leaves 4.542e-7 above 0.00016.
- The mean stock submeasure gives 39.98847935 rounded down, and mean log chord 3.6878946728 rounded down. The log interpolation and rounding charge is below 4e-8. Appendix 8 specifies both errors from missing mass and coupling.
- The two lower bounds on squared error deduct 90 squared ppm for coupling. The margins to 1,076 squared and 1,402 squared are 819 and 2,081 squared ppm.

## Imported comparisons

The rechecked old employment-order spread ceiling in recession is 2.36927470 against 2.37. The old conditional loss scale margin is at least 0.001512733. The old bias inequalities clear by 17 and 37 billionths. The transferred-polynomial Euler tests clear by 16 and 17 billionths. Only the one-period matrix 54826, 18563, 63790, 19292 in billionths is inserted directly into the RMS proof.

The earlier thin comparisons include 2,500.48 and 2,500.91 against 2,500 squared ppm, 0.004224 in the stock reduction, 0.0044984 against 0.0045, and a corner slack of 2.6e-7. Those include calculations used for other results. Full inherited proofs and transcripts are in the earlier archive, shipped unpacked as `code/floor/previous/` of this package.
