# Margins for the household dynamics certificate

The exact integer comparisons, including equality checks, are in the accompanying verifiers. The preceding note's MARGINS.md remains applicable to the earlier results. Each table uses its own scale. Decimal thresholds are rational unless described as approximations.

## Root mean square certificate

| Quantity | Adjusted | Fitted |
|---|---:|---:|
| Stock subintervals per .02 | 12 | 8 |
| Initial saving subintervals before inserted knots | 320 | 224 |
| Upper score for previous B, divided by 10¹³ | 3.3173590709733 | 9.7408639666696 |
| Upper score for previous G, divided by 10¹³ | −0.7414923385622 | −5.7708773006678 |
| Stock allowance | 0.0085765604663 | 0.0209301357264 |
| Saving allowance | 0.0103939697266 | 0.0210040198502 |
| Upper mean in squared thousandths, rounded up | 1.3069038963985 | 2.0269274885775 |
| Slack to the printed integer ceiling in squared ppm | 1,832.1036015 | 848.5114225 |

The signed entries include bounded potential differences. Apply the average before the square root. The printed ceilings imply reductions of 26.53% and 30.30% against the respective preceding ceilings. The fitted ceiling divided by 3.4 lies between 418.815 and 418.825. Division by 3.366388 gives a number between 423.005 and 423.015. No lower-bound ratio is used for the adjusted rule.

## Continuum verification

- At stock knots the zero-saving value of D is in [0.0000117011121, 0.0000154325406]. The .02 stock interpolation charge from second derivative .0017 is below 0.0000001. The proof of the .001 slope bound uses a one-sided step of .15 inside the full stock range. Capital and all mesh successors lie inside the domain of the polynomial comparisons.
- The stock and saving bounds on negative curvature from calculus.py are at most 5,287 and 60,488 against allowances 5,300 and 61,000. Derivatives are used on smooth pieces. The loss and height labels and the choice of one common drift plane per rectangle handle changes of formula separately.
- At fixed stock the checker inserts vertices until differently labelled neighbors are within 10⁻¹¹. The initial grid rounds the saving cap upwards by at most 10⁻¹³ and node coordinates down by less than 10⁻¹³. Since the checked cap is below .37 by much more than a mesh unit (the true width is at most .36218790 and the stock extension at most .000125), the final spacing bound .37 divided by the subdivision count still holds.
- The retained job-loss line is within 10⁻¹⁰ of the upper maximum at a matching vertex. Upper-bound and kink comparisons are resolved to 10⁻¹⁰ and 2×10⁻¹⁰. In a short unmatched interval, moving saving by 10⁻¹¹ and height by at most 8×10⁻¹⁰ costs at most 1.8×10⁻⁶ per coordinate using the conservative score slope bounds. The total reserve is .0002. Spline sign and first- and second-difference inequalities are weak. The logarithm and production remainders are each charged one 10⁻¹³ unit before subsequent interval operations.
- The maximum corner range in the main table is .0448291684. The curvature proof uses .045, a slack of .0001708316. The absolute derivative of the stock-dependent part of a drift plane before applying f is below .037, giving the .074 difference test. The pointwise minimization over the 13 planes uses a common population potential.

## Household inputs

- The excess ceiling .366 exceeds the largest certified bound by .00381210. The continuation calculation uses .95 times .064 equal to .0608 against .06. The 120-step truncation ratio is below .000597, and the forecast-dependent loss construction uses the larger .0006. The minimum tilted coefficient .01300233 exceeds .013 by .00000233.
- The continuation supersolution slacks for B and G are at least .00005903195 and .00002153243. The reverse Euler comparison retains at least 65,583 and 36,570 billionths. Its uniform bounds are .038911 and .027084. The intercept .03853 exceeds .99 times .038911 by .00000811. The slopes used to propagate the lower continuation bound are below 5. The lower lines are rounded down in slope and up in intercept after the exact recursions.
- The .00001 gross return allowance in the job-loss slices leaves at least .000002 per unit of assets. Convex support, conditional ordering, CDF coupling, suffix extrema, coincident labels, tail slopes and asset multipliers permit ties. The main calculation uses the forecast-dependent loss planes plus the original one-period loss matrix. The additional static planes enter the example tests.
- The population calculation uses a .0000001 downward stock allowance against interpolation cost .000000065. Changing to the simpler normalized saving coordinate is charged .00000025 against a cost at most .00000023125. The first, continuation-adjusted first, intermediate and final table ranges are respectively .0432654524, .0415703720, .0444421522 and .0448291684. The polygon proof uses a .1 bound for that change of coordinates. Every table has 73,216 stored corner values.

## Aggregate processes

| Test | Initial | Intermediate | Main |
|---|---:|---:|---:|
| Period | 2,510 | 2,670 | 2,800 |
| Omitted mass upper, in 10⁻¹² | 42 | 44 | 45 |
| Drift lower before missing mass, in 10⁻¹⁰ | 2,666,743 | 703,022 | 326,774 |
| Earlier drift lower before missing mass, in 10⁻¹⁰ | 43,586,168 | 48,294,573 | 51,723,931 |
| Lower squared ppm | 1,450,370 | 1,363,456 | 1,300,153 |
| Margin over the corresponding integer square | 754 | 1,567 | 553 |

Both drift lower bounds deduct the missing mass using a lower bound of −1. The pointwise minimum slacks in all three runs, in units of 10⁻¹⁰, are 508387850 for the increment test, 10658020 for continuation, 38513 for the harmonic inequality and 36466434 for the reverse inequality. The stock coupling is charged .007. The stock-map chord and harmonic calculations use allowances specified in each PROOF.md. None of the aggregate processes is asserted to be a household equilibrium.
