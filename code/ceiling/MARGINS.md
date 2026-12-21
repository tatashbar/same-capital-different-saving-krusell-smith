# Numerical margins

All stated ceilings use outward rounding. The units of the aggregate test are squared thousandths of a log error. Multiply by one million to convert to squared ppm. The two signed maxima include changes of bounded functions.

| Aggregate comparison | Value |
|---|---:|
| Previous B maximum, cell 1812, substep 10 | 2.2593169893548 |
| Previous G maximum, cell 2020, substep 12 | −0.2976229998997 |
| Capital interpolation allowance | 0.0050877663432 |
| Saving interpolation allowance including ties | 0.0035163265307 |
| Upper mean after averaging and allowances | 0.9894510876015 |
| Upper mean in squared ppm | 989,451.0876015 |
| Slack to 995 ppm in squared ppm | 573.9123985 |
| Slack to 1,000 ppm in squared ppm | 10,548.9123985 |

An upper integer ceiling of 994 would require at most 988,036 squared ppm. The present computation warrants 995. The arithmetic check in proof/summary.py independently reconstructs the allowances and the conversion.

## Stock and saving comparisons

- The range is split into 704 stock cells of width .02, each divided into 12 subintervals. The admissible saving caps are strictly below the saving widths at every checked endpoint. Stocks used for the splines lie between 36 and 51. At zero excess saving, D at the stock knots lies in [0.0000117011121, 0.0000154325406] against (0.00001, 0.00002).
- The global stock derivative spread for drift planes is below .031. The plain terms lie in [−.009,.020], and the joint terms have absolute derivative at most .0108. This gives .0308 before rounding up. The smooth negative stock curvature is at most 5,345 against 5,600.
- Saving steps are bounded by 1/1,400 through .05, then 1.5/1,400. Curvature is at most 50,341 below the split and 21,457 above, against 52,000 and 23,000. Multiplication of the second bound by 2.25 is allowed. The stock and saving checks round the allowances up.
- The supplementary reserve .0002 covers rounding and changes of active labels. The adjacent saving vertices must have matching labels or distance at most 10⁻¹¹. The respective interval widths for extra loss, upper cap and comparison to the middle height are at most 1, 1 and 2 times 10⁻¹⁰. For ordinary grid evaluations a separate 75,000 units at scale 10¹³ covers the two coordinate roundings including f ≤ 500.
- The multiplier is 217.4829857. Coefficient, first-difference and second-difference restrictions are verified directly by check.cpp and summary.py. The two curvature-sensitive coefficient bounds are 2,100 and 1,300. Nonnegativity, spline and tail comparisons that are non-strict allow equality.

## Harmonic means and household restrictions

- The T spread is in [.0150611240,.0166128679] against (.015,.017). The largest T is at most 3.3462552155 against 3.4. The coefficient 7/(64 × 3.4) exceeds .032. The residual coefficient is at least 1 − .512 × .035 = .98208, against .982. The gap bound covers zero by continuity.
- All loss intercepts are nonpositive. The maximum possible slope of x is bounded by 1.196/.99 < 1.21, and the lower slope by 1/1.004 > .996. The job-loss comparison at .09 has slack at least .0000340824. The final calculation restores the extra loss planes for all saving, including above .09.
- The mesh has 457,600 values. The largest absolute first and mixed partials are .0604775892 and .0385525824, against .075 and .6. The two-coordinate conversion costs at most 2 × .075 × .000000185/.16 against .00000025. All 57,800 additional fine tests use the same household potential. Of these, 57,713 tighten their node.
- The joint table has 27,744 rows. Its largest corner range is .0060057192, and after refinement .0061414122, against .01. The change of coordinates has slack at least 1.875 × 10⁻⁹. The two price curvature bounds are .045727 and .008353 against .046 and .009. The joint penalty uses 1/1.004 − .996 = 1/62,750 of slack. The finer calculation improves 26,954 lower corners. The two tables price the same population and the identical quadratic potential.
- The finer asset tests subdivide the original saving polygons and repeat the quarter-asset distribution entries. The first asset and zero-cash exceptions, the slopes on the tail, all interpolated fee bounds and the support conditions on U are checked in the household programs. The 200-asset tail uses the extension only above the threshold 191. The original price, policy, tail, job-risk and continuation margins are recorded separately in previous/MARGINS.md and previous/prior/MARGINS.md.

The floor of 3.4 ppm is the rounded floor for the fitted rule. The earlier 1,424 ppm fitted ceiling divided by that floor lies strictly between 418.815 and 418.825. The fitted floor supplies no lower bound for the adjusted rule.
