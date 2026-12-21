# Combined bound from the population and stock drifts

Assume the stationary benchmark in bridge.md. Using the population drift in mid_mean/mean.md cell by cell gives the following ceilings. The rules $O,N$ are respectively the original and updated lower predictors defined in bridge.md.

| Quantity | Upper bound |
|---|---:|
| Mean capital | 40.552140555450 |
| Mean log capital | 3.700944064334 |
| Mean absolute log error of $N$, ppm | 1023.538578 |
| Mean absolute relative error of $N$, ppm | 1023.015 |
| Mean absolute log error of $O$, ppm | 1051.740446 |
| Mean absolute relative error of $O$, ppm | 1051.188 |

These results also bound the almost sure upper sample means. They use no prior bound on forecast accuracy or stock variance.

## Proof

Let $H_t$ here denote the population mean of $V_v(a)-R_i(K_t)u(a)/c$ from the Euler correction in mid_mean. Use the checked drift estimates before multiplying by the objective coefficient. For a stock cell $[h,h+1]/50$ and regime $i$, the integer $r_{hi}$ in the corresponding row of mid_mean/out means
$$
 E_t H_{t+1}-H_t\le r_{hi}/10^{10}.
$$
The potential and all those drift estimates are common to the four objectives below. Let $g_i$ be $k,\log k,\log(k/p_i^N(k))$ or $\log(k/p_i^O(k))$. Use a nonnegative multiplier $f$ and a pair of continuous piecewise linear functions $U_i$ on the grid of bridge.md. Each file gives the objective letter, then $f$ and the two rows of $U_i$ knot values in units of $10^{-12}$.

For every stock transition in the strip from bridge.md the exact test verifies
$$
 g_i(k)+f\,r_{hi}/10^{10}
 +\tfrac78 U_i(q)+\tfrac18 U_{1-i}(q)-U_i(k)\le A_i.
$$
Here $q=K_{t+1}$ is determined before the next regime is drawn. The left side bounds the objective plus the conditional expected increment of the bounded potential $f H_t+U_{i_t}(K_t)$. The expectation of that increment vanishes. It has zero limiting sample average by telescoping and the bounded martingale difference law. Thus the upper bound is $(A_B+A_G)/2$ by equal regime frequencies. For each prediction use the same log telescoping and relative-error argument as in bridge.md.

The test uses the same 56,524 strip vertex evaluations per file as in bridge.md. The only additional objective is $g_i(k)=\log k$. Use the upper log chord increased by $4\cdot10^{-8}$, since the linear interpolation loss is at most $.02^2/(8\cdot36^2)$. The drift estimate $r_{hi}$ is constant on the entire cell. No interpolation of population drifts across cells is needed.

| File | $10^{12}f$ | $10^{12}$ times the rounded-up mean bound |
|---|---:|---:|
| auxK.txt | 53299775835931 | 40552140555450 |
| auxX.txt | 1279241914434 | 3700944064334 |
| auxN.txt | 43464193774 | 1023538578 |
| auxO.txt | 43445008609 | 1051740446 |

Numerical linear programming supplied the candidate files. Acceptance uses integer and rational arithmetic only. First run **python3 floor.py** here and **sh run.sh** in mid_mean. Keep its file out. Return here and run **python3 joint.py**. Compare the transcript to joint.txt.
