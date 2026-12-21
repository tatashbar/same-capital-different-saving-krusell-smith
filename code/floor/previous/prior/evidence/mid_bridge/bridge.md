# From log capital to capital and one-quarter forecast errors

Assume the stationary zero-benefit log benchmark. Write $x=E\log K_t$ and $q=K_{t+1}$. Use the two proven lower predictors
$$
 p_i^O(k)=F_i(k)-V_i(k),\qquad p_i^N(k)=F_i(k)-H_i(k)
$$
from ks_path/forecast/forecast.md and wh_paired/transferred.md, respectively. These require the aggregate regime and mean stock alone. The result uses no restriction on the accuracy of a fitted forecast, the variance of capital, the intercepts or the distribution of household wealth beyond the stationary assumptions.

## Three upper bounds

For each witness below let $A$ and $\lambda$ be the displayed integers divided by $10^{12}$. Each row proves the corresponding inequality
$$
 \begin{aligned}
 K&:\qquad E K_t\le A+\lambda x,\\
 j\in\{N,O\}&:\qquad E\log(q/p^j_{i_t}(K_t))\le A+\lambda x.
 \end{aligned}
$$
The forecast logarithms are nonnegative, so the second expression is the mean absolute log error. Select the least upper bound separately for each objective. The numbers in the filenames only identify the point used in the numerical search. All rows hold over the entire stock range.

| File | Objective | $10^{12}\lambda$ | $10^{12}A$ |
|---|---|---:|---:|
| potK371006.txt | K | 43910615445286 | −121891131885802 |
| potN369962.txt | N | 34089160898 | −125125030127 |
| potN371006.txt | N | 33802929002 | −124064603501 |
| potO369962.txt | O | 34073383078 | −125038443712 |
| potO371006.txt | O | 33788087658 | −123981484701 |

If a log error has upper mean bound $a$, concavity of $1-\exp(-t)$ gives a mean absolute relative error bound of $1-\exp(-a)\le a-a^2/2+a^3/6$. The relative error here is $|1-p/q|$. These bounds concern absolute errors, with no root mean square conclusion.

## Drift proof

For the capital objective set $g_i(k)=k$. For a forecast use $g_i(k)=\log k-\log p_i(k)$. Its expected value equals the expected log error by stationarity. Each file contains an objective letter and scaled slope followed by two lines giving the potential $U_i$ in recession and expansion. The potential values are scaled by $10^{12}$, at knots from 36.22 through 50.90 in steps of .02. Interpolate linearly. There is no monotonicity requirement.

For every feasible transition the program bounds
$$
 g_i(k)-\lambda\log k+\tfrac78 U_i(q)+\tfrac18 U_{1-i}(q)-U_i(k)\le A_i.
$$
The next stock is known before the next regime is drawn. Thus the last three terms have mean zero by the transition law and stationarity. Equal regime probabilities give the result with $A$ rounding $(A_B+A_G)/2$ upward. The same bound applies to sample limits with the sample log mean substituted. The realized potential differences telescope and the remaining bounded martingale differences have vanishing sample average almost surely. For log errors the extra log stock difference telescopes as well. The slopes are positive, so a limsup on the mean log stock suffices throughout.

## Exact continuum check

Consider any cell $[l,h]$ of width .02. In regime $i$ let $d_i$ be the cell's upper jump from ks_path/forecast/forecast.csv. Throughout the cell
$$
 p_i^N(k)\le q\le k+d_i.
$$
Both predictor derivatives are positive and at most one, and both second derivatives have magnitude below $.0013$ by the polynomial bounds in their source proofs. For the newer predictor this follows from $|H_i''|<.0005$ and $|F_i''|\le.36(.64)(.11)/36$. Both predictors exceed 36 throughout these cells. Hence $|(\log(k/p_i(k)))''|<2/36^2+.0013/36<.0016$.

Lower-bound $p_i^N$ by the chord between directed lower endpoint evaluations minus $10^{-7}$. This covers $.0013(.02)^2/8$. Upper-bound log growth $g_i$ by the chord through upper endpoint values plus $.0016(.02)^2/8$. For capital, the chord is exact. The other term $-\lambda\log k$ is convex, so the chord through upper values bounds it from above as well. For logarithms use $\log k=5\log 2+\log(k/32)$, rounding the first twelve terms for each logarithm as in ix_moments/moments.md. Rounding the total sum down to units of $10^{-12}$ gives a lower bound. Adding two units gives an upper bound because the combined tail is at most $12/(25\cdot 3^{25}(1-1/9))<10^{-12}$. Production evaluations use integer 25th roots as in ks_path/forecast/common.py.

Scale both capital coordinates by 50. The resulting strip in each current cell has affine lower and upper boundaries. Intersect it with each horizontal next-capital cell to obtain polygons. The comparison with the chord replacements is affine on each polygon, so checking vertices suffices. The program covers the two sloping boundaries at the ends of the current cell whenever they lie in the successor range. For every horizontal integer line that intersects the strip it also checks the left and right endpoints of the intersection. These cover all vertices, including corners from clipping to the stock range. For each file the program checks 56,524 points with multiplicities. The potential search used floating point. The proof verifies the saved integers independently of that search.

## Unconditional household cash curves

The independent calculation in floor.py supplies the household table consumed by mid_mean. At stock labels $n=36,36.005,\ldots,50.90$ use successor label $J_i(n)$ obtained by rounding $p_i^N(n)$ down to the grid, using a downward production bound and capping at the highest label. If the actual stock is at least $n$, monotonicity on $[36,53]$ gives
$$
 q\ge p_i^N(K)\ge p_i^N(n)\ge J_i(n).
$$
This uses the transfer theorem only at actual histories. In particular the calculation for labels below 36.23 does not assume an equilibrium at those labels.

The implementation in wh_upper/solve.cpp is a lower Euler induction here. Initialize every curve to $.01x$. At each update use child returns rounded up and wages down at the chosen successor floor and the previous lower curves there. This bounds Euler consumption from below by concavity through zero, exactly as in ks_path/forecast/forecast.md. A consumption lower ordinate $u$ at saving $s$ gives a lower point $(s+u,u)$ by the unit cash Lipschitz bound. Chords between retained points are lower bounds by concavity. Extension at slope $.01$ is valid by the household minimum slope. The saving knots and price rounding are those of forecast.md. For 700 steps use every twelfth label, for 300 every fourth, and for 250 all labels. Round successors down again to an available label at each coarse step. At refinement the curve copied from the closest old label at or below the new one is still valid. This proves the lower bound after every update, without a convergence test, stock error allowance or stationarity assumption about any fitted rule. Export every fourth stock label, with four joint states per label.

## Substitution and reproduction

For $x\le3.710060$ the capital bound gives $E K\le41.019887$. At this log-mean ceiling, using the unrounded capital bound in ks_path/forecast/mean.md and the row at 41.100 of mid_formula/mean.md gives the first numeric column. The other columns use the log-mean witnesses directly. All are mean absolute errors in parts per million.

| Rule | Log via capital mean | Log directly | Relative directly |
|---|---:|---:|---:|
| Original | 1598.299 | 1374.348 | 1373.404 |
| Updated | 1480.428 | 1346.292 | 1345.386 |

With the sharper log-mean ceiling $x\le3.705587$, the capital bound becomes $E K\le40.823474$. Repeating the same substitutions gives the following values.

| Rule | Log via capital mean | Log directly | Relative directly |
|---|---:|---:|---:|
| Original | 1422.510 | 1223.214 | 1222.466 |
| Updated | 1319.623 | 1195.091 | 1194.377 |

At $x\le3.701534$ the bridge gives $E K\le40.645505$, and upper log errors of 1085.343 and 1057.158 ppm for the original and updated rules. See joint.md for tighter bounds obtained by applying the population drift directly.

The updated rule has log and relative MAE below 1000 ppm if $x\le3.699857280$. This is an implication, not an independently established mean bound. See mid_mean for established bounds on $x$. All statements remain valid for limiting empirical moments.

Run **python3 floor.py** to generate cash.dat for mid_mean, then **sha256sum -c floor.sha** to compare with the checked table. The floor calculation requires g++ with OpenMP and undefined behavior sanitizer. Run **python3 report.py** and compare with checked.txt for the drift and substitution tests. These tests need only Python 3 and the sibling source directories. The files containing the potentials are inputs to the proof, so the numerical search need not be rerun.
