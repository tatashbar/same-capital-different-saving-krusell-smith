# A limit of the aggregate tests for the fitted rule

**Result.** There is a stationary ergodic aggregate process with root mean squared log error strictly greater than **1,204 ppm** for the fitted rule, satisfying the tests specified below. The same lower bound holds almost surely for time RMS. No implementation by households is asserted. This result concerns the fitted coefficients alone and leaves open whether a different stock-only rule can reach 1,000 ppm using these restrictions.

## Aggregate tests

Write $Q_{ii}=7/8$, $Q_{i,1-i}=1/8$, with recession indexed by 0. Use the production $F_j$, discounted gross return $\rho_j$, consumption polynomial $H_j$ and predictor $p_j=F_j-H_j$ from the preceding ceiling note. At a node with current regime $j$ and stock $k$, the next stock $q$ is known before tomorrow's draw. Consumption is $C=F_j(k)-q$, excess saving is $d=q-p_j(k)$ and $Z=d+.84Z'_j+.10Z'_{1-j}$ in the notation of the future-excess result. The following restrictions hold.

* The public state has no new innovations except the prescribed regime draws. Capital is strictly between 36.24 and 50.30, excess saving is at least .0002 and increments satisfy both prior/barrier/forecast.csv and prior/lower/improved.csv. Both credit/credit.csv and credit/tilt.csv hold. Mean capital is below 40.45672 and mean log capital lies between 3.670900481 and 3.68947139.
* For each child regime $v$, take $\ell_{jv}$ to be the maximum of the earlier job-loss floor, every applicable losses/loss.txt row and every applicable losses/gain_loss.txt row at $(q,d',Z')$. The earlier floor matrix in billionths has rows $(54826,18563)$ and $(63790,19292)$. Then
$$
 C\le\Big(\sum_v Q_{jv}\rho_v(q)/(C'_v-\ell_{jv})\Big)^{-1},\qquad
 \sum_vQ_{jv}C'_v/\rho_v(q)-C\le L_j(q).
$$
Here $L$ uses all applicable rows of resets/checked.txt. The first inequality also gives the corresponding arithmetic upper bound on current consumption.
* The pointwise minimum of the 26 pre-shock drift bounds from weighted/upper.txt and weighted/zupper.txt, including the repeated-regime charge, has strictly positive stationary expectation. The minimum over all earlier prior/extension/inherited.txt bounds separately has strictly positive expectation. These tests include minima over applicable cells. The tests use only the resulting aggregate expectation restrictions. They impose no household representation of a potential.

## Construction

Use a public deterministic clock of period 2,510. Begin a list at .0002. While the last entry $x$ is below .19, append the smaller of .19 and the following value, rounded down at scale $10^{10}$.

* Below .105 use $1.036x$.
* From .105 to below .13 use $x+.003$.
* From .13 to below .145 use $x+.002$.
* Above or at .145 use $x+.0007$.

Append 120 copies of .19. Until the last value returns to .0002, append $\max(.0002,1.05x-.021)$ rounded down at the same scale. Prepend copies of .0002 to reach the period. At phase $t$ let $d_t$ be the list entry, $q=p_j(k)+d_t$ and $C=H_j(k)-d_t$. In particular, the true process uses continuous capital without numerical rounding. The slow final rise allows time for the minimum possible capital to increase before the peak. The descent respects the reverse Euler restriction.

Each stock map sends the whole interval strictly into itself and has derivative between zero and .969, as verified below. Taking the limit from the infinite past therefore gives a stationary process when the clock is uniform and independent of the stationary two-sided regime chain. The product is ergodic because the regime shift through a full period is mixing and the clock visits all phases. The infinite-past limit is measurable in this product. This proves the asserted time-average interpretation. The future-excess variable is phase-dependent alone, with $Z_t=d_t+.94Z_{t+1}$. It is at most $.19/.06<4$. Starting at 4, the code iterates backward for two periods, rounding up, and retains the second pass. The stored bounds also form a cyclic supersolution.

## Pointwise verification

All fixed-point numbers in the verifier have scale $S=10^{10}$ unless explicitly converted. Production uses the lower endpoint of a $10^{-14}$ bracket checked by integer 25th powers. At .02 stock knots $p$ and $\rho$ are bracketed by their stored integer and two units above it. The polynomial $H$ is bracketed by its stored integer and one unit above it. Coefficient sums give $2<H<4$, $.039<H'<.048$, $|H''|<.0005$ and $|H_0-H_1|<.03$. Production derivatives give $|F''|<.0008$, $|p''|<.0013$, $.99<\rho<1.004$, $|\rho'|<.0008$, $|\rho''|<.000037$. The knot derivative checks in generate.py place $p'$ between .90 and .9689 up to $10^{-14}$, so interpolation of this bound by the second derivative gives the claimed contraction. Also $p_0<p_1$ since the output difference exceeds .03. Global inclusion follows from the two extreme knot tests.

The stock range starts as the full interval 550 steps before phase zero. Each step updates the endpoints by the corresponding extreme stock maps, using a chord for $p$ with 700 units charged in each direction. The second derivative bound costs at most $.0013(.02)^2/8$, leaving room for knot and interpolation rounding. For every closed cell intersecting this range, check the increment ceilings at the left endpoint using $p'<1$, and test both credit inequalities with the upper value of $Z$.

Within a current cell and regime, enclose the successor range by monotonicity. Use the maximum loss over that range for each child, and the minimum reverse bound over it. All slopes on $Z'$ are nonnegative. At both current endpoints compute conservative bounds on the two Euler expressions. Chord evaluation at the lower approximation to $q$ uses 300 units of allowance for $H$ and 30 for $\rho$. These cover the second derivative interpolation costs $250$ and $18.5$ units, the two-unit error in $q$, and all knot and chord rounding. The inverse harmonic sum is rounded up before inversion, and the arithmetic sum for the reverse test is rounded up.

To pass between endpoints freeze the chosen loss constants throughout the cell. For $V_v=(H_v-d'-\ell_{jv})/\rho_v$ as a function of successor stock, the quotient rule gives $|V'_v|<.06$ and $|V''_v|<.001$. The checked lower bound on the numerator is 2.3, and all losses are below .05. For $J=(\sum_v Q_{jv}/V_v)^{-1}$, set $\theta_v=Q_{jv}(J/V_v)^2$. The ratio of largest to smallest $V_v$ is below $(1+.08/2.3)1.004/.99$, so the relative variance bound on $1/V_v$ gives $\sum_v\theta_v<1.1$. Thus $|J'|<.066$ and
$$
 J''=\sum_v\theta_v V''_v+2(J')^2/J-2\sum_v\theta_v(V'_v)^2/V_v.
$$
Since $J,V_v>2.2$, $|J''|<.0087$. Composing with $p_j+d_t$ and subtracting $H_j-d_t$ gives a second derivative below .01 in absolute value. This also holds for the simpler arithmetic expression with zero losses. The verifier deducts $.01(.02)^2/8$, or 5,000 units, from both margins.

## Stationary averages

An auxiliary process starts at stock 39 with equal probabilities of both previous regimes 550 steps before phase zero. Use the true regime draws, but evaluate the stock map with the interpolated $p$ and round to the nearest $1/2500$. Throughout the measured period the true and auxiliary stocks differ by less than
$$
 15(.969)^{550}+(.0002+.00000007)/.031 < .007.
$$
Thus, at each auxiliary grid point use all current cells meeting both its .007 neighborhood and the previously verified support interval. Use endpoint log bounds, and for drift and squared error take the minimum of their lower bounds. Knot log values use $5\log 2+\log(k/32)$ with the first 15 odd terms of the atanh series. The tail is bounded by $6(2/31)3^{-31}(9/8)<10^{-10}$. The upper report includes rounding allowances.

For either branch the drift coordinate is $d_t/(k+b_j-p_j(k))$ with denominator increasing. The code bounds it at both endpoints, then successively minimizes affine interpolation over each coordinate interval. The consumption correction uses the adverse endpoint, with one extra unit for signed division. The repeated-regime charge uses the upper $Z_t$ and rounds up.

The fitted rule is $f_j(k)=k(k_{*,j}/k)^{a_j}$ with $(k_{*,0},k_{*,1})=(36.61,42.46)$ and $(a_0,a_1)=(.035,.037)$. Exact thousandth powers certify upper knot bounds on $f_j-p_j$. Floating point only proposes candidates. Since $|f_j''|<.0013$, the larger endpoint bound plus 1,500 units suffices everywhere in the cell. Subtract this from $d_t$ and take the positive part. Divide by the maximum $q$ on the cell to lower-bound the absolute log error, round down in ppm, square and average over the two draws.

Initial auxiliary mass is $2^{59}$. Rounding each transition flow down gives subprobability bounds by nonnegative linearity. Missing mass is at most $42\cdot10^{-12}$ after averaging. Drift lower values are checked above or equal to $-1$, so this much is deducted from each reported lower mean. Use 51 and 4 times the missing mass for the upper means and .007 for the stock coupling. The resulting bounds include $39.749<EK<39.764$, $3.68149<E\log K<3.68235$, weighted drift above .0002666 and earlier drift above .004358. The nonnegative error requires no missing-mass deduction. Its verified lower mean is **1,450,370 squared ppm**, above $1204^2$.

Run `sh run.sh /path/to/KS_Dynamics` with Python 3 and a C++17 compiler supporting signed 128-bit integers and undefined-behavior trapping. The script regenerates the exact inputs, runs the verifier in a temporary directory and compares every output with checked.txt.
