# Independent calculations for the shorter test in now_map

The standalone payroll script short.py uses the method in the last section of finite.md. It uses capital ceilings in thousandths, the upper expansion label 43.31, and successor ceilings obtained by rounding $.966k+.034 l$ and $.961k+.039(43.31)$ up to the next grid point. Here $l$ is the starting label in the table. The recession exponent is at most .966 and the expansion exponent at least .961. These comparisons require the corresponding displaced targets to be at most $l$ and 43.31. Each grid value bounds 2,000 future terms only. The remaining terms total at most .02 as in finite.md.

| Recession wage floor evaluated at | Starting label | Upper employed payroll | Lower $99 y_B$ minus payroll before tail | Maximum payroll over grid |
|---:|---:|---:|---:|---:|
|36.23|36.61|244.1564725|9.6323243|269.2641774|
|36.59|36.91|247.1787778|7.5149879|271.2048218|
|36.89|37.11|249.2158200|6.2277420|272.5150212|

With $\eta=.00017$ and $K\le37.11$, the saving lower bound is $(1+\eta)a$ plus .06 if employed, minus 3 if unemployed. The script floors wealth to seven decimals after each of 9,600 employed recession updates from zero. The result $1451.7811606$ exceeds $.246/\eta+4$. This group has mass at least $.9\cdot 2^{-640}$. Subsequent unemployment stays at most .10 when following all group members through continued recession. The expected additive loss is therefore at most $.30-.9(.06)=.246$. The excess above $.246/\eta$ more than doubles every 4,080 decisions. After 644 blocks the group alone holds more than 57.6 units of capital. The horizon before padding is $400+9600+644\cdot4080+2000=2639520$. Run python3 short.py and compare to short.txt.

## An independent household calculation

The script now_map/second.py builds its own labels, prices and asset grid, compiles cash.cpp, and independently evaluates the terminal wealth bounds. The C++ program keeps every savings knot, with the cash coordinate stored implicitly. It updates each parent directly from its children. This avoids constructing a concave hull.

Let $s>0$ be an asset knot. Suppose the child consumption function is bounded below by a schedule of chords in cash. The ratio $R/c(Rs+ey)$ increases weakly in $R$ because $c$ is nonnegative, concave and increasing. Indeed, for $R_2>R_1$, concavity gives $c(R_1s+ey)\ge (R_1/R_2)c(R_2s+ey)$. The ratio decreases weakly in $y$. Thus use the upper return and lower earnings in each joint outcome, then round cash down and evaluate the lower schedule. Every stored schedule is increasing. Its tail uses slope .01 by the secant bound of existence.md.

With prices and consumption in units of $1/D$, $D=10^8$, the program rounds each ratio up in units of $1/U$, $U=10^{13}$. The transition weights are formed by multiplying the aggregate weights $7,1$ by the conditional employment weights with denominator 1,440. Let $A$ be the sum of the rounded integer ratios times these weights, which total 11,520. Then $d=\lfloor 11520\cdot100DU/(99A)\rfloor/D$ bounds the household Euler value $J(s)$ from below. At cash $s+d$, optimal saving is at most $s$ because $s+J(s)\ge s+d$ and the root function increases. Hence consumption is at least $d$. Chords through these points and the origin lie below true consumption by concavity. For the initial schedule $d=\lfloor Ds/99\rfloor/D$ is valid by $.01(s+d)\ge d$. Iteration first uses the common floor label alone for 900 updates, then all valid labels.

Signed 128-bit arithmetic is used for the ratio, sum, final quotient and interpolation. For example a rounded ratio is at most $2DU+1$ because the integer consumption is positive. Its weighted sum is at most $11520(2DU+1)$, and $11520\cdot100DU<10^{28}$. The input checks keep relevant cash and consumption coordinates below $2\cdot10^{13}$ in integer units. The independent script also runs with signed overflow checks enabled.

## Another test of the payroll bound in now_free

Run python3 indirect.py and compare to indirect.txt. The scalar calculations use integer Newton steps as in second.py. For the same labels and upper updates as now_free, sum 3,000 terms directly, using pay divided by $y_B(m)$ rounded up at scale $10^7$ and returns rounded down at scale $10^8$. Throughout the grid normalized pay is below 2 and the return exceeds 1.005. Thus the discounted remainder is at most $400/(1.005)^{3000}<.001$. Including this allowance, the initial employed upper bound is 98.9248341 and the grid maximum is 111.6600408. This check is independent of the supersolution in now_free.
