# Extending the wage ceiling to 328 above bad fixed stock 36.60

In the model of the two household appendices assume an exact continuous forecasting pair on stationary capital support in $[36.23,43.65]$. Assume the future payroll values in both regimes are at most 328. Take the least bad fixed stock $b<k_*$ with $b\ge36.60$. Also suppose $b-m\le.009$ for $m$ the minimum capital. This last condition follows for interval support from the minimum-predecessor argument. We exclude this case by the following two tests.

| Test | Bad stock | Support lower bound used | $H_B$ lower bound | $H_G$ lower bound |
|---|---|---:|---:|---:|
| Middle | 36.60–37.00 | 36.58 | 231.5 | 233.3 |
| High | 37.00–37.40 | 36.95 | 232.8 | 234.6 |

Since $m\ge b-.009$ the indicated lower capital bounds are valid. The cubic wage lower bounds at 36.58 are at least 231.527174 and 233.380889. At 36.95 the values are at least 232.831155 and 234.683532. Use monotonicity for higher stocks.

Follow the ceiling-310 argument in wages.md and its upper-range version with the grids below. The file t328 in each directory differs from the other. Each uses 460 cash knots and 21 levels equally spaced from its regime floor to 328. For the stock knots use six equally spaced points from the stated support lower bound to 43.65. Thus the upper payroll correction is $.012(\Delta k)^2/8$, where $\Delta k$ is one fifth of the stock interval length. Each test in check.cpp uses $2646$ triples. Each household surface was fitted numerically and accepted by integer comparisons.

Use the 40 successive $.01$ stock cells in each range. The group of the largest asset $A$ in the invariant bad population determines the local lower wage values in both regimes. Iterate the bad Euler step 68 times with the good floors fixed, exactly as in wages.md.

## Which largest assets are covered?

The lower bound replacing $A$ in the local payroll inequality is given below. Here $k$ is the left endpoint of the cell. The number $n$ is the last asset knot for the potential. In the high test retain the original saving grid through 120. In the middle test extend the $.05$ part of that grid through 176.

| Test | Group | Largest asset | Lower bound used | $n$ | Tail |
|---|---:|---|---:|---:|---|
| Middle | 0 | $A<90$ | $k$ | 90 | No |
| Middle | 1 | $90\le A<125$ | 90 | 125 | No |
| Middle | 2 | $125\le A<160$ | 125 | 160 | No |
| Middle | 3 | $160\le A$ | 160 | 100 | Yes |
| High | 0 | $A<100$ | $k$ | 100 | No |
| High | 1 | $100\le A$ | 100 | 100 | Yes |

For each group without a tail, choose the anchor $i$ recorded in potentials. The code checks $i<A\le n$ by comparing with the lower endpoint of the group (with 36 as a strict lower bound in group 0). At the anchor $u_1(i)\ge i$ is the employed saving upper bound. Convexity and $s_1(A)\le A$ bound actual employed saving up to $A$ by the chord from $(i,u_1(i))$ to $(A,A)$ on $[i,A]$. The chord to $(n,n)$ is higher or equal there. Use it through $n$ in the certificate, retaining the earlier knots through $i$. Only the part through $A$ needs to dominate actual saving. The unemployed envelope is unchanged.

For the groups with a tail, at $A$ use
$$
 s_1(A)-s_0(A)\ge.99y_B(b)+99R_B(b)-u_0(100)-3.283 .
$$
The last term equals $(328+.30)/100$. The right side exceeds 1.62 in the middle range and 1.63 in the high range. Use these negative offsets for unemployed saving above 100, and the nonnegative employed offset $d$ specified by the witness. The tests verify the offsets at 100. At $A$ they follow from the gap estimate and $s_1(A)\le A$. Interpolate by convexity.

In each file potentials, the row specifies the left and right band endpoints in hundredths, group number, anchor or placeholder and $d$ scaled by $10^5$. The remaining integers use scale $10^7$ and give $n+1$ potential values in each employment state, the two terminal slopes, quadratic coefficient and one unused value. All asset knots are integers. Test the drift by linear interpolation through $n$ and for the two tail groups use the quadratic extension from 100, as in Section 4 of wages.md.

## Margins

Each entry is a lower bound on the band's left stock endpoint less the upper bound on mean stock obtained by integrating the drift. Positive entries exclude every band.

| Middle range | Group 0 | Group 1 | Group 2 | Group 3 |
|---|---:|---:|---:|---:|
|36.60–36.70|1.390345|.635971|1.713706|3.345101|
|36.70–36.80|1.503818|.430666|1.206095|2.560344|
|36.80–36.90|1.615871|.235210|.689675|1.733435|
|36.90–36.95|1.744039|.201857|.480050|1.353246|
|36.95–37.00|1.799115|.105537|.220199|.911266|

In the high range group 0 uses one band from 37.00 to 37.40 with margin 2.280465. The margins for group 1 are below.

| High range | Group 1 |
|---|---:|
|37.00–37.10|.951098|
|37.10–37.20|.710743|
|37.20–37.30|.471028|
|37.30–37.35|.419599|
|37.35–37.40|.320901|

Run **sh run.sh** separately in middle and high. The minimum policy slacks in units of $10^{-12}$ are 7394 and 4530, respectively. The verifier compares against the local verified.txt. Keep each set of witnesses in its own directory.
