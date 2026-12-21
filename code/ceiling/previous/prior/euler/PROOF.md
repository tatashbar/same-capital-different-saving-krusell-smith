# The joint shock and the drift of household wealth

## Conclusion and inputs

In every strictly stationary sequential equilibrium of the benchmark specification, with the prescribed joint shocks, exact employment flows at the level of personal histories, no other aggregate shocks, positive finite aggregate capital and finite-value household optimization, the stationary expectation and almost sure upper sample mean of log capital are at most **3.689471392765**. Including the population and continuation tree in the public state is allowed. No ergodicity of the wealth distribution is required. The stronger object for use in other estimates is the conditional drift bound in *drift.txt*. Its regime index is the **previous** regime.

The inherited inputs are the stock bounds $36.23<K\le 50.9$, the forecast.csv increment ceilings of ks_path/forecast, the increasing concave household cash policies with all slopes in $[.01,1]$, and the consumption ceilings $H_i$ and lower stock forecasts $p_i=F_i-H_i$ of wh_paired/transferred. In particular $0<p_i'<1$ and $|p_i''|<.0013$ on the working range. The additional input is the lower-policy calculation on the $K^8$ scale in this package, whose exported file is cash.dat. The drift calculation does not assume the earlier mean bound. All prices, $F,R,y$, the four-state transition $P$ and the aggregate transition $Q$ are as in the benchmark specification. States are ordered BU, BE, GU, GE, and the discount factor is $\beta=.99$.

## Lemma 1. Integrate shocks before maximizing over assets

Index the pre-shock node by the previous regime $i$ and the stock $K$ available today. At this node the previous joint type $v=(i,e)$ and the assets $a$ chosen yesterday are known for each household. Today’s joint type will be $w=(j,b)$. Write $s_w$ for the household’s saving in that branch and $c_w=R_j(K)a+b y_j(K)-s_w$. Asset and consumption choices are evaluated at the actual continuation tree.

Take the functions $V_v,u$ in household.txt. Rows are integer assets 0 through 100, four potentials followed by $u$, in units $10^{-8}$. Use affine interpolation. Continue the potentials with slope one beyond 100. The slopes on all other pieces are checked in $[0,1]$. The checker verifies $u\ge0$ and $u(0)=0$, with $u$ zero from 95 onward. Define the population potential at this node by integrating
$$
 V_v(a)-\sum_w P_{vw} R_j(K)u(a)/c_w.
$$
It has uniformly bounded absolute population mean by the slope bound on $V$, finite mean assets, $u(a)=O(a)$ and $c_w\ge .01 R_j(K)a$. Positive cash implies positive saving since zero saving gives positive probability of zero consumption after a job loss. Zero consumption has zero mass under finite-value optimization. Equivalently, exact positive unemployment flows prevent any positive mass of zero savers. The Euler equalities therefore apply almost everywhere.

Conditional on branch $w$, expected $R' /c'$ for that household equals $1/(\beta c_w)$. The factor $u(s_w)$ is already known. The conditional expected increase in population potential to tomorrow’s pre-shock node is thus the population integral of
$$
 D_v(a)=\sum_w P_{vw}\left[V_w(s_w)+
 \frac{R_j(K)u(a)-u(s_w)/\beta}{R_j(K)a+b y_j(K)-s_w}\right]-V_v(a).
$$
This step uses exact flows, including the asset composition of each flow. All four terms are evaluated at the **same asset** $a$. The distribution over which this is integrated consists of yesterday’s two employment groups, of masses $(.10,.90)$ in B and $(.04,.96)$ in G, with overall mean assets $K$.

The file drift.txt contains $h,i,r$ with $1811\le h\le2544$, $i=0,1$. On $h/50\le K\le(h+1)/50$ the conditional expected increase is at most $r/10^{10}$. Lemmas 2 and 3 establish this assertion. Consequently these cell bounds have nonnegative stationary mean and almost surely nonnegative lower limiting sample mean. Indeed the actual changes telescope, and the differences from their conditional means are bounded martingale differences. The potential is indexed by the entire pre-shock history, so no Markov assumption on capital is needed.

## Lemma 2. Two-sided polygons for feasible saving

At a stock cell let $x^+(a)=r a+b y^+$, $x^-(a)=l a+b y^-$, with upper and lower prices from the monotone endpoints. Prices use the rational 25th-root test in conditioned.py. For integer $n$ let $g_n=x^+(n)-L(x^+(n))$ where $L$ is a lower policy for all stocks in the cell. Compute the lower cash value at the two adjacent tenth-stock knots by downward interpolation of the exported ordinates. The stock cell lies in that same tenth. Minimize the interpolation in $K^8$ over the two stock-cell endpoints and round downward. This gives $L$ by the lower-policy theorem in this package. True saving is nondecreasing in cash and convex in assets, hence the chord of the $g_n$ bounds it above.

Here are details of the upper policies used for the other side. The kernel tangent.cpp is also used for the wealth-distribution estimates. At each stock ceiling select a successor ceiling for the current regime from forecast.csv by maximizing the clipped upper endpoint plus the certified increment over all relevant cells, rounding to a covering ceiling or using the global ceiling. At a successor, every line $m x+d$ above a child cash policy gives
$$
 c'(R's+b'y')/R' \le m s+(m b' y^++d)/R^-,
$$
where $y^+$ and $R^-$ use the successor ceiling. For a trial saving pick any one such line per child. With positive upper lines $z_w(s)$ on the right, and nonnegative trial weights $\alpha_w$ of positive total weight, Cauchy–Schwarz bounds the Euler ordinate above by
$$
 \frac{\sum_w P_{vw}\alpha_w^2 z_w(s)}
 {\beta(\sum_w P_{vw}\alpha_w)^2}.
$$
The inequality holds at **every** saving with the chosen weights fixed. Trial savings and rounded inverse weights select lines only. At least one weight equals 100000, and all transition probabilities are positive. Round the slope and intercept upward to $U,V$. Substituting $s=x-c$ yields the upper cash line $(U x+V)/(1+U)$, again rounding each coefficient up. One may retain any subset of valid lines including the budget line. Starting at that line, the kernel makes 750 global updates then 100 updates using all stock ceilings, with a descending grid in steps of .05 from 50.9 covering stocks through 36.23. Every retained line is valid at every cash for that ceiling. No convergence assertion enters.

Let $U_b(x)$ denote the resulting upper policy for the relevant type and a covering ceiling. Form raw lower knot values $d_n=x^-(n)-U_b(x^+(n+1))$. Replace all values through one knot past the last negative value by zero, also setting $d_0=0$ if there are no negatives. On $[n,n+1]$ with both final knots zero use nonnegative saving. Otherwise the left raw value was nonnegative. Both retained endpoint values are bounded above by the corresponding endpoint of the affine function $x^-(a)-c_w(x^+(n+1))$, writing $c_w(\cdot)$ here for the actual cash policy. This follows by monotonicity of true consumption and the upper property at each queried cash. That affine function lies below actual saving throughout. Joining the lower and upper knots now encloses every true choice on $0\le a\le100$.

## Lemma 3. Exact verification on the polygons and tail

The code polygon.cpp extends the edge comparison in mid_mean/alt. Use $r$ in the numerator because $u\ge0$. Substitute either $x^+(a)-s$ or $x^-(a)-s$ for the denominator and check both. This bounds both signs of the numerator. Positivity at every vertex is checked except at a zero-cash origin, where the numerator also vanishes. On each asset strip cut the polygon at every integer saving. With any affine function of $a$ subtracted, each branch expression is $D+N/c$ with all three inputs affine. Along a fixed positive $c$ it is affine, so a bound on every boundary edge suffices. The kernel covers both verticals, the two sloping edges split at savings knots, and each interior horizontal cut between its intersections. The two bounding chords are checked nondecreasing and ordered.

For endpoints $0,1$ of an edge use $H_k=D_k+N_k/c_k$, assigning $D_k$ at a zero-cash endpoint. Multiplying the desired bound by cash, the remaining condition at parameter $t$ is
$$
 (1-t)c_0(M-H_0)+t c_1(M-H_1)
 \ge t(1-t)(D_1-D_0)(c_0-c_1).
$$
At zero cash its endpoint product is zero. The code scales quantities by $10^8$, rounds cash down, and rounds $D,N/c$ separately up. Write $d_k,c_k,h_k$ now for their rounded counterparts, $h_k$ the sum of the latter two upward evaluations. Sort by descending rounded cash and in ties by ascending rounded $D$. Then $L=(d_1-d_0+1)(c_0-c_1+1)$ bounds the right product if positive, and a nonpositive $L$ permits dropping it. For tied rounded cash the absolute true cash gap is below one unit, giving the same bound. For $M\ge\max h_k$ set $x=c_0(M-h_0)$, $y=c_1(M-h_1)$. The sufficient test is $L\le x+y$ or $(L-x-y)^2\le4xy$, since $x/t+y/(1-t)\ge(\sqrt x+\sqrt y)^2$. Integer bisection finds a passing value. All rational comparisons use signed integers and the rerun enables the undefined-behavior sanitizer. No unverified numerical optimization enters this test.

First compute a bound $B_{wn}$ on each vertical for the branch expression inside the square brackets of Lemma 1. Then subtract the chord between $B_{wn}$ and $B_{w,n+1}$ and bound the residual on every cut polygon of that strip as just described, giving $E_{wn}$. Thus, for each previous type $v$, the sum of the chords plus these residuals weighted by $P_{vw}$, less $V_v(a)$, bounds $D_v(a)$. Add $t_0 a$ and maximize at the two endpoints, giving $M_{vn}$. Here $t_0$ rounds down the conditional mean of $1-.99 r_j$ over $Q_{ij}$, with an initial downward rounding per regime. For any $t\le t_0$, $M_{vn}+(t-t_0)n$ then bounds $D_v(a)+ta$.

For $a\ge100$ the numerator term is nonpositive and vanishes at the upper checking vertex $g_{100}\ge95$. True saving is at most $g_{100}+.99r_j(a-100)$, and the future potential is nondecreasing and 1-Lipschitz. The current potential increases at slope one. Consequently the same upper at 100 including $ta$ covers the whole unbounded tail. Average the two type maxima at the previous job shares and subtract the smaller of $t h/50$ and $t(h+1)/50$ using the mean-asset identity. Minimize this verified bound over the tested $t$ values. This proves the interpretation of drift.txt. The search grid for $t$ starts at $t_0$ and decreases by 300 integer units for a total decrease of at most 500000 units.

## Lemma 4. A bound for mean log stock

The first entry of stock.txt gives a positive multiplier $f$ in trillionths. The triples $(b,c_0,c_1)$ specify
$$
 \phi_i(K)=10^{-12}\sum c_i(b/8-K)_+^2.
$$
Each potential is convex and nonincreasing. At a pre-shock node add to $\log K$ the drift bound times $f$ and the upper bound $\sum_jQ_{ij}\phi_j(p_j(K))-\phi_i(K)$ for the drift of the stock potential. This upper bounds the log plus the actual conditional drifts because $K'\ge p_j(K)$ in branch $j$.

For each cell the chord of directed lower endpoint values of $p_j$, lowered another $10^{-7}$, is below $p_j$ by $.0013(.02)^2/8<10^{-7}$. Apply monotonicity then convexity to bound each future potential above by the chord through its two evaluations at these lowered endpoints. The term $-\phi_i$ is bounded by its chord plus $.0001\sum c_i/10^{12}$ from the Lipschitz bound on its derivative. The log chord costs $4\cdot10^{-8}$ since $(.02)^2/(8\cdot36^2)$ is smaller. Upper logs use $5\log2+\log(K/32)$ with twelve terms in the odd series at $z=(x-1)/(x+1)$ and an upper tail $2z^{25}/(25(1-z^2))$. Check both endpoints after adding all allowances. The resulting bounds for B and G are 3.645460171372 and 3.733482614158. Averaging them gives 3.689471392765. The argument of Lemma 1 applies because the previous regimes also have equal stationary and limiting frequencies.

## Verification and margins

Run `sh run.sh /path/to/lower/cash.dat` after regenerating the lower curves. The script compares all 1,468 drift values and the stock certificate with the stored files. The two integer witness files are inputs. The exploratory numerical search is unnecessary to reproduce any inequality.

- The slack to the convenient ceiling 3.689472 is at least $6.07235\cdot10^{-7}$.
- The stock predictor chord allowance exceeds the derivative-based cost by $3.5\cdot10^{-8}$, and the log allowance exceeds it by more than $1.4\cdot10^{-9}$.
- Edge comparisons, slopes, support-limited tests, and the extremal choice of the asset adjustment can hold at equality. These tests require weak inequalities only. Every edge is checked with directed integer arithmetic. Scientific notation above gives exact terminating decimals.
- The earlier stock and policy results retain their own margins. This calculation relies on them as listed above. In particular it does not re-audit their existence or continuity claims.

## Lemma 5. A family of drift bounds conditional on consumption

Let $C_j=F_j(K)-q_j$ be aggregate consumption in the branch for today's regime $j$. Conditional on the previous history, every row $h,i,t,d$ of weighted.txt gives
$$
 \text{conditional expected potential increase}
 +\eta\sum_j Q_{ij}C_j\ \le\ d/10^{10}, \qquad \eta=t/1000 .
$$
The potential is exactly the one in Lemma 1. All rows hold simultaneously at a given node. Thus a pointwise minimum of $d/10^{10}-\eta\sum_jQ_{ij} C_j$ over the available coefficients is a valid drift bound before taking stationary means. The coefficients are common across the two aggregate shock branches. The table includes zero. The scalar $t$ in this paragraph is the coefficient column, independent of the asset adjustment in Lemma 3.

Proof. In each branch of Lemma 1 add $\eta c_w$ inside the square brackets. Exact flows give the added aggregate term above. Upper-bound the added term by $\eta(x^*(a)-s)$, where $x^*$ uses both upper prices for $\eta\ge0$ and both lower prices otherwise. On the checking polygon this only changes the affine part. Its directed rounding is combined with that of the other affine terms before applying the same edge test.

The tail calculation uses the following refinements. At asset 100 true saving is at least 95 by the lower knots, hence at least 95 on the whole tail. All slopes of the $V_w$ there are at least .15, as verified. For each checked $-.15\le\eta\le .15$ the function $V_w(s)-\eta s$ is therefore increasing weakly and has Lipschitz constant at most $1-\eta$ on inherited savings in this range. Write $R^*$ for the return used in $x^*$. A branch upper bound starting from the checking vertex $g_{100}$ grows at slope at most
$$
 (1-\eta) .99 r_j+\eta R^*_j.
$$
Indeed the saving upper envelope on the tail has slope $.99r_j$, and $\eta x^*$ is affine. The Euler numerator vanishes for the checking vertex. Apply the previous mixing argument with the asset adjustment capped by the conditional average of one minus the displayed slope. The cap is rounded down in each regime and again after mixing.

The kernel weighted.cpp evaluates both endpoints of every asset strip after including the affine adjustment. At a shared endpoint it takes the larger of the two strip bounds. The maximum over knots then covers both the compact polygon and the tail. Integer bisection chooses an allowed adjustment for each stock cell, previous regime and coefficient. Only the checked upper bound at this final choice matters. Even at coefficient zero this endpoint calculation can improve the simpler bound in drift.txt.

The positive-slope test at savings $95$ and above is a weak test against .15. The zero coefficient, possible ties at asset endpoints, and the minimum over coefficients all allow equality. The two conditional tables include 1,468 and 19,084 rows respectively. Both are regenerated and checked by run.sh.
