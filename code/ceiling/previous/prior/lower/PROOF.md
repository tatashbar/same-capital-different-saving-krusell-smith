# A lower household envelope and an upper bound on next capital

Consider the stationary sequential equilibrium of the quarterly zero-benefit log economy, with the actual population, exogenous public Markov transitions, prescribed employment transitions after every personal history, exact population flows, predetermined aggregate saving, market clearing and finite-value optimizing households. All conclusions hold almost surely simultaneously at all dates. This argument needs no regularity of the aggregate equilibrium law in capital and no uniqueness.

## Inputs from the earlier notes

Use $Y_i,F_i,R_i,y_i,P,Q,\beta$ as in ks_path/pool/pool.md and the transition table in common.py. Here $F_i=.975K+Y_i$, $R_i=F_i'$, $\beta=.99$. Use increasing concave cash policies through zero with all cash slopes in $[.01,1]$ and the Euler identity at positive cash, extended to zero. Use

* $36.23<K\le50.9$, $E_\mu[(a-18)_+]\le37.1$, and the upper increments from ks_path/forecast/forecast.csv, copied as forecast.csv. The symbol $E_\mu$ denotes a cross-sectional average at one public history.
* The two lower predictors $F_i-V_i$ from ks_path/forecast/forecast.md and $p_i=F_i-H_i$ from wh_paired/transferred.md with its household prerequisites. Their coefficients appear in conditioned.py and cash.py. Each is increasing on $[36,51]$.

These are inputs to the certificate. The scripts verify the new steps.

## Lemma 1. Joint concavity of the lower comparison iterates

For $k\in[36,51]$ let $z=k^8-36^8$. Let $g^0_v(k,x)=.01x$ for all four household states. To obtain $g_v^{n+1}$, set $q=p_i(k)$ and for each child $w=(j,f)$ form
$$
 b_w(s)=\frac{g_w^n(q,R_j(q)s+f y_j(q))}{\beta R_j(q)}.
$$
Write $J(s)$ for their harmonic mean with row $P_{vw}$. Define $g^{n+1}_v(k,x)$ to equal $J(s)$ for the unique $s$ satisfying $s+J(s)=x$. All iterates are jointly concave and nondecreasing in $(z,x)$ with all cash slopes in $[.01,1]$. They are lower bounds on true household consumption at current capital $k$. More strongly, for $n\ge1$ the bound at a hypothetical $k$ holds at any public history of that regime whose actual next capital is at least $p_i(k)$.

Here is the curvature check. Let $r(q)=1/R_j(q)$. On the chosen interval $1<R<1.02$, $0<r'/r<.0008$ and $r''<0$ by $R'=-.64(R-.975)/q$, $R''=-1.64R'/q$. Also $.95<p_i'<1$, $p_i''<.0005$, and endpoint tests give $36\le p_i\le51$. For $q=p_i(k)$,
$$
 q-kq'=.64Y_i(k)-H_i(k)+kH_i'(k)\ge u,
$$
where $u=724519/850000$. Indeed $Y_i\ge3.59$, $H_i(36)<2.71$, $.039<H_i'<.048$, $|H_i''|<.0005$, and the derivative of this expression is $.64Y_i'+kH_i''$. All numerical bounds here use verify_shape in cash.py and $|R'|<.0008$.

Each of the three increasing functions of $q$
$$
 r,\quad r(q)(q^8-36^8),\quad r y_j
$$
has second derivative divided by first derivative at most $7/q+2r'/r$. For the middle product expand its derivatives, discard the term in $r''$ and bound the denominator below by $8rq^7$. For $r y_j$ do the same using $y_j''<0$. After composition with $q=p_i(k)$ this bound becomes at most
$$
 7q'/q+.0016+.0005/.95<7/k.
$$
The last strict inequality follows since $7u/51^2-.0016-.0005/.95=7042687/42006150000>0$. This proves concavity in $z$.

View $g^n$ as a function of the transformed coordinate and cash. Its perspective $t g^n(Z/t,X/t)$ is jointly concave and nondecreasing in each argument on its domain. Monotonicity in $t$ follows from concavity and the zero value at $(0,0)$. In the composition set $t=r$, $Z=r(q)(q^8-36^8)$ and $X=s+fr y_j$. Concavity follows by comparing the values at a convex combination first with an increased $t$, then increasing $Z,X$, so all arguments stay in the domain. This proves joint concavity of $b_w$ in $(z,s)$. The nondecreasing concave homogeneous harmonic mean preserves it. Since the unemployment outcome has positive probability, $J(0)=0$. The hypograph of the new cash policy for $0\le c\le x$ is described by $c\le J(x-c)$, proving joint concavity. Child cash slopes at least $.01$ give all slopes of $J$ at least $.01/\beta$ by superadditivity of the harmonic mean. Inverting $x=s+J(s)$ proves the two cash slope bounds and completes the shape induction.

For comparison with true policies, the initial step is the known slope bound. If the actual next stock is at least $p_i(k)$, use induction at its actual value in each child. The monotonicity of the child ordinate in $q$ permits lowering this stock to $p_i(k)$, using the perspective argument directly before composition with $p_i$. Euler inversion preserves order at each cash. This proves the stronger assertion and hence the usual bound. No concavity in aggregate capital is required of the true policy or the equilibrium distribution.

## Lemma 2. Integer construction of the lower envelope

The program runs 750 updates on capital knots spaced by .5 and 600 more spaced by .1, retaining a lower table for the exact finite iterate after every step. At refinement the closest old knot below is valid by monotonicity. Saving knots start at .001 through .029 and are extended by a factor 1.012 rounded at scale $S=10^8$ until reaching 250. These knots are solely test points.

At each current knot round $p_i$ down via a lower output, and use child returns rounded up and earnings down there, at scale $S$. For a fixed cash function $c$, $c(Rs+y)/R$ is nonincreasing in $R$ by concavity through zero and nondecreasing in $y$. Evaluate child cash down. Between adjacent stock knots interpolate linearly in $k^8$ with the upper knot weight rounded down at scale $S$. This is valid by comparing both table entries with the exact finite iterate before using its monotonicity and concavity. The lower table itself need not be increasing across knots. Reciprocal terms are rounded up at scale $10^{11}$, then Euler ordinates down. If $w\le J(s)$, then $(s+w,w)$ lies in the cash hypograph. Chords between retained points are lower bounds, as is the final ray of slope .01. Deleting knots in the kernel retains valid points. There is no infinite-horizon numerical convergence assumption.

## Lemma 3. Conditional bounds on the lower wealth tail

The included upper-policy and distribution routines implement the following finite induction. At each ceiling $b$ in the grid descending by .05 from the current global stock ceiling to just above 36.23, store upper lines for household cash consumption on $K\le b$. Initially use $c(x)\le x$. A successor ceiling $h$ is the smallest available one covering all $K'\le\min(b,u)+d_i(l,u)$ for cells $[l,u]$ with $l<b$, capped by the global ceiling. This uses the left cell at a shared endpoint. In child state $w$ a valid line $mx+B$ on that ceiling gives the upper bound $ms+(B+mf y_j(h))/R_j(h)$ on child consumption divided by return at parent saving $s$. Take the wage upward and return downward, rounding the intercept up.

For each row $v$ any nonnegative weights $a_w$ with positive mean give, by Cauchy–Schwarz,
$$
 J_v(s)\le
 \frac{\sum_w P_{vw}a_w^2(m_w s+B_w^*)}
 {\beta(\sum_w P_{vw}a_w)^2}.
$$
Here $B_w^*$ is the upper intercept in saving units. Trial saving knots only select valid lines and integer weights. The resulting affine upper bound $Us+V$ implies $c(x)\le (Ux+V)/(1+U)$. Round both coefficients up, retaining also the cash budget bound. The selected lines need not be optimal. Iterate 750 times with the global ceiling only, copy to all ceilings, then update 160 times with the ceiling map. This proves every stored line by induction. This part uses only upper bounds on aggregate increments available before the pass.

For the adjacent stock cell $[d,b]$ and asset label $n=\min(4000,\lfloor200a\rfloor)$, use lower cash $R_i(b)n/200$ if unemployed and $R_i(d)n/200+y_i(d)$ if employed, rounded down. At fixed assets through 20 the employed cash derivative has the sign of $(32/45)K/L_i-.64a>0$. Larger assets are covered by monotonicity in assets. Subtract the upper consumption bound at lower cash and round down to the next asset label. True saving increases, so this gives a lower saving label at every actual asset in the class. Taking minima over cells yields lower label maps $T_v^b$ valid for all $K\le b$.

For child regime and employment $w=(j,f)$, conditional on previous regime $i$, the parent weights are $m_vP_{vw}/(m_w Q_{ij})$ for $v=(i,e)$, where $m$ denotes employment shares within each regime. For target current ceiling $b$, use as predecessor ceiling $h_i(b)$ the smallest available $h$ with $F_i(h)-V_i(h)\ge b$, defaulting to the global ceiling. This is safe by the increasing lower predictor. For child label cutoff $r$, let $I_v(h,r)$ be the greatest label with $T_v^h(n)\le r$, or $-1$ on the empty set. Exact flows give the following recursion for conditional upper CDFs at $K\le b$,
$$
 A_w^{new}(b,r)=\max_i\sum_{e=0}^1\frac{m_v P_{vw}}{m_w Q_{ij}}
 A_v(h_i(b),I_v(h_i(b),r)).
$$
Set the value at cutoff $-1$ to zero. Start at one for ordinary labels, apply 500 updates at the global ceiling using it also for every predecessor, copy to all ceilings and do 140 conditional updates taking the minimum with previous valid entries. Round up at $10^{12}$. The induction can be started sufficiently many periods before any date in question using stationarity. This is a bound at almost every individual public history, without averaging over high and low capital histories.

## Lemma 4. From saving and distribution bounds to the new increment

Take $[l,h]=[t,t+1]/50$. Use the conditional CDF at the smallest ceiling covering the cell, round up to $10^8$, and take differences from zero to give masses for each state $v$. Couple these labels to the actual conditional asset distribution by quantiles. Each true asset is at least its assigned label divided by 200. Write $\mathcal J_i$ for expectation under these label masses with employment weights. For any hypothetical capital $b$ in the envelope grid range, first consider the event $K'\ge p_i(b)$. Lemmas 1 and 2 then supply the lower cash table at $b$ for each state, even when $b>K$.

At assets $a=n/200$ use capital income $x=R_i(h)a$ and wages at $l$, rounded down. Lower-bound
$$
 g_e(a)=c_{ie}(R_i(K)a+e y_i(K))-.01R_i(K)a
$$
by the cash table at $x+e y_i(l)$ minus $.01x$. The cash slope floor .01 justifies both substitutions. The code rounds the subtracted term up. The actual residual is nondecreasing and concave, so a running maximum of the lower values yields valid bounds $g_e^-(n)$ at all assets at least $n/200$.

For each $\lambda\ge0$ tried, subtract $\lambda\min(n/200,18)$ from $g_e^-(n)$ and for labels below 3600 take the lesser of the resulting value and its value at label 3600. This bounds $g_e(a)-\lambda\min(a,18)$ below whenever $a\ge n/200$, by concavity up to 18 and monotonicity beyond. Take running maxima again and call the corrected values $z_e$. Thus
$$
 E_\mu g_e(a)\ge\max_\lambda\big\{\mathcal J_i[z_e]+\lambda(l-37.1)\big\}
$$
by $E_\mu\min(a,18)\ge l-37.1$. The code always tries zero and above $l=43$ tries the odd thousandths from .005 through .039 as well. Subtract this bound from the maximum of the tangent at $l$ to $.9964Y_i(K)-.03475K$ over the cell to bound $K'-K$, by market clearing and concavity of output. Call the result $u(b)$.

On the complementary event $K'<p_i(b)$ we have $K'-K\le p_i(b)-l$. Consequently
$$
 K'-K\le d(b)=\max\{u(b),p_i(b)-l\}.
$$
Use an upper endpoint evaluation of $p_i$ here. Try $b=l$ and then $b=l+\max(0,\lfloor990(l+d(l)-p_i^+(l))\rfloor)/1000$ capped by 51, with $p_i^+$ the same upper evaluation. The second test is valid for any candidate and makes use of a large hypothesized next stock. Take the better bound, round up to millionths and retain the better of this and all prior bounds.

The largest $h+\max_i d_i$ among cells whose new increment is nonnegative in at least one regime bounds where any nondecreasing move can land. Round it up to the next tenth and cap at the current ceiling. Any transition ending above this level must decrease by at least the smallest magnitude of the finitely many strictly negative increments. Thus from the bounded support the process enters the reduced range in uniformly finite time and cannot leave. Stationarity proves the smaller ceiling from the start.

## Result, margins and rerun

Starting at 50.9 the three landing bounds are 50.300470, 50.280374 and 50.280218. In particular **the first one does not justify 50.3**. The new ceilings are respectively 50.4, 50.3 and 50.3. The second bound clears its target by .019626, the third by .019782. At $K=40$ using the right cell the upper increments are .144743 and .310737. The complete result is improved.csv, with columns $50l,50h,10^6d_B,10^6d_G$. Cells retained beyond the reduced support are harmless. The diagnostics in checked.txt after the landing bounds give cell index, the current pass's two increment ceilings in millionths, and the two left-endpoint relative widths rounded up in millionths of current capital using a downward evaluation of $p_i(l)$.

Run **sh run.sh** here with Python 3.10 or newer, NumPy and a C++17 compiler supporting OpenMP, signed 128-bit arithmetic and undefined-behavior checks. It constructs the temporary tables and compares both saved outputs. Cash and price bounds use directed integer operations, including 25th powers. Python's rational operations are exact. The compiled loops use integer arithmetic with overflow checks enabled. The largest NumPy products in line evaluations are at most $30S^2$, the interpolation products are checked below $2^{62}$, and the sums of absolute weighted residual terms are below $6S^2$. The conditional mixture denominators are at most 10000 for the compiled routine and at most $10^6$ for the initial NumPy routine, so the corresponding scaled numerators fit signed 64-bit arithmetic. Monetary bounds are rounded in the conservative direction at each step. The curvature slack in Lemma 1 exceeds .0001676. The projected cell inequalities require no strict numerical margin.

An optional path argument to run.sh exports cash.dat after both comparisons pass, for use in the household drift certificate. The saved table uses stock knots 36 through 51 by .1 and four cash curves per knot in order BU, BE, GU, GE. Each row lists alternating cash and consumption in hundred-millionths.
