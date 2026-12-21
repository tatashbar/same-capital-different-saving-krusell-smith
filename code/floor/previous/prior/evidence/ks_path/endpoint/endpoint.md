# Endpoint bounds under small stationary forecast errors

Use the stationary log economy of the continuous forecasts note, with no assumption that the support of the capital stock is an interval. Let the two forecasts be positive on that support with recession forecasts below or equal to expansion forecasts at the two endpoints. The separate ordering appendix proves those endpoint comparisons under the small-error hypothesis, so no ordering restriction is needed. Suppose all secant slopes of each forecast on that support are in $[s,r]=[.961,.966]$, either in levels or in natural logs of both axes. The two regimes can use different conventions. Put $h=1.00004$. Write $K$ for current capital and $q$ for its successor.

**Claim.** If $f_i(K)/h\le q\le h f_i(K)$ almost surely, the lower and upper ends $m,M$ of stationary support must satisfy
$$
 m>37.304,\qquad M<43.26.
$$
Furthermore the following floors hold.
$$
 q_B\ge37.22^{.039}K^{.961},\qquad
 q_G\ge42.10^{.034}\min(K,42.10)^{.966}.
$$
Here subscripts select the current regime. This is a necessary condition for the assumed error bound. The separate recession test uses the condition to obtain a contradiction.

## From forecasts to bands

The general stationary stock estimates in R and the dynamics appendix give $36.23<m$, $M>42.20$ and $M\le120$. Positive conditional regime probabilities put the same capital support in each regime. Monotonicity and ordering imply that $f_B(m)$ and $f_G(M)$ are the smallest and largest forecast values. Taking essential infima and suprema of the assumed inequalities and using stationarity gives
$$
 m/h\le f_B(m)\le hm,\qquad M/h\le f_G(M)\le hM .
$$
For $B$ compare at $m$, and for $G$ at $M$. Write $v=1.0024$ and $u=.96608$. Both conventions imply
$$
 q_B\ge h^{-2}m^{1-s}K^s,\qquad
 q_G\ge (M/v)^{1-r}K^r .
$$
For the log convention the first bound is direct and the second uses $v^{1-r}>h^2$. The recession level bound is $m/h^2+s(K-m)/h$, at least $((1-s)m+sK)/h^2$. The expansion level bound is $M/h^2-r(M-K)/h$, at least $rK+(1/h^2-r)M$. Since $(1/h^2-r)v>1-r$, the weighted arithmetic-geometric mean inequality gives the claims. In particular $q_B\ge 36.10^{.039}K^{.961}$ since $m>36.23$.

The corresponding upper estimates are
$$
 q_B\le h^2[(1-r)m+rK]\le h^2(1-r)m+uK,\qquad
 q_G\le sK+(h^2-s)M .
$$
For the log convention apply weighted arithmetic-geometric mean and use $K\le M$ for the second inequality. The level bounds are $h^2m+hr(K-m)$ and $h^2 M-hs(M-K)$, which suffice. The comparison $h^2r<u$ holds by multiplication. All scalar claims are checked using rational powers or integer comparisons in scalar.py.

## The expansion test

Suppose $M\ge43.26$. Choose a consecutive pair $a,b$ from the following list with $a<M/v\le b$. This is possible since $43.15v<43.26$ and $M\le120$.
$$
 43.15,43.20,43.25,43.30,43.35,43.40,43.45,43.50,43.60,
 43.7,44,44.5,45.5,47.5,51.5,59.5,74.5,99.5,120 .
$$
The logarithm of $K$ along an expansion run is bounded below by the sequence starting at $\log m$ and iterating $x\mapsto(1-r)\log(M/v)+rx$. Hence arbitrarily long finite expansion runs eventually have $K\ge a$ and stay there. Such a history has $K\le M\le bv$. The verifier uses the slightly larger cap $\min(120,\max(b+.14,bv))$.

Use the cash lower bound induction from R page 4. At an ordinary index $k$ meaning $K\ge k$, use the larger of the usual capital floor $p_i(k)$ and the applicable extra bound
$$
 36.10^{.039} k^{.961},\qquad
 43.15^{.034}\min(k,43.15)^{.966}.
$$
In recession also use $36.23$. Round the destination down to an ordinary index. All indices are explicit in bands.py. At a special index for $a$ meaning $K\ge a$, use the same recession update. In expansion the destination is that same special index because $M/v>a$. The special indices are separate tests, used only under their respective band premises. Future wages and returns used to evaluate Euler are bounded at the destination stock floor. The 1,140 updates are lower bounds starting at one percent of cash. For any trial saving $s_0$, a lower bound $w$ on the harmonic Euler ordinate at that saving implies consumption at least $w$ at cash $s_0+w$, by considering whether the actual saving lies above or below $s_0$. This step only uses that the true Euler ordinate is increasing. Prices can be rounded to upper returns and lower wages since true consumption divided by return at cash $Rs_0+y$ decreases with $R$ by concavity. Chords under the true consumption policy and continuation at slope $.01$ preserve validity. This is the directed integer calculation in lower.cpp.

In expansion at the special index use the return from $a$ and earnings from the cap. Saving at each asset knot is at most cash less the corresponding consumption lower bound. This uses monotonicity of actual saving in cash. Interpolate in assets on the grid from 0 to 200 with spacing $1/8$, then continue with slope one. The extension follows from the upper bound $.99 R_G(a)<1$ on the saving slope. The computed envelopes are increasing and 1-Lipschitz as checked in savings.py.

Each band has a pair of increasing convex potentials $V_e(x)=B x^2+l_e x+w e$, with $e$ indicating employment. The rows of coefs.txt give the band number and $B,l_0,l_1,w$ in millionths. Let $S_e$ be the saving bound and $T$ the transition of employment conditional on continued expansion, with joblessness column $(1/3,1/36)$. The test in verify.py gives
$$
 x+\sum_j T_{ej} V_j(S_e(x))-V_e(x)\le35.6607 .
$$
The forward term is convex on each asset interval, so the bound at knots costs an extra $B/256$ to account for subtracting the quadratic. Beyond 200 the drift is affine with verified nonpositive slope. The last bound across all 18 tests is far below $43.15$.

To apply it with no moment assumption beyond the mean, select one history after the stock has reached the band and clip assets initially at $A$. Update the comparison asset by the smaller of the actual successor and its upper saving bound from the comparison asset. Its shortfall never exceeds the initial excess since $S_e$ is increasing and 1-Lipschitz. Integrate the drift, using monotonicity for the forward term. The mean over $n$ dates on the expansion continuation is at most
$$
 35.6607+\max_e V_e(A)/n+\int(x-A)_+\,d\mu_0(x,e).
$$
Every finite continuation is possible outside a single null set by positivity and countability. Send $n$ and then $A$ to infinity. The mean cannot remain at least $a$. This proves $M<43.26$.

## The recession growth test

For convenience enlarge the upper bound to $43.55$. Since $(h^2-s)43.55<(1-s)43.64$, the expansion upper rule is $sK+(1-s)43.64$. Suppose $m\le37.304$. Select the applicable row below. In either row $h^2(1-r)m<(1-u)l_0$, so the recession upper rule is $uK+(1-u)l_0$.

| Range of $m$ | $l_0$ | $l$ | Employed future income upper bound | Minimum gap below $99y_B(m)$ |
|---|---:|---:|---:|---:|
| $[36.23,36.75]$ | 36.85 | 36.85 | 248.850014 | 4.938785 |
| $[36.75,37.304]$ | 37.395 | 37.40 | 254.530507 | .563641 |

To avoid an issue at equality in the first row, the displayed strict scalar inequality gives a strict recession upper fixed stock below $l_0$ in that row also. Thus after a sufficiently long recession, $K\le\min(l,37.396)$ remains true while recession persists. There $\beta R_B(K)\ge1+\eta$ for some $\eta>0$ by scalar.py.

Let $H_j$ denote expected discounted future earnings of an individual in joint state $j$, with discounting by realized gross returns. On the grid $l,l+.001,\ldots,43.64$, from an upper capital bound $k$ take the applicable upper rule with $l_0$ replaced by $l$ and round up to grid value $t$. For each joint state $j$ at that $k$, pv.py verifies nonnegative nondecreasing arrays satisfying
$$
 U_j(k)\ge\sum_w P_{jw}
 \frac{e_w y_w(t)+U_w(t)}{R_w(t)}.
$$
Income is increasing and returns decreasing with stock, so induction on finite truncated sums bounds $H_j$ by $U_j(k)$ in the limit. The displayed employed recession bounds use the first grid value. Global maxima are below 300. The integer computation rounds income up, return down and the quotient and transition average up. Entries in millionths stay below $500\cdot10^6$ and the intermediate products in the checker stay within signed 64-bit range. Only the final supersolution test matters, independently of the 1,800 iterations locating it.

The household budget bound in R page 9 gives consumption at most $.01$ times current cash plus $.01H_j$. Consequently in each of the indicated recession histories saving exceeds $(1+\eta)x+.001$ for employed assets $x$ and exceeds $(1+\eta)x-3$ for every household. A positive mass can remain employed for any chosen finite number of periods. Select the length so this cohort exceeds $6/\eta$ in individual assets. Every member then grows by at least the factor $1+\eta/2$ each subsequent recession quarter, whatever employment does. Some finite extension contradicts the upper bound on mean capital. Thus $m>37.304$.

Finally $37.304^{39}>h^{2000}37.22^{39}$ gives the stated recession floor. In expansion, the usual floor $p_G$ exceeds $.966 k+.034(42.10)$ at both 36.23 and 42.10 by more than .004. Concavity on this interval and monotonicity above it give the stated expansion floor by weighted arithmetic-geometric mean.

Run **sh run.sh** in this directory with NumPy, Python 3.10+ and C++17 with OpenMP and undefined-behavior sanitizer support. The candidate drift coefficients were fitted in floating point. All acceptance comparisons use exact arithmetic and conservative rounding.
