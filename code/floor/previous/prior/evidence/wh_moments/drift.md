# From corrected household policies to stationary mean bounds

Use Section 1 of ix_moments/moments.md and the policy bounds of wh_upper. Put $X=\log K$, and $W=E[(X-3.693)^2]$. For either policy table tagged 768 or 765 let $\alpha_t$ be the common correction of wh_upper giving $c_{t,v}(x)\ge L_{l,v}(x)/(1+\alpha_t)$ for all cash whenever $K_t\ge l$. We use $0\le\alpha_t\le.41$ and $E\alpha_t^2\le .00415^2$. Then
$$
 E X\le A+bW.
$$
The bounds apply also to limiting sample averages on any subsequence where the correction bound holds in the limit.

| Table | Potential | $b$ | $\eta$ | $C_B$ | $C_G$ | $A$ |
|---|---|---:|---:|---:|---:|---:|
| 768 | v3_770.txt | 4.42984 | 84 | 3.600952 | 3.766319 | 3.685083 |
| 765 | v3_770.txt | 4.42984 | 84 | 3.601038 | 3.768426 | 3.686179 |

The first row of the potential file gives the asset step in hundred-millionths and multiplier $f$ in millionths. Remaining rows list potential values in hundred-millionths, starting at assets zero, in joint-state order $B0,B1,G0,G1$. Interpolate linearly, continuing at slope one. All slopes are verified nonnegative, nondecreasing and at most one. Coefficients were chosen by numerical linear programming. The acceptance tests use only integers and rational numbers.

Let $H_t$ be the population mean of the potential $V_v$ at actual assets. We prove
$$
 X_t-b(X_t-3.693)^2+f(E_t H_{t+1}-H_t)\le C_{i_t}+\eta\alpha_t^2.
$$
Stationarity cancels the drift and the two regimes have probability one half. In each row $(C_B+C_G)/2+\eta(.00415)^2\le A$. Along paths the drift has average tending to zero by telescoping and the bounded martingale difference law, since $H_t$ is bounded by the mean asset bound and the unit slope bound. The potential is independent of fitted coefficients. The word frequency argument only needs the two regime frequencies.

## Checking the drift

For each stock cell $[l,u]=[h,h+1]/50$, $1811\le h\le2544$, use the upper return $r$, upper earnings and rounded-up cash $x$ of ix_moments/moments.md. At each asset knot $a$ in state $v=(i,e)$ let $L^-$ be the downward-rounded consumption bound $L_{l,v}(x)$. Then actual saving is bounded by $g_v(a,\alpha_t)$ where
$$
 g_v(a,t)=x-(1-t)L^-.
$$
This follows from monotone saving in cash and $1/(1+t)\ge1-t$. For every node $t$ of the grid listed in verify.py in thousandths, choose a common $\theta\le 1-.99r$ for both employment groups. Form
$$
 M_v(t)=\max_a\left\{\sum_wP_{vw}V_w(g_v(a,t))-V_v(a)+\theta a\right\},
 \qquad D_i(t)=m_i M_{i0}(t)+(1-m_i)M_{i1}(t)-\min(\theta l,\theta u),
$$
where the maximum is over knots and $m_B=.10,m_G=.04$.

Interpolate $\theta$ and the bounds $M_v$ linearly at the actual $\alpha_t$. At each asset knot the inequality for actual saving holds because $g$ is affine in the correction and $V_w$ is increasing and convex. Between asset knots the mixed future potential at true saving is convex in assets and the other terms are affine. Beyond the last knot it has slope at most $.99R_i(K)$, whereas $-V_v(a)+\theta a$ has slope at most $-.99r$. Thus the bound holds for unbounded assets too. Integrating using exact conditional flows gives the corresponding interpolation of $D_i$ as a drift bound since $\theta(a-K)$ is affine in $\theta$.

For each node and regime maximize over cells the quantity
$$
 \log u-b\,\operatorname{dist}(3.693,[\log l,\log u])^2+f D_i(t).
$$
The code uses upper logs from ix_moments/moments.md. Subtracting $10^{-10}$ gives lower logs because the six geometric remainder bounds sum to at most $12(1/3)^{25}/(25(1-1/9))<10^{-10}$. Thus the distance can be rounded down. On each adjacent interval subtract $\eta t^2$ from the line joining the two maxima. For line slope $s$, the maximum occurs at $s/(2\eta)$ clipped to that interval. Taking the largest result proves the stated $C_i$ bound.

## Integer details

The cash and potential unit is $10^{-8}$. Round $g$ up and mixed potential values up. The implementation uses $11520P$ integral, interpolates upward in those scaled units, then divides upward by 11520. Choose $\theta$ in millionths by searching over maximizing knot locations. Optimality of the choice is unnecessary because the cap is checked. Asset knots in hundredths times this integer slope use the same units as potential differences. Before vector arithmetic every absolute mixed difference is checked below $10^{12}$ units. The integer asset labels are at most 30000, absolute slope at most 100000, and the two employment weights sum to 100. These operations, including the cell correction of magnitude at most $200(2545)(100000)$, fit signed 64-bit integers. Other checks use arbitrary-precision integers and fractions.

After generating both checked tables 768 and 765 from wh_upper, run python3 verify.py here.


The transcript prints the mean bound in millionths from the unrounded regime constants. The displayed value of A uses the two rounded regime constants, hence the extra millionth.
