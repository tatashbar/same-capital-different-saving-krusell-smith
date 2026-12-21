# Unconditional stationary mean bounds

Use the quarterly stationary log benchmark in ks_path, including the stock interval and household assumptions there. Use the unconditional cash curves checked in mid_bridge. No forecasting error restriction is needed.

First, the potential check in better.py gives $E X\le3.710060$ and $E K\le41.058853$ with $X=\log K$. These bounds also hold for almost sure upper sample means. This is the method of wh_moments/drift.md with the following changes.

* Use the unconditional mid_bridge/cash.dat table at the left stock endpoint. The policy correction and the quadratic coefficient are both zero. There is only a single node at zero, so no interpolation in the correction is needed.
* For betterX.txt use the same log objective with the multiplier in the file. For betterK.txt replace the log term by the upper cell endpoint and multiply the drift multiplier in the file by 40. Take the maxima by regime and average the two unrounded bounds. All potential, slope, tail, flow and integer checks are as in wh_moments/drift.md.
* Run python3 better.py here after generating the mid_bridge table. It prints the two regime bounds and the stationary upper mean in millionths. The potential coefficients were found by numerical linear programming, and only the exact checks enter the proof.
## Euler correction

A sharper check uses a potential with an Euler term. In pot.txt the first integer is a positive multiplier $f$ in units $10^{-8}$. The remaining rows give four increasing convex potentials $V_v(a)$ and a nonnegative function $u(a)$ in the same units, at integer assets 0 through 100. Use linear interpolation and extend $V$ at slope one. The last function vanishes at zero and from 95 onward. Use the population mean of
$$ V_v(a)-R_i(K)u(a)/c $$
as potential. This has bounded population mean in absolute value since $u(a)=O(a)$ and $c\ge .01 R_i(K)a$. Positive-cash histories have strictly positive saving since next unemployment has positive probability. Zero cash occurs on a null set under finite-value optimization. The household Euler equality then gives the conditional expected increment
$$
 \sum_wP_{vw} V_w(s)-V_v(a)+
 \frac{R_i(K)u(a)-u(s)/.99}{R_i(K)a+ey_i(K)-s}.
$$
Here $s$ is saving and the common future factor $u(s)$ is known before the next shocks.

For assets up to 100, consumption is below 12. Indeed the price checks give $1.003<R<1.02$ and $0\le y<3$. Start with $c\le x+1000$ for cash $x$. Given $c'\le d(x'+1000)$, the Euler equation yields $c\le d(s+1000)/.99$, since $(y'+1000)/R'\le1000$. Thus $c\le d(x+1000)/(.99+d)$. Iteration sends the coefficient to .01. This proves the claim using $x\le105$.

## The polygon check

Use the cells, rounded prices and cash curves of better.py. For $n\le a\le n+1$, $n=0,\ldots,99$, take the polygon in $(a,s)$ between $s=\max(0,n-12)$ and the line joining the two upper saving bounds at integer asset knots. It contains true saving by convexity. Cut horizontally at integer savings. In the numerator use the upper return $r$ since $u\ge0$. Maximize over two denominators, using lower return and lower earnings together or both upper bounds together. Both are positive at the vertices except possibly the origin, as verified. These two cases cover either sign of the numerator.

Add $\theta_0 a$ to the increment, with $\theta_0=1-.99r$ rounded down to multiples of $10^{-8}$. On each cut polygon the expression is now $D+N/c$ with all three functions affine, using an upward-rounded mixed potential at each integer saving. Along lines of constant $c>0$ it is affine, so only boundary edges are needed. The program checks both vertical sides, bottom, top, and every internal horizontal cut.

For edge endpoints 0,1 and parameter $t\in[0,1]$, put $H_i=D_i+N_i/c_i$. Multiplying the desired inequality $D+N/c\le M$ by $c$ reduces it to
$$
 (1-t)c_0(M-H_0)+t c_1(M-H_1)
 \ge t(1-t)(D_1-D_0)(c_0-c_1).
$$
At a zero-cash origin the numerator vanishes, so assign $H_i=D_i$ in this product. Order endpoints by descending rounded-down cash, breaking ties by ascending rounded-up $D$. The code works in units $10^{-8}$ for $D,H,c$ and $M$. Floor cash and round $D$ and $N/c$ up separately.

Require $M\ge H_i$ at both endpoints. The product on the right is bounded above, before multiplication by $t(1-t)$, by
$$
 L=\max(0,(D_1-D_0+1)(c_0-c_1+1))
$$
using rounded values. In case of equal rounded cash, the absolute cash difference is below one and the chosen ordering also bounds the absolute difference of $D$. For $x=c_0(M-H_0),y=c_1(M-H_1)$ using rounded numbers, the verifier requires $L\le x+y$ or $(L-x-y)^2\le4xy$. This suffices by the arithmetic-geometric mean inequality. It selects $M$ by integer bisection. Cash below one integer unit occurs only if exactly zero by a direct check.

Let $M_n$ be this bound for a given group and asset cell. Try common slopes $\theta\le\theta_0$, using the maximum of $M_n+(\theta-\theta_0)n$ in each group. Beyond 100, $u(a)=0$ and the future Euler term is nonpositive. The saving upper end at 100 is at least 95, so that term vanishes at the checked upper vertex. True saving rises at slope at most $.99r$ thereafter, which is offset by $-V_v(a)+\theta a$. Hence the same bound covers the entire tail. Integrate and subtract the smaller of $\theta$ times the two stock endpoints exactly as in the first test. Multiply the resulting drift by $f$ for logs or $40f$ for levels. Adding the corresponding stock objective upper endpoint and averaging the two regime maxima gives
$$ E X\le3.705587,\qquad E K\le40.922467.$$
The same bounds apply to the almost sure upper sample means by the bounded population-potential argument. Run sh run.sh from this directory with a verified sibling mid_bridge/cash.dat. The polygon check uses signed 64-bit and 128-bit integers with undefined-behavior sanitizer enabled, and Python uses exact fractions.


## Improving the unconditional log bound

We obtain $E X\le3.701534$ and the same upper bound for the almost sure limsup of sample means. Keep the Euler potential above, with multiplier now $1.27075521$. Add the stock potential
$$
 \phi_i(k)=10^{-9}\sum_{t=0}^3 c_{it}(40+t-k)_+^2,
$$
with rows $c_B=(3309559,5439046,0,0)$ and $c_G=(8349515,0,0,246237)$. All coefficients are nonnegative, so each potential is nonincreasing.

In a current stock cell $[l,h]$ let $q_0$ be the downward evaluation of the updated forecast $p_i^N(l)$ from mid_bridge/floor.py. Actual next stock is at least $q_0$ by monotonicity of the forecast and the unconditional transfer theorem. Let $D$ be the upper bound on the unscaled household drift from check.cpp. Since next stock is decided before the next aggregate draw, the current log stock plus the combined conditional drift is bounded above by
$$
 \log h+1.27075521D+
 \tfrac78\phi_i(q_0)+\tfrac18\phi_{1-i}(q_0)-\phi_i(h).
$$
The script quadratic.py checks that the maximum over cells is at most 3.432204035 in recession and 3.970862134 in expansion. Their average is below 3.701534. The new stock term is bounded, so the previous telescoping and bounded martingale argument applies unchanged. The coefficients were chosen numerically. The final inequalities use exact arithmetic.
