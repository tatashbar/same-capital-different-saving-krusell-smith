# Bounds on the same long-run error for two explicit rules

Assume the stationary quarterly model of ks_path/pool/pool.md. Use the true equilibrium and exact employment flows throughout. The error is the natural logarithm of realized next capital divided by forecast capital. Let $R$ be its root mean square in parts per million. With $x=\log K$, write $d=(.035,.037)$ and $k_*=(36.61,42.46)$ in recession, expansion order.

| Forecast of next log capital | Lower $R$ | Upper $R$ | Upper divided by lower |
|---|---:|---:|---:|
| $x+d_i(\log k_{*,i}-x)$ | 3.366388 | 2859 | $2859/3.366388<850$ |
| $x$ | 1601 | 3583 | $3583/1601<2.239$ |

The first rule was chosen for a test in the earlier stationary note. The second predicts no change in aggregate capital. These bounds cover stationary RMSE and, almost surely, the liminf and limsup of sample RMSE for each rule. They include forecast bias. The intervals overlap, so the certificates do not rank the two forecasts. The first lower bound is from mid_lead/lead.md. The other three bounds are proved here.

## Applying the aggregate inequality before averaging

Use $M=3.710060$, a reference ceiling for stationary and limiting sample mean **log** capital. Use the tighter $m=3.698149057834$ from mid_bridge/alt.md for the final numbers. Write $y=\log K'$, $u=y-x$, $s_i(x)=A_i e^{-.64 x}$ with $A_B=.99$, $A_G=1.01(16/15)^{16/25}$, $N_i=.975+s_i$ and $\rho_i=.99(.975+.36s_i)$. Consumption divided by current stock is $N_i-e^u$. Let $Q$ be the regime transition matrix with diagonal $7/8$.

The integrated household Euler inequality is $C_t\le E_t[C_{t+1}/\rho_{i_{t+1}}(y)]$ as in ks_path/history/history.md. Multiply by the nonnegative number $\Lambda(y)/K'$, known before the next regime is drawn. Under stationarity this gives
$$
 E\left[(N_i-e^u)\frac{\Lambda(x)}{\rho_i(x)}
       -(N_i e^{-u}-1)\Lambda(y)\right]\ge0 .
$$
The same lower bound holds for the sample liminf. The difference when replacing the conditional expectation with its realization is a bounded martingale difference. Shifting one date costs bounded endpoint terms. For any bounded pair $V_i$, the term $\sum_j Q_{ij}V_j(y)-V_i(x)$ also has zero stationary and limiting sample mean by this argument.

For each row of the next table use its log error $e$, sign $\sigma$, constant $B$, and the file giving $w,V_B,V_G,\Lambda$. Its first line is $10^6 w$. The remaining three lines are polynomial coefficients in ascending order in $(x-3.76)/.18$, scaled by $10^6$. After dividing by that scale, add one to the constant coefficient of $\Lambda$. The file names represent candidate solutions chosen using a floating point linear program. No numerical optimizer enters verification.

| File | Error $e$ | $\sigma$ | $B$ |
|---|---|---:|---:|
| fits.txt | $u-d_i(\log k_{*,i}-x)$ | 1 | 11.56 |
| hold.txt | $u$ | 1 | 14.8996 |
| low.txt | $u$ | $-1$ | $-1.5129$ |

The pointwise certificate is $\Lambda\ge0$, $w>0$ and
$$
\begin{aligned}
 D&=\sigma10^6 e^2+w(M-x)-B+\sum_jQ_{ij}V_j(y)-V_i(x),\\
 0&\ge \rho_i D+(N_i-e^u)\Lambda(x)-\rho_i(N_i e^{-u}-1)\Lambda(y).
\end{aligned}
$$
Divide by $\rho_i$ and average. The added terms have nonnegative limiting lower means. Consequently $\sigma R^2\le10^6B$ at stationarity and on every sample limit. Since the actual upper bound is $m$, retain the mean contribution to obtain the sharper $\sigma R^2\le10^6[B+w(m-M)]$. The verifier compares these three exact upper bounds with $2859^2$, $3583^2$ and $-1601^2$, respectively.

## Enclosing the current and next stocks

Use the ceiling $50.9$, lower bound $36.23$ and increment ceilings of ks_path/forecast/forecast.md. Use also the polynomial consumption ceiling $P_i(K)$ of wh_paired/transferred.md and its slope floor .039. For every stock cell $[l,h]=[j,j+1]/50$, $1811\le j\le2544$, the increment ceiling $a$ is taken from the appropriate column of forecast.csv in millionths. Then
$$
 .975+A_i h^{-.64}-P_i(h)/h\le e^u\le\max(1+a/l,1+a/h).
$$
Indeed the left side as a function of stock has log-stock derivative at most $-.64 A_i h^{-.64}-.039+P_i(h)/l$, checked negative on each cell. This is the derivative of the ratio itself with respect to log stock. The powers use integer comparisons at the 25th power and round the lower value downward.

Run python3 check.py with sibling ks_path. Set $S=10^{19}$. Logarithms use $2\sum_{j=0}^{20}t^{2j+1}/(2j+1)$ with $t=(v-1)/(v+1)$. For capital levels use five times $\log 2$ plus $\log(v/32)$. All $|t|\le1/3$, so even six tails cost less than $1/S$. Round the sum downward at scale $S$ and allow $2/S$ either way. The resulting rectangles in $X=(x-3.76)/.18$, $U=u/.02$ are rounded outward at scale $10^{14}$. The code verifies $|X|,|U|\le1$. At actual histories $Y=(y-3.76)/.18=X+U/9$ also lies in $[-1,1]$ by the same support bound.

## Verifying every point of each rectangle

Replace $s_i$ by a polynomial obtained by multiplying a rounded approximation to $A_i e^{-.64(3.76)}$ by the degree-11 exponential polynomial in $-.1152 X$. Use degree 40 for the constant exponential, and round both $A_i$ and the resulting product down at scale $S$. Replace $e^{\pm u}$ by degree-9 exponential polynomials. The tail bound
$$
 |t|^{n+1}/\big((n+1)!(1-|t|/(n+2))\big)
$$
at inputs $2.41,.1152,.02$ with these degrees shows that each replacement costs less than $10^{-17}$. The code bounds the absolute coefficient sums of each $V_i,\Lambda$ by $3\cdot10^6$ and $w$ by 500. Thus $|D|<7\cdot10^6$, since $|e|<.04$ on these ranges. The error in $D$ from the two fixed-stock logs is less than $10^{-12}$ by the difference of squares. With $|N_i|,|\rho_i|,|e^{\pm u}|<2$, expanding each product one factor at a time bounds the total replacement error on actual histories by $10^{-8}$.

All bivariate coefficients are computed with fractions, then rounded down in units of $1/S$. To test a subrectangle, substitute its midpoint plus its half-width times a new variable in each coordinate. In the nested polynomial evaluation, each new coefficient is rounded down to units $1/S$. Each affine substitution has sum of absolute coefficients at most one, so it cannot amplify the sum of absolute coefficient errors. With both degrees at most 40, the initial rounding and the two passes take fewer than $2\cdot10^5$ coefficient roundings, with total error below $2\cdot10^{-14}$. Each subdivision restarts from the same original rounded polynomial.

For the resulting coefficients $a_{jk}$ first take the two endpoints of the new $X$ variable. At either endpoint maximize the constant, linear and quadratic part in the new $U$ coordinate exactly on $[-1,1]$, rounding up at the vertex if interior. Add absolute values of all higher coefficients. To the larger endpoint bound add $\sum_{jk} j(j-1)|a_{jk}|/2$. This covers the linear interpolation error in the first coordinate by the second derivative bound on an interval of length two. Unresolved rectangles are bisected and retested. On all final rectangles the verified upper bound is at most $-10^{-6}$, sufficient for both rounding and replacement errors. The sign of $\Lambda$ uses the one-variable test on 2,000 equal subintervals with margin at least .01.

## Mean absolute error of the first rule

The first rule also has stationary mean absolute log error and almost sure sample limsup of that mean at most **1163 ppm**. To prove it write $p_i(x)=d_i(\log k_{*,i}-x)$ and $g_i(x)=\log[(F_i(K)-P_i(K))/K]$, a lower bound on $u$. Hence
$$
 |u-p_i(x)|\le u+\max(-p_i(x),\ p_i(x)-2g_i(x)).
$$
The first term has zero mean and telescopes along sample paths. With $s_B^*=.03304$, $s_G^*=.0358$, the maximum is at most $c_i+s_i^*(x-m)$ for $c_B=.003879575$, $c_G=-.001584910$.

Run python3 mae.py. It checks the two branches separately on the stock grid above. For each knot, use the lower productivity term rounded down in units $1/S$ and take the log of the resulting growth factor. Each log enclosure costs $2/S$, so adding $10/S$ covers the three log approximations. In stock units $|(g_i(\log K))''|<.0016$ by mid_bridge/bridge.md. Subtract the affine function of log stock before interpolating each branch. The second derivative magnitude is at most $.08/36^2+2(.0016)<.0033$. Thus adding $.0033(.02)^2/8$ suffices.

Let $h$ be the mean of $u$ conditional on expansion. The corresponding recession mean is $-h$. Conditional on the current regime, $y$ is known before the successor shock. Hence if the current conditional means of $x$ are $x_B,x_G$, then $x_G=(7(x_G+h)+(x_B-h))/8$. Consequently $x_G=E x+3h$ and $x_B=E x-3h$. Conditional Jensen and the second rule's RMSE bound imply $|h|\le.003583$. Averaging the pointwise bounds and using $E x\le m$ gives
$$
 E|u-p_i(x)|\le(c_B+c_G)/2+\tfrac32(s_G^*-s_B^*)(.003583)<.001163 .
$$
On a sample path take a subsequence with converging conditional means and second moments. The same mixture identity holds in the limit by the bounded martingale difference law applied to $y$ times the centered next regime indicator. The bound follows on every such subsequence. Since $|e|<.04$, the absolute relative error $|1-e^{-e}|$ also has mean at most $1.163\cdot10^{-3}+(.53)(.002859)^2<.001168$, by Taylor expansion at zero and the RMSE ceiling.
