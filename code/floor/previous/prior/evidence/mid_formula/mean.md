# How stationary mean capital bounds forecast error from both sides

Use the stationary log economy in wh_households/transfer.md and the polynomial pair $H_i$ in wh_paired/transferred.md. Let $p_i(k)=F_i(k)-H_i(k)$, with exact production, be the predictor of next capital. Write $q=K_{t+1}$, $\mu=E K_t$. In parts per million (ppm), define
$$
 E_{\log}=10^6 E|\log(q/p_i(K_t))|,\qquad
 E_{\mathrm{rel}}=10^6 E|1-p_i(K_t)/q|.
$$
These are one-quarter mean absolute errors, including bias. Neither is an RMSE. The result concerns this particular prediction rule.

**Result.** The mean stock satisfies $\mu>39.301743$. For every row in the table,
$$
 \max\{0,210.708+706.553813(\mu-39.60)\}\le E_{\log}\le a+b(\mu-m).
$$

| $m$ | $a$ | $b$ |
|---:|---:|---:|
|39.302|.244|950.129460|
|39.350|44.779|915.102576|
|39.410|99.323|904.008722|
|39.600|269.599|889.840227|
|40.000|620.421|866.648153|
|41.100|1546.017|818.708244|
|41.500|1870.720|805.025649|
|43.000|3041.665|757.090682|
|45.000|4497.424|699.871210|

Also $.995 E_{\log}\le E_{\mathrm{rel}}\le E_{\log}$. Thus $\mu\le39.41074$ would certify both errors below 100 ppm (.01%). At $\mu=39.60$ both errors must exceed 209.65 ppm, and the mean absolute log error lies between 210.708 and 269.599 ppm. We have not established that this mean occurs in any equilibrium. Section 3 shows that the aggregate inequalities examined there are consistent with it.

The earlier predictor $p_i^*(k)=F_i(k)-V_i(k)$ of ks_path/forecast/mean.md is different. Its mean absolute log error exceeds the new rule's by between 24.9015 and 29.921 ppm. For example, at $\mu=39.60$ the old 327.5 ppm upper estimate improves to 299.520 ppm for that same older predictor. The new upper estimate is 269.599 ppm for the new predictor.

All inequalities apply almost surely to limiting sample averages along any subsequence where the relevant averages converge, with $\mu$ replaced by the corresponding limiting sample mean. One can also use the sample mean limsup for the upper bounds and the sample mean liminf for the lower bounds.

## 1. A drift inequality

Work on $I=[36.23,50.9]$. We know $q\ge p_i(k)$ by the four-date comparison. The argument here needs only this, the stock bounds and the benchmark exogenous public transition matrix $Q$. In particular, $E_{\log}=E g_i(K)$ with
$$
 g_i(k)=10^6\log(k/p_i(k))
$$
by stationarity of the log stock. The corresponding sample identity has a bounded endpoint correction divided by sample length.

For each upper row set $s=1$, for the lower row set $s=-1$, $m=39.60$, $a=-210.708$, $b=-706.553813$. The witness pair $U_i$ consists of degree-seven polynomials in $(k-43)/8$. Put $W_i=\sum_j Q_{ij}U_j$. The verifier proves, throughout $I$,
$$
 W_i'\le0,\qquad s g_i(k)+W_i(p_i(k))-U_i(k)\le a+b(k-m). \tag{1}
$$
Because $q\ge p_i(k)$, the inequality continues to hold with $W_i(q)$. This term is the conditional mean of $U_{i_{t+1}}(q)$ given today's aggregate history. Its expectation cancels $E U_{i_t}(K_t)$. For samples, the telescoping correction vanishes and the bounded martingale differences average to zero almost surely. There are only ten witnesses. The nonnegative log error and the first upper row give the stated lower bound on mean capital.

For the older rule, the pointwise increase in log error in ppm equals $10^6\log(p_i/p_i^*)$. The two interval enclosures are $[25.921,31.291]$ and $[23.882,28.551]$. Average using the stationary frequencies or almost sure limiting frequencies. For both rules, the upper growth table in ks_path/forecast/forecast.csv gives $q/\widehat q<1.01$. In each cell $[l,u]$, compare $u+d_i$ with $1.01\widehat q_i(l)$ by monotonicity. Thus $0\le t=\log(q/\widehat q)<.01$, and $t-t^2/2\le1-e^{-t}\le t$ proves the relative error comparisons.

## 2. Exact verification

Run `python3 verify.py` and `python3 obstruction.py` with the named sibling directories present. The first script reads the coefficients of $H$ from wh_paired/transfer_poly.py and uses the price and old forecast routines in ks_path/forecast. The witnesses were found by floating-point linear optimization. No optimization or floating-point estimate is used for acceptance. In table.txt each row gives $s$, $1000m$, eight ascending coefficients of $U_B$ and eight of $U_G$ multiplied by $10^6$, an unused trial intercept, then $10^6 b$. The certified intercept is recomputed.

The coefficient sums and endpoint tests give $0<p_i'<.976$, $|p_i''|<.0013$ and $p_i(I)\subset I$. Indeed $F_i'=.975+.36Y_i/k$, $Y_i/k<.11$ and $|F_i''|=.36(.64)Y_i/k^2$. Use $.039<H_i'<.048$ and $|H_i''|<.0005$. Thus $|g_i''|<1600$ using $10^6(2/36^2+.0013/36)$. The same curvature bound for the previous log rule follows from ks_path/forecast/mean.md.

At step $.002$ in $k$, compute an integer lower enclosure of $10^8p_i(k)$ by rounding production down and then the difference down. Adding two units gives an upper enclosure. For $x=1-p_i(k)/k$, sum $\sum_{j=1}^5 x^j/j$ and allow $.02^6/(6(1-.02))$ absolute remainder after checking $|x|<.02$. Use the appropriate price endpoint for the sign. Use the lower price endpoint for $W_i$ by its decreasing property. All polynomial evaluations use integer Horner arithmetic or exact fractions.

For $r=1,2,3$ let $M_r$ bound the $r$th derivatives of both $U_i$ and their convex combinations by summing the absolute differentiated coefficients, including $8^{-r}$. The bound on $W_i'''$ is $M_3$, and the second derivative in the residual of (1) has absolute value at most $1600+2M_2+.0013M_1$. For either test, increase the largest grid upper bound by the corresponding curvature bound times $.002^2/8$ to cover the intervals. The comparison between the older and newer forecasts uses curvature 3200. The scripts round final upper intercepts up to .001 ppm.

## 3. Why the mean 39.60 cannot be dismissed using these aggregate tests

This part constructs aggregate processes with the benchmark exogenous shocks. They have no specified household policies or asset distributions. They only test the implications of the aggregate restrictions used here.

For $d\in[.007,.015]$ set $q=p_i(k)+d$ and consumption $H_i(k)-d$. The resource identity holds. Endpoint tests and monotonicity give $q\in I$ for every $k\in I$. The upper growth enclosure also holds, by checking $p_i(u)+.015\le l+d_i$ for every cell $[l,u]$ of forecast.csv. Since the maps have Lipschitz constant at most .976, composition from the infinite past on the two-sided stationary shock chain gives a stationary process. Indeed starting $n$ periods ago at any stock in $I$ makes the possible current range at most $.976^n$ times the length of $I$. A change $\delta$ of the parameter changes the limiting stock by at most $|\delta|/(1-.976)$, so the mean is continuous.

These processes even satisfy the aggregate harmonic inequality with the effective matrix $L$ from wh_households/transfer.md,
$$
 H_i(k)-d\le \mathcal H_i\left(\left((H_j(q)-d-L_{ij})/\rho_j(q)\right)_j\right),
$$
where $\mathcal H_i$ is the harmonic mean with probabilities $Q_{ij}$. This is a check on the constructed processes, independent of whether an equilibrium obeys this particular form with the effective entries. To see it, the numerators exceed 1.98 and differ by at most .0301. The inputs therefore have maximum-to-minimum ratio at most 1.04. As in the transfer proof the harmonic tangent weights sum to at most $1+.04^2$. At fixed $k$ each input has derivative in $d$ at least $-.961/.992$ since $q$ rises at unit rate and $\rho_j$ falls. Consequently right side minus left side increases in $d$. At fixed $d$ the derivative of the right side in $k$ is between zero and $.06$ by the same derivative bounds as in the transfer proof and $0<p_i'<1$. The left side has derivative between $.039$ and $.048$. So the residual has absolute derivative at most $.06$. Evaluate at $d=.007$ on the same $.002$ grid, using downward-rounded $q$ and upward-rounded returns there to lower-bound the right side. After deducting $.06(.001)$ to cover the intervals the margins exceed .000200 and .000209.

Finally, for $d=.007$ the log error is at most $.007/36.23<210.708\cdot10^{-6}$. The lower drift bound therefore gives mean capital strictly below 39.60. For $d=.015$ the error is at least $.015/50.9>269.599\cdot10^{-6}$. The upper drift bound implies mean capital strictly above 39.60. Continuity supplies a parameter with mean exactly 39.60. The two-sided bounds apply at that parameter by Section 1, so the specified aggregate tests cannot imply error below .01% at that mean for this forecast. This does not address the best possible forecast or establish that any equilibrium has mean 39.60.
