# A restriction on disconnected stationary supports

In the stationary log benchmark, any continuous exact pair would require **every interval component of the stock support to have length strictly below .89**. This result uses the interval exclusion and the separate fixed-stock ceilings. No slope bound is used.

## 1. Upward changes are uniformly below .89

The stationary support is in $[36.23,120]$ by the earlier notes. Use the ten employment floors from the dynamics appendix. In detail set $p_0=3/8,p_1=59/64$, the minimum fractions of employed parents given each current employment status under the exact conditional flows. Let $r$ be the smallest lower return at 120, $w$ the smallest lower employed earnings at 36. Begin at $a_0=0$ and let
$$
 a_t=\min_i\{x_t-U_{i1}(x_t)\},\qquad x_t=ra_{t-1}+w
$$
for $1\le t\le10$, rounding the capital income down. Here $U$ are the upper cash-consumption curves using 120 as the stock ceiling. Each employed parent with assets at least $a_{t-1}$ saves at least $a_t$ by monotonicity of true saving. Employment flows are independent of assets given parental employment and the aggregate transition. Induction gives at least the fraction $p_ep_1^{t-1}$ with assets at least $a_t$ conditional on current employment $e$, on all stationary histories outside a null set.

Compute lower consumption curves $L_{ie}$ using the same kernel as the dynamics appendix with capital levels $36+.04j$ for $0\le j\le160$ and successor levels rounded down using the affine consumption ceiling of R p. 3. Use the resulting curves at floor 36. For each $t=0,\ldots,10$, with $v_t=ra_t$ rounded down and $w_i$ the lower earnings at 36, form
$$
 z_{iet}=L_{ie}(v_t+ew_i)-.01v_t
$$
with consumption rounded down. At any $a\ge a_t$ the minimum consumption slope gives $c_{ie}(R_i(K)a+ey_i(K))-.01R_i(K)a\ge z_{iet}$. The computed $z$ are nondecreasing in $t$. Conditional on employment, the average residual is thus bounded below by
$$
 z_{ie0}+\sum_{t=1}^{10}(z_{iet}-z_{ie,t-1})p_ep_1^{t-1}.
$$
Weight by employment shares. The resulting lower bounds $c_i^*$ are at least 1.517228 in bad times and 1.679231 in good times. Thus
$$
 f_i(K)-K\le .9964Y_i(K)-.03475K-c_i^*.
$$
The tangent to the concave function on the right at 41.6 has negative slope. Its value at 36 is below .89 by directed arithmetic. Continuity extends this estimate to every stock in the support in either regime. Run **python3 widths.py** here to check the inequalities. Files build.py and the household kernels follow the earlier dynamics appendix with the indicated stock floor grid and ceiling 120.

## 2. A component that is too long is absorbing

Suppose a connected component $J=[l,h]$ of the compact support $S$ has $h-l\ge.89$. Each $f_i(J)$ is connected and contained in $S$. Because $f_i(l)<l+.89\le h$, the image either lies in $J$ or lies strictly below $l$. Moreover stocks in $S$ below $l$ cannot jump above $h$. Thus $K\le h$ is forward invariant.

For any positive-probability forward invariant stock event, stationarity implies zero influx almost surely. The conditional law on that event remains stationary with the original transition probabilities and prices, since membership depends on today's predetermined stock. Market clearing and household optimality on all finite continuations persist. Here every open interval inside $J$ has positive probability, so conditioning on $K\le h$ gives an upper support endpoint $h$. Stationarity and continuity provide a predecessor of $h$ in this conditional support. It cannot be below $l$, by the upward bound. The corresponding forecast must map $J$ into $J$ and hence have a fixed point there.

Every bad fixed point is below 42.2 by R p. 5 and the invariant-population argument of the household appendix. Every good fixed point is below 43.25 by the slope-free stock appendix. These particular fixed-point tests require no interval-support hypothesis. Thus $l<43.25$. At the endpoints 36.23 and 43.25 the program verifies $p_B(x+.89)>x$ for the capital floor $p_B$ of R. Concavity gives that bound between the endpoints. Both floors are increasing and $p_G\ge p_B$. Consequently
$$
 f_i(h)\ge p_B(h)\ge p_B(l+.89)>l.
$$
Neither regime can send $J$ below itself. Both preserve it. Conditioning now on $K\in J$ gives a stationary equilibrium with full interval support $J$ and continuous exact forecasts. This contradicts the interval theorem.
