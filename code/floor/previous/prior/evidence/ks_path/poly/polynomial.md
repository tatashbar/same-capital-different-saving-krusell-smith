# A closed-form benchmark forecast with a certified error floor

Use the stationary endpoint proof $36.23<K\le53$ and the conditional household harmonic losses from Sections 1, 3 and 4 of the pooled-income note. No interval support or exact forecasting is assumed. Set $X=(k-45)/9$ and
$$
 P_i(k)=10^{-12}\sum_{n=0}^6 p_{in}X^n,\qquad
 f_i(k)=F_i(k)-P_i(k).
$$

| Power | Bad $p_{Bn}$ | Good $p_{Gn}$ |
|---:|---:|---:|
|0|3087054644066|3108986626376|
|1|386563951979|387335945763|
|2|−11670428918|−11730416891|
|3|1115816699|1123144523|
|4|−136264736|−137307685|
|5|19481080|19648871|
|6|−3110739|−3140133|

This forecasts capital from current capital and regime. It approximates the exact pooled-income policy $f_i^{\mathrm{pool}}$ uniformly to .000005 on $[36,53]$. Almost surely at all dates the errors satisfy
$$
 K'-f_i(K)\ge(.000660,.000590)_i,\qquad
 K'-f_i^{\mathrm{pool}}(K)\ge(.000655,.000585)_i.
$$
The second claim strengthens the bound of the pooled-income note. The log error $\log K'-\log f$ is at least $(K'-f)/K'$ and therefore at least the indicated amount divided by 53. Since the exogenous chain spends half its time in each regime, the stationary root mean square of log errors exceeds 11.81 parts per million for the explicit forecast and 11.71 for the pooled rule. The same bounds hold for the long-run sample liminf almost surely. These errors include bias and do not lower-bound centered standard deviations or the error of the best fitted rule.

## Three sets of inequalities

Use $H_i(k)=P_i(k)-u_i$, $v=F_i(k)-H_i(k)$ and $\rho_j(v)=.99R_j(v)$. For a loss matrix $L$ define
$$
 J_i(x)=\left(\sum_j Q_{ij}\frac{\rho_j(x)}{H_j(x)-L_{ij}}\right)^{-1}.
$$
Rows correspond to current regimes $B,G$ and columns to future ones. Use either the matrix zero or the conditional loss floors of the pooled note in billionths,
$$
 L^*=10^{-9}\begin{pmatrix}47390&13623\\61420&16912\end{pmatrix}.
$$
The verifier bounds $H_i(k)-J_i(v)$ in the required direction on $36\le k\le53$.

| Shifts $u_B,u_G$ | Loss | Required sign | Bad margin, billionths | Good margin, billionths |
|---|---|---|---:|---:|
|.000660, .000590|$L^*$|positive|2307|1597|
|−.000005, −.000005|0|positive|147|156|
|.000005, .000005|0|negative|162|169|

It also checks $36\le v\le53$, $H_i'\ge.039$, $\rho_j(v)\ge.992$, and that the two positive inputs $H_j(v)-L_{ij}$ have ratio of larger to smaller at most 1.02. Positivity of the inputs also follows directly from the coefficients since $|X|\le1$. The explicit capital forecast itself lies in the range by the two bracketing shifts.

## Applying the first row to the stationary path

By the conditional loss argument, if actual consumption is $C$, actual next stock is $q=F_i(k)-C$, and $C'_j$ denotes child consumption, then
$$
 C\le\left(\sum_j Q_{ij}\frac{\rho_j(q)}{C'_j-L^*_{ij}}\right)^{-1}.
$$
All denominators are positive since aggregate consumption is at least .01 times total cash. Let $D$ be the essential supremum of $(C-H_i(k))_+$ in the stationary law. It is finite by the stock bound. At almost every node the same bound applies in both children since both are reached with positive conditional probability.

Suppose $D>0$. For nodes approaching it let $\delta=C-H_i(k)>0$. Then $q=v-\delta$, so $\rho_j(q)\ge\rho_j(v)$ and $C'_j\le H_j(v)+D-.039\delta$. Keep the returns fixed at $v$ and write $G(t)$ for $J_i(v)$ after adding $t$ to both positive denominators $x_j=H_j(v)-L^*_{ij}$. By monotonicity,
$$
 H_i(k)+\delta\le G(D-.039\delta).
$$
For $t\ge0$, let $r=\sum Q_{ij}\rho_j(v)$ and average with weights $Q_{ij}\rho_j(v)/r$, denoted by $E$. With $Z_j=1/(x_j+t)$ the derivative is
$$
 G'(t)=\frac{E[Z^2]}{r(EZ)^2}\le\frac{1+.02^2}{.992}<1.009.
$$
Indeed the range of $Z$ is at most $.02$ times its minimum and the variance is at most the squared range. The first row gives $G(0)\le H_i(k)$. Hence $\delta\le1.009(D-.039\delta)$. Passing to the supremum gives $D\le1.009(.961)D<D$. This proves the explicit forecast inequality.

## Verifying the approximation to pooled growth

For the zero-loss comparisons call the two consumption bounds $h_-=P-.000005$ and $h_+=P+.000005$. For a continuous increasing pair $h$ between these bounds take the root $x$ of
$$
 F_i(k)-x=\left(\sum_jQ_{ij}\rho_j(x)/h_j(x)\right)^{-1}
$$
and set the updated consumption to $F_i(k)-x$. The last two rows bracket this unique root between $F_i(k)-h_{+,i}(k)$ and $F_i(k)-h_{-,i}(k)$. The right side increases in $x$. Thus both the root and updated consumption are increasing in $k$, and each has increments bounded by those of $F_i$. Raising $h$ raises updated consumption. Iteration from $h_-$ therefore increases to a limit in the same band. The common Lipschitz bound after one step gives uniform convergence on the compact interval, so the limit satisfies the pooled Euler equation.

The resulting allocation is feasible forever and keeps consumption positive and capital bounded. To see optimality even against choices leaving the interval, compare any feasible alternative starting from the same stock. Concavity of log and of resources bounds its one-period utility gain by $(R_i(k)\Delta k-\Delta k')/c$, with differences taken as alternative minus candidate. After discounting and taking expectations through date $T$, all interior terms cancel by Euler and the bound is at most $.99^T E[K_{T+1}/c_T]$, which tends to zero. The initial stock difference vanishes. Thus this is the pooled policy by strict concavity. The approximation bound follows.

## Exact arithmetic

Run python3 model.py with assertions enabled and compare stdout to checked.txt. Coefficients were fitted by floating point before verification. The verification uses only Python integer arithmetic and fractions. Each interval endpoint is a multiple of $10^{-14}$. Products and divisions round outwards. Output is increasing in stock and each endpoint is enclosed using integer 25th-power comparisons, since $Y^{25}=z_i^{25}K^9 L_i^{16}$. The polynomial and its derivative are evaluated by Horner's rule.

Each cell has width .005. Evaluate the residual at its midpoint, then add $[-.0025,.0025]$ times the derivative interval computed on the whole cell. In detail, writing $x_j=H_j(v)-L_{ij}$ and $A=\sum_j Q_{ij}\rho_j(v)/x_j$, the derivative is
$$
 H_i'(k)+\frac{R_i(k)-H_i'(k)}{A^2}
 \sum_j Q_{ij}\frac{\rho_j'(v)-\rho_j(v)H_j'(v)/x_j}{x_j}.
$$
Here $\rho_j'(v)=.99(.36)(-.64)Y_j(v)/v^2$. All three sets of signs are checked on closed cells covering the entire interval. The margins are rounded down and are residuals of the pooled Euler comparison, not errors of the aggregate forecast.
