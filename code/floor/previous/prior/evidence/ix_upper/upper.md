# Comparing household policies when a forecast has small error

Assume the stationary log economy and slope rectangle in ks_path/history/paired.md, with its notation. Fix either $Z=3.800$ or $Z=3.805$. Suppose $z\ge Z$, $\Delta\le .006080$, and log RMSE is at most $.000050$. Then at almost every date, for every employment type and all cash $x\ge0$,
$$
 c_{t,e}(x)\ge L_{n,i_t,e}(x)/(1+\alpha_t)
 \quad(36\le n\le K_t,\;50n\text{ an integer}).
$$
The curves $L$ defined below depend on $Z$. The same public random variable $\alpha_t$ works for all cash and all types. It lies in $[0,.41]$ and satisfies $\|\alpha\|_2\le .00950$. When $z-Z$ is at least $.003,.006,.010$ respectively, $\|\alpha\|_{5/4}$ is at most $.00283,.00187,.00136$ respectively. The result uses the true equilibrium Euler equation at all wealth levels. By itself it is a necessary condition on a good forecast. An additional drift argument is needed to exclude such a forecast.

## Stocks and cash curves

Stock lies in $[36.23,50.9]$ by ks_path/forecast/forecast.md. Use labels $36,36.02,\ldots,50.9$ and write $[K]$ for the greatest label at most $K$. For a label $n$ define
$$
 J_i(n)=\left[\max\left(36,n\big[1+\min_d d(Z-\ell(n))-.006080\,1_{i=B}\big]\right)\right],
$$
where the minimum uses both endpoints of the slope-deficit range for regime $i$. Here $\ell(n)$ is an upper bound on $\log n$ obtained by adding five times the upper bound for $\log 2$ and the upper bound for $\log(n/32)$. For $1\le v\le2$ use the first twelve terms of $2\sum_{j\ge0}w^{2j+1}/(2j+1)$ with $w=(v-1)/(v+1)$ and bound the tail by $2w^{25}/[25(1-w^2)]$. The program checks $J_i$ nondecreasing.

On the two-sided stationary extension, define $T_t$ as the maximum over all $s\le t$ of $[K_s]$ propagated by the realized maps $J$ from $s$ through $t-1$. The maximum is attained because labels are finite. Thus $T_{t+1}=\max([K_{t+1}],J_{i_t}(T_t))$. This is adapted and stationary. Write $d_t^*=(\log T_t-X_t)_+$ and choose $0\le g\le .034(z-Z)$. Since $1+u\le e^u$, whenever $J_i(n)>36$ its log is at most the actual log forecast at $\log n$ minus $g$. The label 36 is always below actual capital. Therefore
$$
 d_{t+1}^*\le .966d_t^*+(|\epsilon_t|-g)_+ .
$$
In particular $\|d^*\|_2\le .00005/.034$. When $g>0$, maximize $(x-g)_+^{5/4}/x^2$ at $x=8g/3$ to get
$$
 \|d^*\|_{5/4}\le \frac{5g}{3\cdot.034}\left(\frac{9(.00005)^2}{64g^2}\right)^{4/5}.
$$

Use ks_path/forecast/floor.cpp with the 1,250 updates and saving knots in forecast.md, replacing the successor label by $J_i(n)$. Its piecewise linear curves through zero, extended with slope $.01$, define $L_{n,i,e}$. Only the final curves matter. We independently check inequalities for them without treating this label process as an equilibrium. At every node define
$$
 \alpha_t=\sup_{n\le T_t,\ e,\ x>0}\left(L_{n,i_t,e}(x)/c_{t,e}(x)-1\right)_+.
$$
The supremum of the positive part is attained at a positive knot. Indeed true consumption is concave through zero with slope at least $.01$, so domination at knots by $(1+\alpha)c$ implies it on all chords and the final ray. To check $\alpha\le .41$, generate unconditional lower curves with one constant stock floor 36 by the same lower induction as in forecast.md. At every positive knot the verifier checks $L$ is at most $1.41$ times that unconditional lower curve.

## Comparing with the Euler equation

Take a maximizing knot with $\alpha=\alpha_t>0$, write $L$ for its value, $s=x-L$, and $\delta=\alpha/(1+\alpha)$. Actual saving is $s+\delta L$. Index children by joint regime and employment $j$, with probabilities $P_j$. Let $R_j,y_j$ be gross return rounded up and employment income rounded down at $J_i(n)$, zero income for unemployment. Write $l_j$ for the corresponding child curve at that label and $u_j=R_js+y_j$. The child label is at most $T_{t+1}$, so its curve divided by $1+\alpha_{t+1}$ is below true child consumption at every cash level. Define
$$
 t_j=.99L R_j/l_j(u_j),\qquad
 \eta_j=\frac{l_j(u_j+vLR_j)/l_j(u_j)-1}{v},\qquad v=41/141 .
$$
By concavity and $\delta\le v$, $l_j(u_j+\delta LR_j)\ge l_j(u_j)(1+\delta\eta_j)$.

Set $D=d_{t+1}^*\le.35$, $m_j=R_js+.87y_j$ and
$$
 b_j=.026+.365\,y_j l'_{j,+}(m_j)/l_j(m_j).
$$
The actual return is at most $(1+.026D)R_j$ since its absolute derivative with respect to log capital is $.64(R-.975)<.026$ on the stock interval, and $R_j>1$. Actual income is at least $(1-.36D)y_j$ from the wage exponent. For fixed saving and income, the return divided by a concave cash curve through zero is increasing in return. Thus we can replace a smaller actual return by $R_j$. If it is larger, bound its numerator by $(1+.026D)R_j$ and its contribution to cash below by $R_j(s+\delta L)$. The possible drop in the curve due to income is at most $.36D y_j l'_{j,+}(m_j)$, since both comparison cash amounts are at least $m_j$. Dividing by the lower cash value's consumption and using $.36(1+.026\cdot .35)<.365$ gives the relative factor $1+b_jD$ for the combined price change. Applying the true Euler equality now gives
$$
 1+\alpha\le\sum_j P_j t_j
 \frac{(1+\alpha_{t+1,j})(1+b_jD)}{1+\delta\eta_j}.
$$

The verifier checks $\sum P_jt_j\le1+h$, $h=3\cdot10^{-10}$. Subtract one and retain the negative term $-\delta\eta_j/(1+\delta\eta_j)\le-\alpha\eta_j/(1.41+.41\eta_j)$ from the constant numerator. Bound the remaining positive terms by dropping the denominator and using $1+\alpha_{t+1}\le1.41$. Put
$$
 A=1+\sum_j P_jt_j\eta_j/(1.41+.41\eta_j),\quad
 B=1.41\sum_j P_jt_j b_j,\quad
 \pi_k=\sum_{j:\,\mathrm{regime}(j)=k}P_j t_j.
$$
The public $\alpha_{t+1,k}$ is common to both employment outcomes. The result is
$$
 (\alpha_t-h)_+\le \sum_k(\pi_k/A)\alpha_{t+1,k}+(B/A)D .
$$
This is automatic if $\alpha_t=0$. For both rows below the verifier checks at every knot
$$
 \sum_k \frac{(\pi_k/A)^q}{(\rho Q_{ik})^{q-1}}+
 \frac{(B/A)^q}{H^{q-1}}\le1 .
$$

| $q$ | $p=q/(q-1)$ | $\rho$ | $H$ |
|---|---|---|---|
| 2 | 2 | .992 | $1/3$ |
| 5 | $5/4$ | .993 | .1 |

Hölder's inequality gives $(\alpha_t-h)_+^p\le\rho E_t[\alpha_{t+1}^p]+H D^p$. Taking expectations and using the triangle inequality, $a=\|\alpha\|_p$ must satisfy
$$
 (a-h)_+^p\le\rho a^p+H\|d^*\|_p^p.
$$
After division by $a^p$ for $a>0$ the left side increases and the right side decreases. Substitution of the claimed upper bounds violates the inequality strictly. The $5/4$ check uses $g=.00010,.00020,.00034$, respectively, and $(1-h/a)^{5/4}\ge1-5h/(4a)$ before raising to the fourth power.

The same norm conclusions hold on almost every path along any subsequence with limiting log RMSE at most $.000050$. Use the empirical norm in the recurrence for $d^*$, where a shift loses a bounded endpoint. In the conditional inequality replace $E_t[\alpha_{t+1}^p]$ in averages by its realization using the strong law for bounded martingale differences. Both $T$ and $\alpha$ are constructed once for each template, independently of actual forecast coefficients, so this argument is uniform even for coefficients fitted to each sample.

## Reproduction and rounding

With ks_path beside this directory, run **python3 verify.py** for $Z=3.800$ or **python3 verify.py --805** for $Z=3.805$. Python 3 and g++ with OpenMP and undefined behavior sanitizer are required. To use the curves in the drift proof, run **python3 gen.py** with the same optional flag and then **python3 verify.py --cached** with the matching flag. The files are cash_800.dat and cash_low.dat, respectively.

Cash values are integers in units of $10^{-8}$. Inputs for curve evaluations are rounded down, as is linear interpolation. Adding two units gives an upper bound because slopes are at most one. For $m_j$ the return and wage parts are rounded down separately, which still gives valid lower values and upper right derivatives. The comparison for $\eta_j$ uses a lower value at the increased cash and an upper value at original cash. For $A$ use lower bounds on $P_jt_j$ and $\eta_j$, and for $B,\pi_k$ use upper bounds. These ratios are rounded outward in units of $10^{-10}$. The fifth-power check rounds upward after each multiplication by the coefficient divided by its weight. The programs check both rows at 853,424 positive knots per template.

| $Z$ | Upper ratio to unconditional floor | Upper quadratic test | Upper fifth-power test | Upper $\sum P_jt_j$ |
|---|---|---|---|---|
| 3.800 | 1.3967442657 | .998434136 | .9934886169 | 1.0000000003 |
| 3.805 | 1.4032412755 | .998419384 | .9934858553 | 1.0000000003 |
