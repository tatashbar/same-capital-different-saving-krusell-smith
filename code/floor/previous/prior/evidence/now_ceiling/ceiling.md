# A tighter upper bound for the specified two-regime forecast

In the stationary log utility, zero-benefit benchmark of ks_path, use recession and expansion order. Let $x=\log K_t$, $y=\log K_{t+1}$, $u=y-x$, $d=(.035,.037)$, $k_*=(36.61,42.46)$. For the forecast $x+d_i(\log k_{*,i}-x)$ define $e=u-d_i(\log k_{*,i}-x)$. Then
$$
10^6 E e^2\le 7.8,\qquad 10^6\sqrt{E e^2}<2793.
$$
The same upper bounds apply almost surely to the limsup of sample averages of squared error and the corresponding RMSE, with the same scalings. The previous bound was 2859 ppm in mid_ratio/ratio.md. This result concerns this fixed rule. It gives no upper bound of 100 ppm.

## Proof

Write $X=(x-3.76)/.18$, $U=u/.02$, $Y=X+U/9$. Let
$$
 s=A_i\exp(-.64x),\quad A=(.99,1.01(16/15)^{16/25}),
 \quad N=.975+s,\quad \rho=.99(.975+.36s).
$$
Since aggregate consumption is $C_t=K_t(N-\exp u)$, set
$$
 W_t=\frac{C_t}{K_t\rho}=\frac{N-\exp u}{\rho},
 \qquad T_t=\frac{C_t}{K_{t+1}}=N\exp(-u)-1.
$$
The integrated household Euler inequality of ks_path gives
$E_t W_{t+1}\ge T_t$, because $K_{t+1}$ is determined before the next regime draw. For $h(X)=.065-.0045X$, use
$$
 \phi(X,z)=L(X)z+J(X)(z-h(X))_+ .
$$
The five lines of kink.txt give $w,V_B,V_G,L,J$ scaled by $10^6$. Polynomial coefficients are in ascending powers, with no adjustment to the constant term. The coefficients were selected numerically. The proof tests those exact integers. In particular $w>0$ and $L,J$ are nonnegative throughout $[-1,1]$, so the function of $z$ is convex and increasing. The known value $Y$ is the next date's $X$. Jensen's inequality gives
$$
 E_t\phi(Y,W_{t+1})\ge\phi(Y,T_t).
$$
Consequently $\phi(X,W_t)-\phi(Y,T_t)$ has nonnegative stationary mean. Its sample average has nonnegative liminf almost surely by replacing the conditional expectation with the realization and shifting one date. The replacement error has mean tending to zero by the bounded martingale difference law.

Let $r$ denote the last column in the matching row of mid_mean/alt/out divided by $10^{10}$. The household drift proof in mid_mean/alt and mid_bridge/alt.md gives $E_t H_{t+1}-H_t\le r$ for a common bounded population potential $H$. Hence $r$ also has nonnegative stationary mean and nonnegative limiting lower sample mean by the same argument. Finally, $Q$ has diagonal $7/8$ and off-diagonal $1/8$. The term $\sum_j Q_{ij}V_j(Y)-V_i(X)$ has zero stationary and limiting sample mean.

Set $D=10^6 e^2-7.8+\sum_j Q_{ij}V_j(Y)-V_i(X)+wr$. For $a,b\in\{0,1\}$ the two verifiers check
$$
\begin{aligned}
F_{ab}={}&\rho D+(N-\exp u)L(X)-\rho T_t L(Y)\\
 &+a(N-\exp u-\rho h(X))J(X)-b\rho(T_t-h(Y))J(Y),\\
&\max_a\min_b F_{ab}\le0.
\end{aligned}
$$
Indeed each $a$ is tested separately, and on each final rectangle some $b$ works throughout. Its choice may differ across rectangles. The maximum of the minima divided by $\rho>0$ is precisely $D+\phi(X,W_t)-\phi(Y,T_t)$. Averaging proves the first bound. The second follows from $7{,}800{,}000<2793^2$.

## Exact verification and margins

Generate ks_path/forecast/forecast.csv and mid_mean/alt/out as in their notes. Run **python3 hinge.py** and **python3 second.py** from this directory and compare with checked.txt and second.txt. The second implementation uses Python and a C++17 compiler with signed overflow checks. Both start from the same witness, consumption polynomial and two upstream tables. The separate implementation covers the new ceiling, taking the validity of the two upstream tables from their own proofs.

Use the stock support and rectangle construction of mid_ratio/ratio.md, including the negative derivative test of the lower growth ratio, for all 1,468 stock and regime cells. This gives $|X|,|U|\le1$. At every actual history $|Y|\le1$ as well. The first checker imports the rational operations of mid_ratio/check.py. The second recomputes the boxes using power comparisons for 25th roots at scale $10^{21}$, 25 terms of the log series in that note and outward rounding on a $10^{-12}$ grid. The sum of six log tails is at most $12(1/3)^{51}/(51(1-1/9))<10^{-21}$. One extra grid unit at each edge covers the log tails after rescaling.

Both checkers use the exponential series and tail bound of mid_ratio/ratio.md, with degrees 11 for $-.1152X$ and 9 for $\pm u$. The first uses degree 40 for the constant exponential and scale $10^{19}$ for constant rounding. The second uses degree 44 and scale $10^{21}$. Each replacement error in $s,\rho,N,\exp(\pm u)$ is below $10^{-17}$. Errors in the two fixed log targets are below $2\cdot10^{-19}$. For actual histories the polynomial absolute coefficient sums are below $10^7$ each, $w<500$, $|r|<1$, $|h|<.1$, $|e|<.04$, and $|N|,|\rho|,|\exp(\pm u)|<2$, including approximants. Therefore $|D|<21\cdot10^6$ and the error in $D$ is below $10^{-12}$. The product $N\exp(-u)$ changes by at most $4\cdot10^{-17}$, so either $\rho T_t$ or $\rho(T_t-h(Y))$ changes by less than $14\cdot10^{-17}$. Either $N-\exp u$ or $N-\exp u-\rho h(X)$ changes by less than $3\cdot10^{-17}$. Summing the five product bounds gives replacement error below $10^{-8}$.

The first checker uses the endpoint and quadratic tests of mid_ratio/ratio.md, with the same degrees and fewer than $2\cdot10^5$ rounding operations per polynomial test even including the separately rounded $\rho wr$. This costs less than $2\cdot10^{-14}$. It tests $L,J$ separately on 10,000 subintervals. The second checker tests each at 20,001 equally spaced points and subtracts $\sum_j j(j-1)|c_j|/(8\cdot10000^2)$ for linear interpolation of coefficients $c_j$. For the bivariate test it expands the shifted powers by the binomial formula. It then moves each rectangle to $[-1,1]^2$ and uses the constant coefficient plus the absolute sum of all other coefficients. When neither choice of $b$ suffices, it halves one axis and repeats, transforming the parent polynomial. Each affine substitution has absolute coefficient sum at most one, so coefficient errors in absolute sum cannot grow under it. At scale $10^{16}$ there are at most $36\cdot34^3+2\cdot34^2$ roundings including the initial two substitutions, at most 34 subdivisions and input rounding. This costs less than $10^{-9}$.

| Test | First implementation | Second implementation |
|---|---:|---:|
| Lower bound on $L$ | 9.96 | 9.89 |
| Lower bound on $J$ | 9.30 | 9.12 |
| Smallest certified margin for the rounded $F$ tests | .000234770 | .000097095 |
| Reserve for all approximation errors | .000001 | .000001 |
| Maximum subdivision depth | 12 | 12 |

All entries in the margin table round down where necessary. Each reserve exceeds the combined replacement and arithmetic error. Only the witness search used floating point.
