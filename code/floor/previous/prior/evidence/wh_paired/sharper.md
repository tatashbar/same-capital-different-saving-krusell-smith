# Forecast restrictions from employment risk and 300 past shocks

Under the stationary benchmark assumptions of ix_paired/chain.md the following table strengthens the one-regime tests there. In the tested regime write the forecast as $X+d(z-X)$ and require $d_0\le d\le d_1$ and $z\le Z$. The forecast in the other regime is unrestricted.

|Regime|$d_0$|$d_1$|$Z$|Unconditional MAE floor, ppm|Unconditional MSE floor, ppm squared|
|---|---:|---:|---:|---:|---:|
|G|.037|.039|3.74047|22|2512|
|G|.037|.038|3.74150|27|2508|
|G|.037|.037|3.74284|33|2519|
|B|.034|.036|3.58924|33|2508|
|B|.035|.036|3.59172|27|2506|
|B|.036|.036|3.59438|22|2506|

These are stationary and almost sure sample liminf bounds. Each row implies log RMSE at least 50 ppm. Independently of the forecast,
$$
 E X_t\ge 3.670853176,\qquad \liminf_{n\to\infty} n^{-1}\sum_{t<n}X_t\ge3.670853176
 \quad\text{almost surely}.
$$

## 1. Higher employment spreads

Use ks_path/pool/pool.md Section 3 and the stationary range $36.23<K\le50.9$ from ks_path/forecast/forecast.md. The improved result at fixed assets is
$$
 c_1(R_i a+y_i)-c_0(R_i a)\ge D_i w(K),\qquad
 w(K)=(K/36)^{9/25},\qquad D=(.04940,.03902).
$$
In that proof take $d_0=\theta D_j(.9968)w(K)$, with $\theta$ the infimum of the ratio of actual to claimed spread. This works because every successor stock $q$ satisfies
$$
 (q/K)^{9/25}/\rho_j(q)\ge .9968.
$$
On $K\in[l,u]$ of width .01 take a lower bound $k$ for $q$ by rounding down the minimum of $.95475 F_i(l)-u_i$ over current regimes, with $u_B=.9375$, $u_G=.9485$ from the pooled note. Use $k/u$ and an upper bound on $\rho_G(k)$, since returns decrease in stock. Raise the inequality to power 25.

With wage floors $W=(2.557,2.549)$ at 36, $x_i=(W_i-D_i)/99$ and conditional job loss probabilities $p_0,p_1$ for transition $ij$, the code verifies
$$
 x_i\ge p_1(p_0-p_1)D_j(.9968)/(1-p_0),\qquad
 \left[\sum_j\frac{Q_{ij}}{x_i+(p_0-p_1)D_j(.9968)}\right]^{-1}>D_i.
$$
The latter margins exceed 4513 and 1023 billionths. If $\theta<1$, at a node with ratio below one the employed save at least $(W_i-D_i)w(K)$ more. The minimum cash slope and two-outcome inequality of the pooled note then bound the spread divided by $w(K)$ below by the harmonic expression with the $D_j$ terms multiplied by $\theta$. By concavity in $\theta$ and strict positivity at zero, it exceeds $\theta D_i$ with uniform slack, contradicting the infimum.

## 2. Quantifying the conditional loss

Use the ordered coupling in ix_households/households.md. At transition $ij$ the employed parent's saving is at least .17 larger under this coupling. Let $m$ be current unemployment, $v_e=p_e(1-p_e)$, $v=mv_0+(1-m)v_1$, $z_e$ mean child consumption conditional on parent type, and $d=D_jw(q)$. At a common saving, replacing the unemployment probability $p_0$ by $p_1$ raises expected consumption by at least $(p_0-p_1)d$. Increasing saving by .17 raises consumption by at least $.0017$ since $R_j(q)>1$. Consequently
$$
 z_1-z_0\ge .0017+(p_0-p_1)d.
$$
Expanding $mv_0z_0+(1-m)v_1z_1$ shows the denominator of the Cauchy bound in Section 3 of ix_households/households.md is at most
$$
 vC'_j+\big[mv_0(2p_0-1)+(1-m)v_1(2p_1-1)\big]d
 -m(1-m)(v_0-v_1)\big[.0017+(p_0-p_1)d\big].
$$
Here $C'_j=mz_0+(1-m)z_1$. Both corrections are negative. On each successor cell $[l,u]$ of width .01 use the **original** polynomial consumption ceiling of ks_path/poly/polynomial.md at $u$ for $C'_j$ and a downward rounding at $l$ for $d$. Dividing $v^2d^2$ by the resulting positive denominator gives conditional arithmetic minus harmonic losses of at least
$$
 10^{-9}\begin{pmatrix}57224&19072\\66715&19830\end{pmatrix}.
$$
The price, wage and loss checks are in spread.py. All fractional powers there use directed bounds by integer power comparisons.

## 3. New aggregate floor and word probabilities

Replace the polynomials $P_i$ in ks_path/poly/polynomial.md by $H_i=10^{-12}\sum_n h_{in}((K-45)/9)^n$ with these coefficients in increasing degree.

~~~text
3086111466447 386482329695 -11665871918 1115235983 -136642784 19624629 -2806137
3108132556931 387256330314 -11726176096 1122505463 -137475873 19862880 -2990077
~~~

With the new losses and no constant shifts the residual check of that note has positive margins of at least 16 and 17 billionths. The same cell checks on $[36,53]$ give $H'_i\ge.039$, the stock range for the candidate successor, the minimum discounted return and the input ratio at most 1.02 required by its comparison proof. Thus $K'\ge F_i(K)-H_i(K)$. Only actual children use the household loss bound, so its validity on actual stock support suffices. Polynomial coefficients were found with floating point. The inequalities are accepted only by the rational tests in verify.py.

Apply ix_paired/chain.md with these two new polynomials, zero shifts, log grid spacing $1/500000$ and 300 transitions. The derivative checks for the new polynomials are repeated in verify.py. All previous logarithm enclosures and interpolation losses apply without change. The discrete chain gives indices $N_t$ with $x_{N_t}\le X_t$ and exact regime-index masses $M_i[n]$ divided by $2\cdot8^{300}$. Apply its error formulas for the table and sum $x_n M_i[n]/(2\cdot8^{300})$ over both indices for the mean floor. The exogenous 301-shock frequencies give the same almost sure bounds. The auxiliary chain only bounds the true economy. It imposes no grid on actual capital or wealth.

Run **python3 verify.py** in this directory with ix_paired as a sibling, keeping assertions enabled. Compare to checked.txt. The final rows use regime 1 for expansion, 0 for recession, slope complements in thousandths and $Z$ in hundred-thousandths.
