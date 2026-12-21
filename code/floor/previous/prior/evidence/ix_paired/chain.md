# Lower bounds from 225 past aggregate shocks

Assume the stationary quarterly log benchmark in the accompanying KS notes. We use $36.23<K_t\le53$ and the polynomial saving floor in ks_path/poly/polynomial.md. Write $X_t=\log K_t$. In one regime $i$, forecast $X_{t+1}$ by $X_t+d(z-X_t)$ for some $d\in[d_0,d_1]$ and $z\le Z$. The other regime's prediction is unrestricted. The error is realized minus predicted log capital. The following bounds apply to the **unconditional** mean absolute error and mean squared error, with one ppm equal to $10^{-6}$ log units.

|Regime|$d_0$|$d_1$|$Z$|MAE floor, ppm|MSE floor, ppm squared|
|---|---:|---:|---:|---:|---:|
|G|.037|.039|3.725|313|199483|
|G|.037|.039|3.740|26|3112|
|G|.037|.039|3.74031|22|2509|
|G|.037|.038|3.74134|27|2511|
|G|.037|.037|3.74269|33|2510|
|B|.034|.036|3.58906|33|2513|
|B|.035|.036|3.59154|27|2500|
|B|.036|.036|3.59419|22|2512|

Each row implies RMSE at least 50 ppm, or 0.0050% in log percentage units. The same bounds hold for almost sure sample liminfs uniformly in each family. If both regimes meet rows, their respective MAE and MSE bounds can be added before taking the square root of MSE. The bounds apply even if the chosen coefficients vary within a row from date to date. They can include bias. They give no positive universal lower bound for unconstrained fixed points.

## 1. A scalar floor implied by household optimization

Take the degree-six polynomials $P_i$ and shifts $u=(.000660,.000590)$ from the first row of the pooled polynomial certificate. Define
$$
 q_i(k)=.975k+A_i k^{.36}-P_i(k)+u_i,\qquad L_i(x)=\log q_i(e^x),
$$
using $A_B=.99$ and $A_G=1.052591253397$. The latter is rounded down by a 25th-power comparison. Thus $X_{t+1}\ge L_{i_t}(X_t)$ almost surely. This step uses the infinite-horizon equilibrium inequality. No equality of aggregate saving to $q_i$ is invoked.

We enclose these functions on $I=[3.589,3.971]$, whose exponentials lie in $[36,54]$ and cover the true support. Extending the formula for $q_i$ beyond the proven support is for interpolation only. Since $|(k-45)/9|\le1$, summing absolute nonconstant terms for $P_i$ and its derivatives gives $2<P_i<4$, $.039<P_i'<.048$ and $|P_i''|<.0005$. Also $A_i k^{-.64}<.11$. It follows that $.86<q_i/k<1.09$, $.92<q_i'<1$, and
$$
 |k q_i''|\le .36(.64)(.11)+54(.0005).
$$
Writing $r=k q_i'/q_i$ gives $.84<r<1.17$ and
$$
 L_i'=r,\qquad L_i''=r(1-r)+k^2 q_i''/q_i,\qquad |L_i''|<.27.
$$

At spacing .001, round $L_i$ down to a certified value $b$. In chain.py each exponential for an argument of magnitude at most 5 uses a degree-38 Taylor polynomial with absolute remainder bounded by $5^{39}/[39!(1-5/40)]<10^{-14}$. Round the polynomial down to multiples of $10^{-14}$ and subtract one unit for a lower bound. Add three units to that lower bound for the upper bound. Evaluate $.975k-P_i(k)$ at the lower exponential for $k$, valid by its positive derivative, and $A_i e^{.36x}$ at its lower enclosure. The selected multiple $b$ of $10^{-12}$ passes a direct check that the upper exponential of $b$ is at most this lower $q_i$.

Subtract $.27(.001)^2/8$ from each chord between successive $b$ values. This lies below $L_i$ by the interpolation remainder bound. On the finer grid $x_n=3.589+n/200000$ spanning $I$, round each resulting value down to a multiple of $10^{-12}$, denoted $F_i[n]$. The straight lines connecting these rounded values are still below $L_i$ since each fine interval lies in a single coarse interval. The arrays are nondecreasing by the strict order of the $b$ values and monotone rounding.

## 2. A lower stock depending on a finite word of shocks

Fix a date $t$. Start at index zero at $t-225$. At each of the next 225 transitions from current index $n$ in regime $i$, replace $n$ by
$$
 T_i(n)=\max(0,\lfloor 200000(F_i[n]-3.589)\rfloor).
$$
All indices are checked to be in range. If $X_s\ge x_n$, monotonicity gives $X_{s+1}\ge L_i(X_s)\ge L_i(x_n)\ge F_i[n]$. The independent lower support bound gives $X_{s+1}\ge3.589$, so the update preserves the bound. Therefore $X_t\ge x_{N_t}$ for the final index $N_t$. This holds for every realized word on a single full-measure event.

For the law of $(N_t,i_t)$ start with one unit of integer mass at index zero in each regime. At a step transfer the mass in state $(n,i)$ to index $T_i(n)$, multiplying by 7 in the same regime and by 1 in the other. Divide the resulting masses $M_i[n]$ by $2\cdot8^{225}$. This is the exact word probability recursion since the aggregate chain has stationary weights $(1/2,1/2)$ and switching probability $1/8$. Each regime's mass sums to $8^{225}$. There is no simulation of households or of the shock process.

## 3. From this stock to mean errors

For a selected row set
$$
 R_i[n]=\left(\min_{j\ge n}\left[F_i[j]-x_j-
 \max\{d_0(Z-x_j),d_1(Z-x_j)\}\right]\right)_+ .
$$
At each grid point its subtracted forecast dominates all predictions in the family. Between adjacent grid points the lower line for log saving minus the maximum of the two affine forecasts is concave. Its minimum therefore occurs at an endpoint, even on the segment containing $Z$. This proves $|\epsilon_t|\ge R_i[N_t]$ whenever $i_t=i$, including when the untruncated minimum is negative. For $p=1,2$ we obtain
$$
 \mathbb E|\epsilon_t|^p\ \ge\
 \frac{\sum_n M_i[n] R_i[n]^p}{2\cdot8^{225}} .
$$
Each right side uses mass only in the selected regime. On a stationary path the lower variable is a bounded function of 226 consecutive exogenous shocks. The finite Markov chain is irreducible and aperiodic, so these word frequencies converge almost surely to their stationary probabilities. Dropping the first 225 nonnegative contributions leaves the same liminf bound. Because the lower variable is independent of fitted parameters, no ergodicity of the wealth distribution and no restrictions on how a fit is selected within the row are needed.

Run **python3 chain.py** and compare with checked.txt. The printed bounds are rounded down to integer ppm and ppm squared. All checks in this extension use rational or integer arithmetic.
