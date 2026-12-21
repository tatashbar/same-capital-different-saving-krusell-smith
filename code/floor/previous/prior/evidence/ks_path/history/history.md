# Stationary lower bounds from the last two aggregate shocks

This restriction on a family of forecasting rules leaves open the error of the best unrestricted rule. It requires no interval support, slope bound on actual saving, wealth shares or ergodicity of the wealth process. It applies to the quarterly log, zero-benefit economy of the main text, conditional on a stationary equilibrium. The only inherited results needed are its support bound $36.23<K_t\le120$ and the aggregate Euler inequality.

## Which forecasts and errors?

Write $X_t=\log K_t$ in the main text's units. For fixed coefficients set
$$
 \widehat X_{t+1}=X_t+d_{i_t}(z-X_t)-\tau_{i_t},\qquad
 \tau_G=0,\quad \tau_B=\Delta .
$$
Here $z$ denotes the fixed log capital of the good rule. The predicted good minus bad log growth at $X_t=z$ is $\Delta$. For regressions $\widehat X'=a_i+b_i X$, use $d_i=1-b_i$, $z=a_G/d_G$ and $\Delta=d_B z-a_B$. The error is $\epsilon_t=X_{t+1}-\widehat X_{t+1}$. A ppm here means one millionth of a natural log unit. For example 40 ppm is .004% in log percentage units.

The two fixed-slope rows use $d_G=.038,d_B=.035$. In every other row $d_G\in[.037,.039]$ and $d_B\in[.034,.036]$ independently. Use every $z\in[3.58,z_{\max}]$ and $\Delta\in[0,\Delta_{\max}]$ in the indicated row. All three rightmost entries are lower bounds in ppm. The first measures the violation of an inequality at the forecast. The last two bound actual errors.

| Slopes | $z_{\max}$ | $\Delta_{\max}$ | Violation $m$ | Mean absolute error | Root mean square error |
|---|---:|---:|---:|---:|---:|
| Fixed | 3.725 | .0025 | 369 | 167 | 468 |
| Fixed | 3.800 | .0025 | 213 | 96 | 270 |
| Range | 3.725 | .0025 | 330 | 150 | 418 |
| Range | 3.725 | .0040 | 143 | 65 | 181 |
| Range | 3.725 | .0045 | 80 | 36 | 101 |
| Range | 3.740 | .0045 | 44 | 20 | 55 |
| Range | 3.760 | .0040 | 60 | 27 | 76 |
| Range | 3.800 | .0035 | 32 | 14 | 40 |

Each lower bound holds for the stationary expectation and almost surely for the liminf of the corresponding sample statistic along a single stationary path. The latter statement is uniform within each row. The parameters can even be selected after observing the sample as long as they belong to the indicated set. A regression with separate fitted intercepts in each regime has zero conditional sample means of the residuals under ordinary least squares. For such a regression the pooled sample root mean square equals the pooled uncorrected residual standard deviation. For a prespecified forecast a systematic bias can contribute to the root mean square. The result alone does not lower-bound its centered standard deviation.

## Why the lagged shock matters

Let $Q_{GB}=1/8,Q_{GG}=7/8$, $s_j(y)=A_j e^{-.64 y}$, $A_B=.99$, $A_G=1.01(16/15)^{.64}$, and define
$$
 N_j(y)=.975+s_j(y),\quad
 r_j(y)=.99(.975+.36s_j(y)),\quad
 f_j(y)=e^{d_j(z-y)-\tau_j},\quad w_j(y)=f_j(y)/r_j(y).
$$
For good times let
$$
 A(x,y)=1-N_G(x)e^{x-y}+
 \sum_j Q_{Gj} T_j(y),\qquad
 T_j(y)=\frac{N_j(y)-f_j(y)}{r_j(y)}.
$$
Take $x=X_t$ and $y=X_{t+1}$, known before the next shock. The aggregate Euler inequality follows by averaging the household harmonic-to-arithmetic mean inequality with exact conditional population flows. Divide it by $K_{t+1}$. Current consumption in these units is $N_G(x)e^{x-y}-1$. Next consumption in the same units is $N_j(y)-f_j(y)e^{\epsilon_{t+1}}$. Because $e^u\ge1+u$, we obtain
$$
 0\le A(x,y)-\mathbb E_t[w_{i_{t+1}}(y)\epsilon_{t+1}].
$$
Write $y_0=x+d_G(z-x)$ for the forecast. The directed computations below prove throughout the stock and parameter boxes
$$
 A_{yy}<0,\quad A(x,y_0)\le-m,\quad
 1.02\le a_t=A_y(x,y_0)\le1.10,\quad .94\le w_j(y)\le1.04.
$$
Use $m$ in log units, so the first row has $m=.000369$. Concavity in actual next log capital yields
$$
 m\le a_t\epsilon_t-\mathbb E_t[w_{i_{t+1}}(X_{t+1})\epsilon_{t+1}]
 \qquad (i_t=G).
$$
With $I_t=1_{\{i_t=G\}}$ multiply by $I_t$, take expectations and shift the second term back one date by stationarity. We get
$$
 m/2\le \mathbb E[B_t\epsilon_t],\qquad
 B_t=I_ta_t-I_{t-1}w_{i_t}(X_t).
$$
In the order $GG,BG,GB,BB$ for previous and current regimes, the bounds on $|B_t|$ are $.16,1.10,1.04,0$ and the probabilities are $7/16,1/16,1/16,7/16$. Thus
$$
 \|B_t\|_\infty\le1.10,\qquad
 \|B_t\|_2\le\sqrt{(7(.16)^2+1.10^2+1.04^2)/16}<.394 .
$$
It follows that $\mathbb E|\epsilon_t|\ge m/2.20$ and $(\mathbb E\epsilon_t^2)^{1/2}\ge m/.788$. The smaller coefficient when good times persist gives the improvement in the second bound.

For the sample result replace the conditional expectation term times $I_t$ by its realization in the sum. The difference is a bounded martingale difference. Its time average tends to zero almost surely, since the series of martingale differences divided by their date has summable second moments and converges, followed by Kronecker's lemma. This holds simultaneously on a countable dense subset of the compact coefficient box. Each summand and conditional expectation is uniformly Lipschitz in the coefficients by the displayed formulas on a compact set. A finite net therefore extends convergence uniformly to the entire box. Shifting dates loses bounded endpoint terms. The regime frequencies and pair frequencies converge by the strong law for the exogenous two-state chain. The same two norm bounds applied to sample averages prove the claim.

## How the numerical inequalities are proved

Run python3 certify.py in this directory. It requires only standard Python. The code uses intervals with integer endpoints scaled by $10^{14}$, including outward rounding of products and reciprocals. Exponentials are monotone. At each endpoint $|t|\le5$ the degree-40 Taylor series is evaluated by interval arithmetic with one extra unit of the last place on each side. The omitted absolute tail is at most $(5^{41}/41!)(42/37)<10^{-14}$ by a geometric series. The productivity coefficient is bracketed by raising 1.052591 and 1.052592 to the 25th power. The stock range for both $x$ and $y$ is contained in $[3.58,4.80]$ in logs, as is $y_0$ by convex combination.

For an independent check, let primes denote derivatives in $y$. They satisfy
$$
 T_j'=(s_j'+d_jf_j-T_jr_j')/r_j,\qquad
 T_j''=(s_j''-d_j^2 f_j-2T_j'r_j'-T_jr_j'')/r_j .
$$
The check evaluates $A_{yy}=-N_G(x)e^{x-y}+\sum Q_{Gj}T_j''$ over the whole box, obtaining an upper bound of $-.259046$. It also checks the bounds on $w$. At $y_0$, cells of width .01 for $x$ and .07 for $z$ prove the bounds on $A_y$ and the sharper $w_j(y_0)\le1.02$.

For $h(x)=A(x,y_0)$, increasing $\Delta$ increases $h$. Increasing $z$ increases $h$ too since
$$
 h_z=d_G A_y-\sum_j Q_{Gj}d_j w_j(y_0)
 \ge d_G[1.02-1.02(7/8+(1/8)(36/37))]>0.
$$
Also $h_{d_G}=(z-x)[A_y-(7/8)(1-d_G)w_G(y_0)]$ and $h_{d_B}=-(z-y_0)w_B(y_0)/8$. The bracket is positive. Thus only the two opposite corners of the slope rectangle and the top endpoints for $z$ and $\Delta$ need testing. On each .002-wide cell in $x$ the program uses the value at the center plus the derivative interval times $[-.001,.001]$, with
$$
 h_x=-(.975+.36s_G(x))e^{x-y_0}+(1-d_G)A_y .
$$
All comparisons are on closed intervals. The transcript checked.txt records the finer residual margins. No floating-point approximation or simulated path is a premise.

## The printed 1998 coefficients

Krusell and Smith, *Income and Wealth Heterogeneity in the Macroeconomy*, Journal of Political Economy 106 (1998), p. 877, DOI 10.1086/250034, print the good pair $(.095,.962)$ and bad pair $(.085,.965)$, with simulated regression standard deviations .0028% and .0036% respectively. Use those decimal coefficients literally as an illustration. Rescaling both labor units and capital by $e^\eta$ adds $d_i\eta$ to each intercept. The resulting good fixed log capital is $z=2.5+\eta$ and $\Delta=.0025$ exactly. Under the .3271 employed labor normalization of the [GDSGE replication](https://www.gdsge.com/example/KS1998/KS1998.html), $\eta=\log((10/9)/.3271)$ lies between 1.222 and 1.223. Thus the first row applies.

The printed three-decimal coefficients cannot be identified with the underlying unrounded fit. At log capital around 2.46 in the smaller units, simultaneous changes of .0005 in each of two slopes and two intercepts can change the inter-regime forecast spread by about .00346. This matters relative to the spread in the table. The bound for the displayed coefficients neither contradicts the paper's simulated standard deviations nor gives a lower bound for all log-linear rules. In particular, forecasts with a larger good-to-bad growth gap may evade every row.
