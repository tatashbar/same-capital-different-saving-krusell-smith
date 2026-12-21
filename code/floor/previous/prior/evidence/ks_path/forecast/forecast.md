# An unconditional one-quarter bound along the stationary path

Take the stationary log benchmark of R. Use the separate stock and excess-wealth proof
$$
 36.23<K\le53,\qquad T_{18}=E[(a-18)_+]\le37.1
$$
where $E$ is the cross-sectional average at the current history. Neither an exact forecast nor connected support is needed. Capital is measured in the same units as in R.

## Rules and error

Let $q$ be realized next-quarter capital. The following simple affine predictions satisfy the indicated bounds on $|\widehat q/q-1|$ almost surely, simultaneously at all dates.

| Regime | Prediction | Absolute relative error |
|---|---|---:|
| Recession | $1.32703+.967818K$ | at most .4431% |
| Expansion | $1.46314+.969074K$ | at most .3716% |

The stationary root mean square of this relative error is at most **.4089%**. This is an expectation bound. Each regime has stationary mass one half, so square the two unrounded upper bounds, take their average, then take the square root. No ergodicity premise is needed. The piecewise rule below gives a slightly smaller uniform bound of **.4383%**. The proof also yields $K\le50.9$. These bounds do not demonstrate simulation-scale accuracy.

## A sharper aggregate consumption ceiling

Take $V_i(k)=10^{-7}\sum_{j=0}^6 v_{ij}((k-44)/10)^j$ on $[36,53]$ using the rows

~~~text
30441808   4324611   -148811   16176   -2257   362   -53
30660267   4333340   -149583   16281   -2272   368   -56
~~~

Write $p_i^*(k)=F_i(k)-V_i(k)$, $B_j(x)=V_j(x)/(.99R_j(x))$. The claim is
$$
 V_i(k)\ge\sum_j Q_{ij}B_j(p_i^*(k)).
$$

Here are details of the scalar certificate in polynomial.py. The absolute value of the polynomial argument is at most one. Bound each nonconstant term by its absolute coefficient. Applied to the polynomial and its first two derivatives this gives $0<V<4$, $.039<V'<.048$ and $-.0005<V''<0$. The endpoint checks give $.99<R<1.02$. Thus $0<(p_i^*)'<1$, and the endpoint checks place its range in $[36,53]$. From $R'=-.64(R-.975)/k$ and $R''=-1.64R'/k$ we get $|R'|\le.0008$, $|R''|<.000037$ and $|(p_i^*)''|<.0013$. For $B_j$ the first derivative is positive and bounded above by $(.048/.99+4\cdot.0008/.99^2)/.99<.053$. Its second derivative in absolute value is bounded above by
$$
 \frac1{.99}\left(\frac{.0005}{.99}+\frac{2\cdot.048\cdot.0008+4\cdot.000037}{.99^2}
 +\frac{8\cdot.0008^2}{.99^3}\right)<.0008.
$$
The proposed inequality's left minus right therefore has second derivative in absolute value below $.0005+.0008+.053\cdot.0013<.0014$. Its margin on the .02 grid is at least 681 billionths by directed comparison, evaluating $p_i^*$ upwards for the increasing $B_j$. The possible interpolation loss $.0014(.02)^2/8$ is only 70 billionths.

Let $D$ be the essential supremum of $(C-V_i(K))_+$, finite by the resource bound. At a history with $\delta=C-V_i(K)>0$, the true next stock is $q=p_i^*(K)-\delta$. By integrated Euler, $C\le\sum_jQ_{ij}(V_j(q)+D)/(.99R_j(q))$. Since $B_j'\ge.039/(.99\cdot1.02)>.038$, substitution yields
$$
 (1+.038)\delta\le D/(.99\cdot.99).
$$
Taking suprema forces $D=0$. Hence $q\ge p_i^*(K)$.

## Household and asset bounds

Use the current-stock lower and upper cash policy method of the stationary wealth-tails appendix. The changes are as follows.

1. Start with stock ceiling $H=53$ and both jump ceilings $.89$ from the width appendix. Lower stock nodes run from 36 through 53 in increments of .02. Round $p_i^*(l)$ downward to an available node on each transition. Use 1,250 lower Euler updates starting at $.01x$ with initial saving knots .001 through .029, then geometric steps by 1.035 rounded to nearest $10^{-8}$ until reaching 200. The concave interpolation and final ray of slope .01 are unchanged. The upper cash curves use the descending stock ceilings, per-regime jump bounds and cash knots of the tails appendix.
2. Use the same minimum saving labels $n(a)=\min(2000,\lfloor100a\rfloor)$ and 500 iterations of the backward employment mixtures as in that appendix. The resulting upper CDF in each state $v=(i,e)$ is rounded up from trillionths to hundred-millionths and called $A_v$. In particular every nondecreasing array $z$ has conditional mean at least $\sum_n z(n)(A_v(n)-A_v(n-1))$, by summation by parts. Use $A_v(-1)=0$. Denote by $J_i$ the sum of these estimates weighted by the two employment shares.

3. For each stock cell $[l,h]$, state $v=(i,e)$ and label $n$, bound
$$
 g_e(a)=c_{ie}(R_i(K)a+ey_i(K))-.01R_i(K)a
$$
from below at $a=n/100$ by $b_e(n)=L_v(l,x+ey_i(l))-.01x$ where $x=R_i(h)n/100$. Round the inputs and lower consumption curve downward and the subtraction upward in magnitude. The slope bound implies that $g_e$ is nondecreasing, so take the largest lower bound through each label. True $g_e$ is also concave in assets.

4. For $\lambda\in\{0,.01,.015,.0175,.02,.0225,.025,.0275,.03,.035\}$ set $z_e(n)=b_e(n)-\lambda\min(n/100,18)$. For $n<1800$, replace this by $\min(z_e(n),z_e(1800))$. Now for **every** $a\ge n/100$,
$$
 g_e(a)-\lambda\min(a,18)\ge z_e(n).
$$
Indeed on $[n/100,18]$ the left side is concave, and above 18 it is nondecreasing. For $n\ge1800$ only the second property is needed. Take the largest corrected value through each label. Since the population mean of $\min(a,18)$ equals $K-T_{18}\ge l-37.1$, a valid residual lower bound is
$$
 D_i(l,h)=\max_{\lambda}\left\{\lambda(l-37.1)+J_i[z_e]\right\}.
$$
There is no assumption that actual assets lie in any finite grid.

5. Bound the increase $q-K$ by the maximum on the cell of the tangent at $l$ to $.9964Y_i(K)-.03475K$ minus $D_i(l,h)$. Round this upper bound up to millionths. This uses exactly the resource constraint and the capital-income term removed in step 3. Denote the resulting jump by $d_i(l,h)$. Decrease $H$ to the minimum of itself and the next tenth at or above
$$
 \max\{h+\max_i d_i(l,h):\max_i d_i(l,h)\ge0\}.
$$
No increase can land above this ceiling. Any move ending above it decreases by a uniform strictly positive amount from a finite set, and no move from below can cross above it. Stationarity therefore implies the new bound. Recompute upper curves and CDF bounds using the new jumps and $H$. All three passes use the same household lower tables.

## Checking the forecasts

The successive input ceilings are 53, 51.2, 50.9. The last pass leaves 50.9 unchanged. In forecast.csv the first two columns give $50l,50h$, and the last two give $10^6d_B,10^6d_G$. Use any row containing $K$. Set
$$
 L=p_i^*(K),\qquad U=K+d_i(l,h),\qquad \widehat q=\frac{2LU}{L+U}.
$$
The realized stock lies between $L$ and $U$. The relative error is at most $(U-L)/(U+L)$. This ratio is bounded by $r$ precisely when $(1-r)U\le(1+r)L$. Since $|(p_i^*)''|<.0013$, the chord through lower endpoint evaluations of $L$ reduced by $10^{-7}$ lies below $L$ throughout the cell. Indeed $.0013(.02)^2/8<10^{-7}$. Here a lower endpoint evaluation uses the 25th root rounded down to monetary units of $10^{-8}$. With this chord substituted on the right, checking both endpoints suffices by affinity. The worst checked relative bound rounds up to 4383 millionths.

For the affine predictions $f_i$ the analogous tests are $(1-r)U\le f_i$ and $f_i\le(1+r)L$. Use the same lower chord. File affine.py checks both inequalities at every endpoint, reporting each largest bound rounded up. The RMS bound uses the exact maximum in each regime before rounding.

## Reproduction

Run **sh run.sh** and **python3 affine.py** in this directory. The first compares regenerated tables and output with forecast.csv and checked.txt. The second uses forecast.csv and should match affine.txt. Use Python 3.10 or newer with NumPy, g++ supporting OpenMP, signed 128-bit integers and undefined-behavior sanitizer checks. The polynomial and affine coefficients were found numerically. All acceptance tests here use integers or rationals. CDF and cash arithmetic follows the tails appendix. The code checks interpolation products below $2^{62}$. In each projected expectation the integer weights sum to $10^8$ and each residual has absolute value below $6\cdot10^8$, safely inside signed 64-bit accumulation.
