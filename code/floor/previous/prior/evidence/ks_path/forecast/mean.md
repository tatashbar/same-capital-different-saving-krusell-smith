# Error as a function of mean capital

For the one-sided forecast $\widehat q=p_i^*(K)=F_i(K)-V_i(K)$ from forecast.md, let $\mu$ be the stationary expectation of capital. The stationary forecast errors satisfy
$$
 E|\widehat q/q-1|\le E|\log(q/\widehat q)|
 \le .000895(\mu-39)-.0002095.
$$
In particular $\mu\ge70229/1790$. The following are implications of the theorem. The assumed upper bounds on the stationary mean in the left column have not been established.

| If the mean is at most | Upper bound on mean absolute relative error | Upper bound on mean absolute log error in millionths |
|---:|---:|---:|
| 39.30 | .0059% | 59 |
| 39.50 | .0238% | 238 |
| 40.00 | .06855% | 685.5 |
| 40.35 | .099875% | 998.75 |

## Proof

The certificate in forecast.md gives $0<p_i^*(K)\le q$. Thus $|\widehat q/q-1|=1-\widehat q/q\le\log(q/\widehat q)$, and the logarithmic error never changes sign. Put $g_i(k)=\log(k/p_i^*(k))$. On $36\le k\le50.9$,
$$
 g_i(k)\le c_i+.000895(k-39),\qquad
 c_B=.002517,\quad c_G=-.002936.
$$
To verify this bound, check the same .02 grid as for the forecast. At each node use a lower price evaluation for $p_i^*$, denoted by $p^-$. With $x=1-p^-/k$, the program verifies $|x|<.02$. Then
$$
 g_i(k)\le -\log(1-x)\le x+x^2/(2(1-|x|)).
$$
This follows by bounding each term of the logarithm series from the second onward by $|x|^n/2$. Between grid points use $p_i^*\ge36$, $|(p_i^*)'|\le1$ and $|(p_i^*)''|<.0013$ proved in forecast.md. Thus $|g_i''|\le2/36^2+.0013/36<.0016$. The possible interpolation loss is at most $.0016(.02)^2/8$. File mean.py checks the resulting minimum margins of at least 177 and 279 billionths using only integers and rationals.

For every horizon $n\ge1$ sum on an actual path to get
$$
 \frac1n\sum_{t=0}^{n-1}|\log(K_{t+1}/\widehat K_{t+1})|
 \le\frac{\log(K_n/K_0)}n+
 \frac1n\sum_{t=0}^{n-1}c_{i_t}+
 .000895\left(\frac1n\sum_{t=0}^{n-1}K_t-39\right).
$$
This uses the telescoping sum of log growth. Taking expectations under stationarity cancels the boundary term. The stationary regime masses give $(c_B+c_G)/2=-.0002095$, proving the claim. Almost surely, regime frequencies approach one half by the finite-state Markov chain law of large numbers. Since the boundary term tends to zero, the same bound holds for the limsup of empirical absolute errors with $\mu$ replaced by the limsup of empirical mean capital. The latter need not equal $\mu$ in a nonergodic economy.

The statistic here is an average absolute error, with a different rule from the two-sided estimates in forecast.md. It does not imply a small worst-case error or an equally small root mean square error. Run **python3 mean.py** here and compare with mean.txt.
