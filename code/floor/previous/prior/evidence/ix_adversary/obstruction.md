# Why the aggregate inequalities cannot give a 50 ppm RMSE floor

Take the stationary log benchmark's aggregate chain, resource identity, stock bounds, one-quarter bounds listed below and a strengthened harmonic Euler inequality. Within that larger class, a pair of permitted slopes with unrestricted expansion intercept gives RMSE below 11 ppm (0.0011%), and even arbitrarily small. Yet **every continuous pair** of forecasts has worst-case absolute log error at least 47 ppm, retaining the earlier exclusion at a factor of 1.00004. This rules out a deduction from those constraints alone. No household policies or distributions are specified. This is **not an equilibrium counterexample**.

## Dynamics

Use natural logarithms, one ppm equal to $10^{-6}$, and regimes $B,G$ with transition probabilities $Q_{ii}=7/8$, $Q_{ij}=1/8$ for $j\ne i$. Put
$$
d=(.035,.038),\quad p=(.005080,0),\quad z=3.762,\quad r=.000047.
$$
For $x=\log K_t$ set
$$
u=d_i(z-x)-p_i+e_t,\qquad y=x+u=\log K_{t+1},\qquad i=i_t.
$$
The forecast drops $e_t$, giving slopes $.965,.962$. The expansion fixed point exceeds 3.725 in logs. Require $|e_t|\le r$, $|e_{t+1}-e_t|\le .00000074$. The interval from $z-(p_B+r)/d_B$ to $z+r/d_G$ contains every update's fixed point, hence is invariant. All maps contract by at least a factor of $.965$ in the sense that their Lipschitz constants are at most $.965$. Composing from the infinite past thus defines a unique bounded stationary solution for stationary errors constructed below.

## Small average error and large worst-case error

On the two-sided stationary chain write $s_t=1$ for expansion and $-1$ for recession. Choose $N\ge128$, $h=N+272$. At time $t$ inspect earlier endpoints $a<t$. An endpoint qualifies if there is an integer $n\ge h$ such that the $n$ shocks ending at $a$ have the same sign and $t-a\le2n$. Put $v_t=s_a$ for the earliest qualifying endpoint. If there is none, put $v_t=s_{t-1}$. The probability that any endpoint qualifies is bounded by
$$
D_h=\sum_{n\ge h}2n(7/8)^{n-1}
=2(7/8)^{h-1}(8h+56)\le D_{400}<10^{-18}.
$$
Indeed there are at most $2n$ candidate endpoints per length. The finite expected number of qualifying pairs gives a well-defined earliest endpoint almost surely. Define
$$
 e_t=\frac{r}{N}\sum_{j=0}^{N-1}v_{t-j}.
$$
The increment is at most $2r/N<.00000074$. Both capital and $e_t$ depend only on shocks strictly before $t$.

The sign correlation at lag $k$ is $(3/4)^k$, by conditioning successively on the previous sign. Hence the mean square of the ordinary average of $N$ signs is at most $(1+2\sum_{k\ge1}(3/4)^k)/N=7/N$. Since $\|v_t-s_{t-1}\|_2\le2\sqrt{D_h}$, the triangle inequality gives
$$
 \|e_t\|_2\le r\left(\sqrt{7/N}+2\sqrt{D_h}\right)<11\cdot10^{-6}
$$
and this bound tends to zero. The construction is a measurable function of an ergodic chain commuting with time shifts. Thus the same RMSE holds in the long run almost surely.

For either sign $\sigma$ take constant $e=\sigma r$. The two maps send the interval between their fixed points onto two overlapping subintervals, because $.965+.962>1$ and the outer endpoints are fixed. This interval contains $[3.62,3.76]$ for either sign. Given $x_*$ in that common interval, take any $L$ successive inverse branches staying in the fixed-point interval. The resulting length-$L$ forward word brings every starting point in the larger invariant interval within $.15(.965)^L$ of $x_*$, since its diameter is less than $.15$.

That word has positive probability with $e_{-L}=\cdots=e_0=\sigma r$. End a homogeneous block of sign $\sigma$ at $a=-L-N$. Choose its length $n\ge h$ with $2n\ge L+N$, starting at $b=a-n+1$. Require no endpoint before $b$ to qualify at $b$, an event of probability at least $1-D_h$. Those endpoints cannot qualify later. Prescribe the block, fill the gap arbitrarily, then prescribe the desired word at $-L,\ldots,-1$ and either current regime at 0. Every such finite continuation has positive conditional probability. At each time $-L-N+1,\ldots,0$ endpoint $a$ qualifies, and any earlier qualifying endpoint is in the block and has its sign. This proves the assertion about $e$.

Let $L$ tend to infinity. At the same $x_*$ and either regime the support therefore contains two successor logs separated by $2r$. Any continuous forecast makes absolute error at least $r$ at one of them. By continuity and support, errors larger than any threshold strictly below $r$ have positive probability.

## Exact checks of the retained economic inequalities

Let $A_B=.99$, $A_G=1.01(16/15)^{16/25}$, $S_i(x)=A_i\exp(-.64x)$, $F_i(K)=K(.975+S_i(x))$, and $\rho_i(K)=.99(.975+.36S_i(x))$. Write $q=\exp y$ and $C=F_i(K)-q$. With $C'_j$ denoting consumption following shock $j$, define
$$
 J=\left(\sum_jQ_{ij}\frac{\rho_j(q)}{C'_j-.000100}\right)^{-1}.
$$
The deduction $.000100$ exceeds every entry of the earlier conditional loss matrix. By the arithmetic-harmonic mean inequality $C\le J$ also implies the integrated Euler upper bound $C\le\sum_jQ_{ij}C'_j/\rho_j(q)$.

Run `python3 check.py` in this folder with `forecast.csv` copied unchanged from the one-quarter note. Write $V_i$ for that note's consumption ceiling, $P_i$ for the pooled polynomial and $U_i$ for the cell-specific upper bound on $q-K$ in the CSV, in levels. Their coefficients and scales are in the verifier. The following are strict lower margins rounded down, valid at every history. It also verifies $37.1\le K\le43.2$ and $2\le C\le4$.

| Quantity | Recession | Expansion |
|---|---:|---:|
| $(J-C)/q$ | .00000850 | .00000833 |
| $V_i(K)-C$ | .02074 | .01799 |
| $P_i(K)-(.000660,.000590)_i-C$ | .01986 | .01718 |
| $U_i-(q-K)$ | .26237 | .21283 |

Over $x\in[3.6154,3.7633]$ use cells of width $.0004$ extending the final one if necessary. To lower-bound $J$, replace the next perturbation by its upper bound $e+.00000074$, making future consumption smaller. For each child write
$$
 t_j=S_j(y),\quad f_j=\exp(d_j(z-y)-p_j+e+.00000074),\quad
 c_j=.975+t_j-f_j-.000100\exp(-y),\quad R_j=.99(.975+.36t_j).
$$
Then $(J-C)/q\ge H=1-(.975+S_i(x))\exp(-u)+1/v$ where $v=\sum_jQ_{ij}R_j/c_j$. At fixed $e$,
$$
 D_j=\partial_y(R_j/c_j)
 =\frac{-.99(.36)(.64)t_j-(R_j/c_j)(-.64t_j+d_j f_j+.000100\exp(-y))}{c_j}.
$$
Therefore
$$
 H_x=(.64 S_i-d_i(.975+S_i))\exp(-u)
      -(1-d_i)\sum_j Q_{ij} D_j/v^2,
$$
$$
 H_e=(.975+S_i)\exp(-u)-\sum_j Q_{ij}(D_j+R_j f_j/c_j^2)/v^2 .
$$
The code evaluates $H$ at the cell midpoint and $e=0$, adding derivative enclosures times the full possible displacements in $x,e$ by the mean-value theorem. For the other rows it evaluates the expressions directly on each cell, checking every intersecting CSV cell. All intervals have outward rounding at scale $10^{14}$. Exponentials use degree 40 and absolute remainder at most $5^{41}\cdot42/(41!\cdot37)<10^{-14}$ for arguments bounded by 5. The enclosure of $A_G$ uses 25th powers. The proof checks the continuum of inputs and requires no simulation.
