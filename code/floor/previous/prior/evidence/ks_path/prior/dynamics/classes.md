# Distribution restrictions and forecasts beyond one quarter

This supplement answers A3, A7 and A9 for the log benchmark. All certificate decisions use integers or rationals. The survey comparison uses published estimates. The existence proof is separate.

## The six profiles

Write $K$ for mean assets, $X=a/K$ and $T$ for the combined share of the richest tenth, splitting ties. A row limits the percentage of the population with $X$ **strictly below** each threshold. Each can be combined with $T\le .30$ or left uncapped.

| Profile | .05 | .10 | .15 | .25 | .40 | .50 | .65 | .75 | .85 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Unrestricted lower tail | — | — | — | — | — | — | — | — | — |
| Broad | 5 | 10 | — | 25 | — | 50 | — | 75 | — |
| Strong | 1 | — | 5 | 10 | 25 | — | 50 | — | 75 |

These are sensitivity tests. Concave consumption makes the aggregate lower bound especially sensitive to very low cash. The cap guarantees a minimum of 70% of wealth among the bottom 90%. The thresholds are nested research choices. The unrestricted row without the cap is the only one of these six restrictions guaranteed at every date from arbitrary admissible starts. The stock range $36\le K\le45$ of the original table is a separate condition.

## What U.S. data say

The Federal Reserve's [2025 Survey of Consumer Finances report](https://www.federalreserve.gov/publications/files/scf26.pdf), Tables 2 and A.2, gives the following estimates for family net worth in 2025 dollars. These are point estimates with rounding and survey uncertainty.

| Survey | Overall mean | 25th percentile | 5% of mean | Mean of richest tenth | Implied share of richest tenth |
|---|---:|---:|---:|---:|---:|
| 2022 | \$1,164,100 | \$29,600 | \$58,205 | \$8,547,500 | about 73.4% |
| 2025 | \$1,241,500 | \$27,900 | \$62,075 | \$8,975,200 | about 72.3% |

The last column is one tenth of the top group's mean divided by the overall mean. At least about a quarter of families fall below the 5% threshold, far beyond either limit. Both profiles and the cap fail for this measure. The data include negative holdings, with the bottom quarter's mean below zero in both surveys. Raw family net worth therefore fails even the model's nonnegative-asset premise. A different wealth definition requires fresh data and an explicit mapping.

## Model and auxiliary bounds

Gross return, employed income and total resources at regime $i$ and stock $k$ are
$$
Y_i=z_i k^{9/25}L_i^{16/25},\quad R_i=d+(9/25)Y_i/k,\quad
y_i=(32/45)Y_i/L_i,\quad F_i=dk+Y_i,
$$
where $z=(.99,1.01)$, $L=(1,16/15)$ and $d=.975$. Employment is $e=0,1$ with employed mass $.9,.96$ in bad and good states respectively. The probabilities in order $BU,BE,GU,GE$ are
$$
P=\frac1{11520}\begin{pmatrix}
6048&4032&360&1080\\
448&9632&24&1416\\
1080&360&3360&6720\\
105&1335&280&9800
\end{pmatrix}.
$$
Aggregate transitions $Q$ have diagonal $7/8$. Employment flows after any personal history conditional on regime transition $i\to j$ divide the corresponding entries by $Q_{ij}$. Households choose nonnegative saving $s$ and consumption $c=x-s$ with cash $x=R_i a+ey_i$, discount $\beta=.99$ and log utility. Initial cash is positive almost everywhere. Assume household optimization of finite value, no other aggregate shocks and market clearing $K'=\int s=F_i(K)-C$.

The verifier rebuilds its own coarser tables with the following arguments from the bands proof.

1. Consumption is increasing and concave in cash, with slopes between $.01$ and 1. The finite-horizon induction uses $J_v(s)=(\beta\sum_jP_{vj}R_j/c_j(R_js+e_jy_j))^{-1}$ and $x=s+J_v(s)$. The harmonic mean is increasing and concave, so inversion gives increasing convex saving. The lower bound $c\ge.01x$ follows from $J_v(s)\ge.01s/\beta$, starting from terminal $c=x$. A smaller secant slope would violate this bound at large cash. These properties pass to infinite optimizers by the convergence and uniqueness argument of the existence note.
2. On the aggregate tree $C\le\sum_jQ_{ij}C'_j/(\beta R_j(K'))$ by harmonic-to-arithmetic mean comparison and exact flows. Put $b=.04525$, $u=(.9375,.9485)$, $A_i=bF_i+u_i$ and $p_i=F_i-A_i$. The polynomial check in common.py verifies $\sum_jQ_{ij}A_j(q)/(\beta R_j(q))\le (u_i+bq)/(1-b)$ for every $q>0$. It multiplies through by positive return denominators after setting $t=q^{1/25}$ and checks positive polynomial coefficients on the transformed intervals cut at $0,1.14,1.15,1.16,1.17$ and infinity. If $K_0\le120$, $K'\le F_G(K)$ keeps $K\le400$, so $D=\sup(C-A_i)_+$ is finite. Substitution gives $D\le (1-b)D/(\beta d)$ and therefore $D=0$. Thus $K'\ge p_i(K)$, with $p_i$ increasing and $p_i(36)>36$.
3. On floors $k=36,36.05,\ldots,45$, round $p_i(k)$ down to an available floor. For the child $J_v$ calculation use return rounded up and income down at that new floor with the previous lower curves, initially $.01x$. This gives a lower value since $c(rs+y)/r$ decreases with $r$ by concavity and increases with $y$. A lower value $w\le J_v(s)$ certifies $c(s+w)\ge w$ by inversion. Join retained knots by chords and continue with slope $.01$. Write $L_{ie}$ for the resulting curve at the relevant floor.
4. The interval $[36,120]$ is invariant in mean capital for any allowed population. The lower endpoint was proved above. For $K\le116$, $\beta F_G(116)<120$ and $s\le\beta x$. For $116\le K\le120$ use the lower curves at 45. The slope bound gives $C\ge.01R_i(K)K+m_E L_{iE}(y_i(116))$, with $m_E$ the employed mass. The expression $F_i(K)-.01R_i(K)K=\beta dK+(1-.01\alpha)Y_i(K)$ increases, and its value at 120 less this labor term is below 120 by kernel.py.
5. For upper consumption curves use the same $J_v$ at the return rounded down and income up at 120, with upper child curves. When $w\ge J_v(s)$, actual consumption at cash $x$ is at most $\max(x-s,w)$. If actual savings reach $s$, use the budget. Otherwise use monotonicity of $J_v$. Minimize these bounds with the budget, initially using only the budget. The initial positive saving ordinates of 100,000 exceed every first child cash query because trial saving is at most 300, returns below 1.1 and income below 6. This defines upper curves $U_{ie}$ with $x-U_{ie}(x)$ nonnegative and increasing. Both C++ recursions keep their best bounds and check stabilization at fixed resolution. Every individual cash level remains admissible. The step choices affect sharpness alone.

## Explicit one-quarter violations

All examples start with $K=39$ in bad times. All their successors remain inside $[36,45]$ since $p_B(39)>36$ and $F_B(39)<45$.

**Lower tails.** Choose a group of unemployed households of total population mass $p$ and give each exactly $1.95=.05K$ in assets and everyone else $(39-1.95p)/(1-p)$. Set $p=.10$ for broad and $p=.05$ for strong. Assign remaining employment labels to match the required shares. The poor group is exactly at the first threshold and its mass is no larger than the next allowed share. Everyone else is above the mean. The richest tenth holds less than 12%. At the poor group's cash the lower consumption curve implies saving at most $1.2230182$, while $.05K'\ge1.9450603$. The first threshold therefore fails under either next regime. This covers four profiles, with and without the cap.

**Top cap alone.** Give almost everyone $l=7K/9$, except for an employed mass $\eta=10^{-12}$ at $a=l+(K-l)/\eta$. The mean is $K$ and the top tenth holds $.1l+K-l=.30K$. This is a deliberately extreme admissible start. Let $s_E,s_U$ denote savings at $l$ in the two employment states, and $s_R$ saving per rich household. The lower curves imply
$$
s_E\le30.6053755,\qquad s_U\le28.0361800.
$$
To bound the rich group, let $D_t$ be the product of inverse gross returns at dates 1 through $t$, with $D_0=1$. Iterated Euler gives $\mathbb E[1/(D_tc_t)]=\beta^{-t}/c_0$, hence $\mathbb E[D_tc_t]\ge\beta^tc_0$. Sum discounted budgets through date 399, discard final assets, and use $y<6$ and $R\ge d$. Thus
$$
c_0\le\frac{1-\beta}{1-\beta^{400}}
\left(x_0+6\sum_{t=1}^{399}d^{-t}\right).
$$
This is a finite inequality on the infinite optimal plan and yields $\eta s_R\ge8.6570874$. Select the rich group and another $.1-\eta$ employed mass. The amount they hold next quarter minus $.30K'$ equals
$$
.70\eta s_R-(.17+.70\eta)s_E-.03s_U\ge .0159619.
$$
The displayed bound allows for the rounded inputs above. Using unrounded inputs the verifier gives at least .0159620. The richest tenth holds at least this selected group's amount. The cap is not preserved. No conclusion is drawn about the frequency of these examples under a stationary law.

## A class that does persist

Define $p_0=3/8$, $p_1=59/64$. For current state $j,e$ the probability of previous employment given the preceding regime $i$ is $m_{i1}P_{i1,je}/(Q_{ij}m_{je})$ by conditional flows, with $m_{ie}$ the respective employment masses. Taking the minimum over $i,j$ gives $p_e$ in the code.

Set $a_0=0$. Compute $a_n$ by taking $x=ra_{n-1}+y$ with $r=\min_i R_i(120)$, $y=\min_i y_i(36)$, and setting $a_n=\min_i\{x-U_{i1}(x)\}$, rounding down. These floors increase. An invariant class consists of $36\le K\le120$ and
$$
 \Pr(a\ge a_n\mid e)\ge p_e p_1^{n-1}
 \quad(e=0,1,\ n=1,\ldots,10).
$$

Indeed every employed household saves at least $a_1$. For higher $n$, the fraction of employed parents at or above $a_{n-1}$ is at least $p_1^{n-1}$. Conditional employment transitions preserve this fraction within each child group descended from those parents because the transition probabilities are independent of assets given current employment. Multiplying by the share of employed parents in each child group proves the claim. Iterating from no restrictions establishes each inequality after $n$ quarters. The class is entered by quarter 10 and holds at every later date. Equally endowed households with $K=39$ also belong from the start.

For example $a_1\ge.4432682$, $a_{10}=.91$ and the unconditional guaranteed masses are at least $.8671875$ and $.4170242$ respectively. Put $\nu_n=(.1p_0+.9p_1)p_1^{n-1}$. Outside the top tenth at least $(\nu_n-.1)_+$ households clear threshold $a_n$. Summing incremental floors gives
$$
T\le 1-\frac{\sum_{n=1}^{10}(a_n-a_{n-1})(\nu_n-.1)_+}{120}\le .9947362.
$$
This is a weak but permanent cap. It cannot justify 30%. Even the highest floor here lies below 5% of the smallest mean. These arguments prove neither original profile on stationary support. They do prove the weaker class on any stationary law supported in $[36,120]$ by ten-step invariance.

**Stationary scope.** In fact every stationary equilibrium with finite strictly positive capital lies in the required stock range almost surely. The comparison $K'\le F_G(K)$ gives $K\le400$ by stationarity because the upper comparison decreases geometrically outside 400 and maps 400 below itself. Similarly unemployment probability above .03 gives $1/c\ge .03\beta/s$ by Euler, hence $K'\ge .02F_B(K)$. This lower comparison has growth ratio above one below $10^{-4}$ and maps that point above itself. Thus the stationary essential infimum $m$ of capital is positive. Taking histories with $K'\to m$ in aggregate Euler and using $C\ge F_B(m)-K'$ and $C'_j\le F_G(K')-m$ yields
$$
\beta R_B(m)[F_B(m)-m]\le F_G(m)-m.
$$
If $m\le4$, the ratio of the two net outputs is at most $1+.062592/(.99-.025\cdot3)<1.08$ since $4^{16/25}<3$, whereas $\beta R_B(4)>1.08$. Thus $m>4$. The polynomial stock floor holds on the stationary tree by the same bounded-supremum argument. For $K\ge4$, $p_G\ge p_B$ since $.95475(.062591)>.9485-.9375$. Both $p_B(4)>4$ and $p_B(36)>36$. Concavity and monotonicity give $m>36$ by taking infima. Finally $\beta dk+(1-.01\alpha)Y_i(k)-k$ decreases on $k\ge120$, since $Y_i(120)<7$ makes its derivative negative at 120. The employed consumption lower bound used at 120 holds at all larger stocks. The positive margin at 120 therefore implies a uniform downward step above 120. The interval absorbs every path from the stationary stock range, proving the assertion. Thus the ten weak floors and the weak cap hold almost surely at all dates of every such stationary equilibrium.

## How to propagate a class without assuming persistence

Keep a capital interval $[l,h]$, nondecreasing lower asset floors $z_0,\ldots,z_{99}$ on successive population hundredths ordered by wealth, and an upper bound $D$ on total assets of the richest tenth. Initially $l=h=K_0$, $D=.30K_0$ if capped, otherwise $D=K_0$. Set $z_j$ to $K_0$ times the largest threshold permitting at most $j$ percent below it, or zero if none.

At regime $i$ use $r=R_i(h)$, $R=R_i(l)$, $y=y_i(l)$ and $Y=y_i(h)$ with lower-case quantities rounded down and upper-case up. Use lower curves at the largest floor no greater than $l$. Write $u$ for unemployment in percentage points (10 or 4) and
$$
g_e(a)=ra+ey-U_{ie}(ra+ey).
$$
Set
$$
z'_j=\max\{\min_e g_e(z_j),\ g_1(z_{j-u})\},
$$
omitting the second term if $j<u$. At most $j$ percent have assets below $z_j$. The second term discards at most $u$ percent unemployed and at most $j-u$ percent below the earlier floor. Thus each term separately bounds the new quantile. Set
$$
D'=\min(h',\beta R D+.1[Y-L_{i1}(Y)]).
$$
Every selected tenth has initial assets at most $D$ in total. Saving rises with cash at slope at most $\beta$. At zero assets the employed save at most $Y-L_{i1}(Y)$ by evaluating the true saving function at higher cash. The unemployed save zero at zero cash. This proves the update even when ranks change.

For any real offset $v$ put
$$
H(a)=\min\{L_{i0}(ra)+v,L_{i1}(ra+y)\}-.01ra.
$$
Both candidates after subtraction are increasing and concave. The minimum has the same properties. The true consumption residual $c-.01R_i(K)a$ is at least $H(a)-v$ if unemployed and $H(a)$ if employed by the slope bound and monotonicity. Define
$$
B_v=\frac{\sum_{j=0}^{99}H(z_j)-uv}{100}
+\left(l-D-\frac{\sum_{j<90}z_j}{100}\right)_+
\frac{H(10D)-H(z_{89})}{10D-z_{89}}.
$$
Omit the last term if $10D\le z_{89}$. Every bottom-90% asset is at most $10D$, since the entire top tenth is at least that asset. On each lower bucket the secant slope from $z_j$ to $10D$ is no smaller than the one shown by concavity. Aggregate excess of bottom wealth over its floors is at least the displayed positive part because that group owns at least $l-D$. Integrating establishes $B_v$ as a lower residual. The program maximizes over offsets given by differences between the two curves at ranks $0,4,9,24,49,74,89,99$ and at $10D$. Each offset is separately valid.

Since $\beta dK+(1-.01\alpha)Y_i(K)$ increases, take
$$
l'=p_i(l),\qquad h'=\min(120,\beta dh+(1-.01\alpha)Y_i(h)-\max_v B_v).
$$
Round $l',z'$ down and $h',D'$ up. For unknown future regimes combine both outcomes by the smaller lower endpoints and rank floors and larger upper endpoints and top bounds. Induction proves validity at every finite horizon without assuming later wealth profiles. If the full regime sequence is specified use the corresponding branch at each step.

## Forecasts with future shocks unknown

For each horizon $n$ forecast $(l_n+h_n)/2$ and certify absolute error at most $(h_n-l_n)/2$. The bounds include variation from unknown future shocks as well as the unknown wealth distribution. They do not measure the component attributable solely to wealth. Below are upper bounds as percentages of initial capital, rounded up, at $K_0=39$ with the bad regime today.

| Initial restrictions | 1 | 2 | 4 | 8 | 12 | 20 | 40 quarters |
|---|---:|---:|---:|---:|---:|---:|---:|
| None | 1.2873 | 2.5245 | 4.9297 | 9.6370 | 14.2726 | 23.2978 | 43.7606 |
| Cap only | 1.0619 | 2.1314 | 4.2308 | 8.3900 | 12.5370 | 20.7437 | 40.0222 |
| Broad | .4883 | 1.1856 | 2.7463 | 6.5696 | 11.0482 | 20.1621 | 41.0743 |
| Broad and cap | .4864 | 1.1811 | 2.7285 | 6.4269 | 10.5344 | 18.7901 | 38.3171 |
| Strong | .3306 | .9160 | 2.2491 | 5.7027 | 10.0294 | 19.1450 | 40.1953 |
| Strong and cap | .3297 | .9139 | 2.2397 | 5.6087 | 9.6195 | 17.8876 | 37.5245 |

The first column uses the coarser recursion in this supplement. Its role is forecast propagation. The bands note's finer one-step bound remains available.

## Reproduction

Run **python3 dynamics.py** in this folder using Python 3.10 or later and GCC with OpenMP and undefined-behavior sanitizer support. No network or third-party Python package is required. This regenerates certified.csv and prints the entries in verified.txt. The CSV covers both initial regimes and initial capital 36, 39 and 45, with all future shocks unrestricted. Divide endpoint columns by $10^8$, midpoint and radius columns by $2\cdot10^8$. The percentage column rounds upward to four decimal places.

The Python scripts use integer comparisons of 25th powers for prices, rational chord interpolation and directed integer rounding. The household C++ kernels are reused from the original bands verifier, with cash in units of $10^{-8}$ and reciprocal terms at scale $10^{11}$. Lower updates round reciprocal terms up and Euler values down. Upper updates reverse these directions. The lower iteration uses saving knots starting at .001, then .030 with factor 1.045 until 200. The upper iteration uses intervals of .002 through 6, .01 through 20, .1 through 100 and 1 through 300. The proof extends beyond these knots as above. No floating-point model simulation is used.
