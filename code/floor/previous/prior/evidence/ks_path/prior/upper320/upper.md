# Terminal test under wage ceiling 320 for the upper range of bad fixed stocks

This supplements the fixed-recession test under ceiling 310. Assume a stationary equilibrium admits an exact continuous pair of forecasts. Suppose the support of capital lies in $[36.95,43.65]$ and the discounted future payrolls $H_i$ of R equation (5) are at most 320. We exclude every bad fixed stock in $[37,k_*)$ where $.99R_B(k_*)=1$. No slope restriction is imposed.

The lower limit 36.95 is a premise here. For the least bad fixed stock $b$ on interval support, the predecessor calculation in R p. 6 uses only aggregate Euler and the capital floors to give $b-m\le.009$ when $m<37.398$. Therefore $b\ge37$ implies $m\ge36.991$ in that application.

Use the cubic payroll floors from the slope-free good-stock appendix. Their values at 36.95 are at least 232.831155 and 234.683532, checked in low.py. Since they increase over the relevant interval, one may take the simpler floors 232.8 and 234.6. The new file t320 provides 460 cash knots and 21 equally spaced wage-value levels between each floor and 320. The six stock knots are equally spaced over $[36.95,43.65]$. The proof of the household inequalities is the same as R pp. 13–14 with these grids, so each comparison now tests $6\cdot21^2=2646$ triples. In particular use the correction $.012(43.65-36.95)^2/(8\cdot25)$ in constructing the upper payroll ordinate.

Use the invariant bad population, the local lower values at the bad fixed stock and the 68 Euler updates of the wage-ceiling-310 argument. In detail, write $A$ for the largest asset and split into group 0 for $A<100$ and group 1 for $A\ge100$. At fixed stock $b$ and cell $[k,t]$ of width $.01$ containing it, take $a_0=k$ for group 0 and $a_0=100$ for group 1. The local lower values are
$$
 h=99 y_B(k)-.30+100a_0(\beta R_B(t)-1)_+,\qquad
 g=R_G(t)[8h-7(h+W_B(t))/R_B(t)]-W_G(t).
$$
The employment and payroll notation agrees with R. The proof uses the budget of the richest employed household for $h$, then the fixed-stock recursion for $g$. Returns used here are rounded down and payrolls rounded up, with $y_B(k)$ rounded down. Since all bad continuations leave the stock at $b$, reuse the improved bad consumption floors at each step. Keep the good floors determined at $g$. The trial savings and directed interpolation follow the ceiling-310 proof, with all 40 cells covering $[37,37.40]$ in each group.

For group 0 use employed chord anchor 33 instead of 32. Indeed $A\ge b\ge37$, the employed upper bound exceeds 33 there, and joining to $(100,100)$ bounds actual saving through $A$ by convexity. The upper envelope beyond $A$ serves only for interpolating the test. In group 1 let $u_0(100)$ be the largest certified unemployed saving at 100 across the stock cells in the band. The gap estimate becomes
$$
 s_1(A)-s_0(A)\ge.99y_B(b)+99R_B(b)-u_0(100)-3.203>1.65.
$$
Here $3.203=.01(320+.30)$. Thus use the tail offsets $-1.65$ and $d\ge0$ from each witness, meaning $s_0(a)\le a-1.65$ and $s_1(a)\le a+d$ for $100\le a\le A$. The drift test uses exactly the ceiling-310 piecewise linear potentials with quadratic extensions, replacing their coefficients with the new ones in potentials. The format and scales are unchanged. Check the tail in eighths through 102 and use the affine drift above 102. Integration gives the following contradictions.

| Group | Bad fixed-stock band | Upper mean | Margin at least |
|---|---|---:|---:|
| 0 | 37.00–37.40 | 32.675276 | 4.324724 |
| 1 | 37.00–37.10 | 32.787254 | 4.212746 |
| 1 | 37.10–37.20 | 33.131890 | 3.968110 |
| 1 | 37.20–37.30 | 33.471726 | 3.728274 |
| 1 | 37.30–37.35 | 33.631817 | 3.668183 |
| 1 | 37.35–37.40 | 33.783496 | 3.566504 |

Run **sh run.sh** from this directory. The minimum policy slack is $863\cdot10^{-12}$. The witnesses were fitted numerically and verified with exact arithmetic. This file and the lower-stock companion employ different t320 tables. Keep each witness in its own directory.
