# A stronger terminal test up to a wage-value ceiling of 310

**Proposition.** In the stationary log economy with continuous exact capital forecasts, suppose the stock support is contained in $[36.23,43.65]$, and the two present values of future wages in R equation (5) satisfy
$$
230\le H_B\le310,\qquad 232\le H_G\le310.
$$
Then no bad fixed point $b$ lies below $k_*$ where $.99R_B(k_*)=1$. There is no restriction on the slopes, no interval-support premise and no restriction on wealth shares. Proving the bounds on the support and wage values in an application remains a separate problem.

## 1. The value of future wages and the richest household

Take the invariant bad population at $b$ as in the household appendix. To see why it exists, any limit public state at $b$ has continuation prices determined by the continuous forecasts. Its missing mean would grow by $\beta R_B(b)>1$ at every bad step, by Section 5 of the existence appendix. Boundedness forces that deficit to vanish. R equation (4) gives saving at least $\beta R_B(b)a-C$ for finite $C$, since returns exceed one uniformly. A positive mass above $2C/(\beta R_B(b)-1)$ would grow geometrically along the bad continuation, contradicting the fixed mean. The common compact bound holds at every bad step. Averaging these populations and taking a weak limit gives the invariant law by continuity of the policies.

Its largest asset is $A\ge b$. Both employment states occur at $A$ in the support by strictly positive employment transitions, and $s_e(A)\le A$ by invariance. Write $R=R_B(b)$, $y=y_B(b)$. R p. 10 bounds the employed household's future labor value by $H_B(b)+.30$. Thus $A\ge.99(RA+y)-.01(H_B(b)+.30)$ or
$$
 H_B(b)\ge99y-.30+100(\beta R-1)A .
$$
Group 0 has $A<100$, so substitute $b$ for $A$. Group 1 has $A\ge100$, so substitute 100. For each $.01$ cell $[k,t]$ between $36.23$ and $37.40$ use the left wage, $\max(0,\beta R_B(t)-1)$ and the left stock for the group 0 substitution. Call the lower value $h$. Since $f_B(b)=b$, with $W_i=(1-\alpha)Y_i$ we have
$$
 H_G(b)= R_G(b)\left[8H_B(b)-7(H_B(b)+W_B(b))/R_B(b)\right]-W_G(b).
$$
This increases in $H_B(b)$. Insert $h$, right endpoint lower returns and right endpoint upper payrolls. The bracket is checked positive. This gives the good lower value $g$.

## 2. Keeping the stock fixed until the first expansion

Take the T310 household certificate over the given stock range, verified again here by check.cpp. At each cash knot take the minimum over value levels above the appropriate cutoff, including the interpolation at $h$ or $g$. Connect by chords and extend at slope $.01$.

Next stock is $b$. Upon bad productivity the entire price tree repeats, so we can reuse the improved bad floors in the next round. Upon good productivity use the fixed good floors at $b$. For each trial saving $s$ compute the harmonic Euler ordinate
$$
J_e(s)=\left[\beta\sum_{j,e'}P_{Be,je'}\frac{R_j(b)}{c_{je'}(R_j(b)s+e'y_j(b))}\right]^{-1}.
$$
Use the left endpoint upper returns and lower wages. This weakens the bound because $c(rs+w)/r$ decreases with $r$ and increases with $w$ for every true policy. Substitute the current floors at those prices. If the resulting lower ordinate is $v$, then $c_{Be}(s+v)\ge v$. Indeed, saving at most $s$ leaves at least $v$ by the budget, and higher saving gives at least $J_e(s)$ by Euler. Join these points and the origin by chords and extend at slope $.01$, using concavity and the minimum slope of the true policies. Repeat 68 times.

The trial savings are $.01,.02,\ldots,.49$ then $.50,.55,\ldots,120$. Money uses scale $10^8$. Round cash down before evaluating the chord and round its result down. Round each return divided by child consumption up at scale $10^{11}$ and the harmonic inverse down at scale $10^8$. Finally use left endpoint upper return and right endpoint upper wage for current cash at assets $0,1,\ldots,100$. Subtract the consumption floor there, using monotonicity of true saving. The programs build.py and iterate.cpp implement these steps.

## 3. Controlling the unknown tail

For each band below take the largest upper saving ordinate over the stock cells in that band at each asset knot and employment state. Denote the results by $u_e(a)$. Chords bound true saving by convexity.

For group 0 the selected knot is 32, below $A$. Since $u_1(32)>32$, the chord between $(32,u_1(32))$ and $(100,100)$ dominates the chord to $(A,A)$ on $[32,A]$. Convexity and $s_1(A)\le A$ give a valid employed envelope through $A$. No inequality for the policy above $A$ is needed. The unemployed envelope is unchanged.

For group 1 the lower consumption slope gives $c_0(RA)\ge .01RA+99R-u_0(100)$. At $A$ employed consumption is at most $.01(RA+y+310.30)$. Hence
$$
 s_1(A)-s_0(A)\ge .99y+99R-u_0(100)-3.103>1.72.
$$
Use the left wage and right return of the stock band to verify this. Therefore $s_0(A)\le A-1.72$. At asset 100 check $u_0(100)\le100-1.72$ and $u_1(100)\le100+d$ with $d\ge0$ from the witness. Convexity proves $s_0(a)\le a-1.72$ and $s_1(a)\le a+d$ on $[100,A]$.

## 4. Integrating the drift bound

With the resulting envelopes $U_e$ and bad employment transition matrix $T$ test
$$
 a+\sum_jT_{ej}V_j(U_e(a))-V_e(a)\le D.
$$
The increasing convex functions $V_e$ are linear between successive integers through 100 and have continuation $V_e(100)+m_e(a-100)+B(a-100)^2$. On each linear segment the forward term is convex since the envelope there is affine. The integer endpoints suffice. For group 0 this covers the final partial segment if $A$ is nonintegral, since the envelope is defined all the way to 100. For group 1 check the linear saving rays from 100 through 102 at spacing $1/8$ with chord correction $B/256$ for the subtracted quadratic. Above 102 both forward arguments exceed 100, the leading coefficients cancel and the remaining slope is checked nonpositive. Integrating over the invariant law cancels the two potential terms and gives $b\le D$, contradicting the lower endpoint of each band.

| Group | Stock band | Drift upper | Guaranteed margin |
|---|---:|---:|---:|
| 0 | 36.23–37.40 | 34.954240 | 1.275760 |
| 1 | 36.23–36.50 | 32.859366 | 3.370634 |
| 1 | 36.50–36.70 | 33.821188 | 2.678812 |
| 1 | 36.70–36.90 | 34.774566 | 1.925434 |
| 1 | 36.90–37.00 | 35.234169 | 1.665831 |
| 1 | 37.00–37.10 | 35.714335 | 1.285665 |
| 1 | 37.10–37.20 | 36.195807 | .904193 |
| 1 | 37.20–37.30 | 36.678075 | .521925 |
| 1 | 37.30–37.35 | 36.908996 | .391004 |
| 1 | 37.35–37.40 | 37.124062 | .225938 |

Run **sh run.sh** here. The cash and potential witnesses were found numerically and accepted by exact tests. Each row of potentials contains the left and right stock endpoints in hundredths, group, group 0 chord anchor or a placeholder, and $d$ in units of $10^{-5}$. Next come 101 potential values per employment state in order, two terminal slopes, quadratic coefficient and unused proposal, all scaled by $10^7$. Group 0 uses no tail. Files check.py, check.cpp, common.py and t310 come from the household calculation. The improved bounds and drift tests use separate code. This is a conditional exclusion, with no estimate of positive forecast error.
