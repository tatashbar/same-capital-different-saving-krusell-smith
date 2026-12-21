# Stationary wealth tails and one-quarter error

Assume the stationary log economy of R with exact conditional employment flows. Neither connected support nor an exact forecasting rule is required. All statements hold at almost every public history simultaneously at all dates. The unconditional calculation gives $K\le59.5$ and increment ceilings .375496 in recession and .534616 in expansion. Wealth under 1, 2, 3, 5, 7 has mass at most .014180, .035456, .067750, .177953, .380851 respectively. The richest tenth holds at most .895701. The one-quarter forecast below has worst-case relative error at most .6496%, and .5462% for current stocks through 45. These bounds remain wider than simulation-scale errors.

## Bounding consumption by current stock

Start with $36.23<K\le120$ from R and the dynamics appendix. Section 1 of the width appendix proves $K'-K\le.89$ before its extension by continuity. Use this actual-history result only. Each round starts with an upper stock bound $H$ and bounds $K'-K\le d_i(l,h)$ on closed stock cells $[l,h]$. Initially use one cell from 36 to 120 and .89 in either regime.

Use the household proof of R and the bands appendix. For a joint state $v=(i,e)$, define the true Euler ordinate at saving $s$ by
$$
 J_v(s)=\left(\beta\sum_{w=(j,e')}P_{vw}R_j(K')/c'_w(R_j(K')s+e'y_j(K'))\right)^{-1}.
$$
A lower ordinate $w_0$ gives a lower point $(s+w_0,w_0)$ for cash consumption. Lower chords are valid by concavity. An upper ordinate $w_1$ gives $c_v(x)\le\max(x-s,w_1)$ by splitting actual saving above or below $s$. True $c(rs+y)/r$ decreases weakly in $r$ by concavity at zero, and increases in $y$. Thus for upper bounds on ordinates use lower returns and upper incomes. Reverse those directions for lower bounds.

Build lower curves $L_v(l,x)$ with stock floors from 36 to 45 in tenths, to 75 in quarters, then to 120 in halves. Round $p_i(l)=.95475F_i(l)-u_i$ down to the nearest floor for successors, using $u=(.9375,.9485)$. Start at $.01x$ and use 1,250 updates. Saving knots start at .001 through .029 in thousandths and then increase by the factor 1.045 rounded to the nearest $10^{-8}$ until reaching 200.

For upper curves at $K\le t$ use descending stock ceilings, starting at $t=H$. Decrement by .5 above 65, by .1 above 45 through 65, and by .05 otherwise. Stop before crossing 36.23. At $H$ iterate the upper Euler step with successor ceiling $H$ until integer stabilization. At each lower ceiling $t$ in regime $i$ bound the successor by
$$
 \min(H,\max_{l<t}\{\min(t,h)+d_i(l,h)\}).
$$
This covers all current stocks through $t$, using the left cell at shared endpoints. Round up to the smallest already processed ceiling $k$ large enough. Compute one upper Euler step at $k$ with the child curves at $k$. Take the lesser of this ordinate and the previous upper ordinate at $k$ since $t\le k$. Store both employment results for this regime. After both regimes are processed, continue to the next ceiling. Each bound follows by induction without assuming convergence of economic paths. Saving knot spacings are .002, .01, .1, .2 between 0, 6, 20, 100, 240. Initial allowance 100000 exceeds every first child budget query. Final lookups use only knots through 30, with both neighboring knots checked present.

## Employment and wealth distributions

Label assets by $k(a)=\min(2000,\lfloor100a\rfloor)$. In the stock cell $[q,t]$ between consecutive descending ceilings, take $q=36.23$ for the last cell. At label $n$ current cash is at least
$$
 x_0=R_i(t)n/100,\qquad x_1=R_i(q)n/100+y_i(q).
$$
For employed households the derivative of cash at fixed assets $a=n/100$ has the sign of $(32/45)K/L_i-.64a$, positive for $K\ge36.23$ and $a\le20$. Actual assets may exceed 20 because cash increases in assets. Round cash down. If adjacent knots of the upper policy at $t$ have $s_b+w_b\le x_e<s_{b+1}+w_{b+1}$, saving is at least $\max(s_b,x_e-w_{b+1})$. Take the label of that lower amount, then the minimum over stock cells to obtain checked nondecreasing maps $T_v(n)$. Actual next labels are at least $T_v(n)$.

Begin with upper cumulative probabilities $A_v^0(n)=1$ and $A_v^0(-1)=0$. Write $m_v$ for employment masses. Conditional on the previous aggregate regime $i$, the fraction of child group $w=(j,e')$ descending from $v=(i,e)$ is $p_{vw}=m_vP_{vw}/(m_w Q_{ij})$. Parent assets within that group have the same distribution as in the original parent group by exact flows. A child label at most $r$ requires parent label at most $l_v(r)=\max\{n:T_v(n)\le r\}$, using $-1$ for the empty set. Consequently
$$
 A_w^{s+1}(r)=\max_i\sum_{e=0}^1 p_{(i,e),w}A_{(i,e)}^s(l_{(i,e)}(r))
$$
is an upper bound. Round upward to multiples of $10^{-12}$. The maximizer may differ across labels and states. Apply 500 updates. Starting the stationary law 500 quarters earlier proves the claim at the current date. Stationarity and countable intersection give all dates.

Set $A_v=A_v^{500}$, $G_i(r)=\sum_e m_v A_v(r)$. The mass with wealth strictly below $(r+1)/100$ is at most $G_i(r)$ for $r<2000$. Mean wealth is at least $\sum_r(1-G_i(r))/100$. Removing any tenth of households leaves wealth at least $\sum_r(.9-G_i(r))_+/100$, by summing indicator functions. Divide that bound by $H$ and subtract from one for the top-tenth share.

## Capital and forecast bounds

For a lower stock cell $[l,h]$ set $x_n=R_i(h)n/100$ rounded down. A lower bound on consumption less $.01R_i(K)a$ at any label at least $n$ is
$$
 b_v(n)=L_v(l,x_n+ey_i(l))-.01x_n.
$$
True consumption increases at slope at least .01, and actual capital income and earnings are no smaller than these lower inputs. Round down consumption and round up the subtracted term. Replace each result by the largest through $n$. This nondecreasing array has mean bounded below by assigning mass $A_v(n)-A_v(n-1)$ to each label. Indeed its expectation equals its value at zero plus increments times survival probabilities.

Subtract the employment-weighted mean of these lower residuals from the maximum of the tangent at $l$ to
$$
 .9964Y_i(K)-.03475K=F_i(K)-K-.01R_i(K)K
$$
on the cell. Round up in millionths for new increments $d_i(l,h)$. Concavity of output and market clearing prove validity. Compute $H'$ as the largest $h+\max_i d_i(l,h)$ among cells with nonnegative maximum, rounded up to a quarter and capped at $H$. Every nondecreasing step ends at or below $H'$. Every step ending above it decreases by a uniform strictly positive amount from a finite list of negative bounds. Starting below $H$, a deterministic finite number of steps puts the process at or below $H'$ forever. Stationarity implies it was already there almost surely.

Repeat four stages using each new ceiling and increments for the next upper tables. On the final cell use
$$
 L=p_i(K),\qquad U=K+d_i(l,h),\qquad \widehat q=2LU/(L+U).
$$
At shared endpoints use either cell, choosing the left for a restricted range ending there. True next stock $q$ lies in $[L,U]$, so $|\widehat q/q-1|\le(U-L)/(U+L)$. Check cell endpoints because the required inequality $U\le\lambda L$ has affine left side and concave right side.

## Verification

Run **sh run.sh** with Python 3.10+, NumPy, g++ with C++17, OpenMP and undefined-behavior sanitizer support. The Euler kernels use integer arithmetic with scale $10^8$, including directed price enclosures by 25th powers. Mixture denominators are at most $10^6$ so products and sums with rounding stay below $2^{63}$. Lower interpolation products are checked explicitly. Expectations use arbitrary-precision integer sums. Cdf rows give regime index, mass ceilings below 1, 2, 3, 5, 7, 10, lower secured mean and upper top-tenth share, all in millionths. Caps rows identify the largest cell endpoints with positive increments. The next ceiling accounts for crossing moves.

## With the stronger stock ceiling of the excess-wealth proof

Starting instead at 53 with the same .89 increment bound, three rounds give stronger unconditional results. Run **sh extra.sh** to reproduce refined.txt. The upper shares below 1, 2, 3, 5, 7 and 10 are .012083, .031215, .058675, .156882, .332857 and .781866. The top-tenth ceiling is .874284. Bad and good increment ceilings are .358946 and .522598. The harmonic forecast here has worst-case error relative to actual next capital at most .5868%, falling to .5231% on stocks through 45. Its two-sided band uses only the CDF and the stock ceiling. Directly using the excess-wealth bound in the forecast as well can improve it.
