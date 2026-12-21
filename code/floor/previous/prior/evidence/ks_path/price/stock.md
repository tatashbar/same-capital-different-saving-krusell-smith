# A stationary upper endpoint of 53 by bounding wealth above 18

Apply the stationary benchmark without assuming exact forecasts, connected stock support or limits on individual wealth. Write $E_t$ for a population average given the current public history. Almost surely at every date,
$$
36.23<K\le53,\qquad T_{18}:=E_t[(a-18)_+]\le37.1.
$$
The second inequality bounds aggregate wealth in excess of an asset threshold. The proof needs only a finite first moment.

## Conditional distributions

Begin with the stationary bounds $36.23<K\le120$ from R and the stationary section of the dynamics appendix. Section 1 of the width appendix gives $K'-K<.89$ on actual histories without any forecast. The interval component argument of Section 2 is unused.

Use lower cash curves $L_{k,ie}$ on floors $k=36,36.1,\ldots,120$ by 1,250 iterations of the Euler lower induction from $.01x$ in R. At floor $k$ use next floor $p_i(k)$ rounded down to the grid. Files build.py, common.py and floor.cpp implement the harmonic comparison with integer 25th roots, inequalities at cash knots, concave interpolation, and slope $.01$ thereafter. Monetary units have scale $10^8$.

For a known capital ceiling $H$, form upper cash curves at descending ceilings $H,H-.89,H-1.78,\ldots,36.23$, clipping the last ceiling to 36.23. First use upper Euler iteration at $H$ as in the dynamics appendix. At subsequent ceilings one update uses the preceding ceiling for both child prices and child policies, since next capital increases by less than .89. For a trial saving $s$, if $w$ bounds consumption at that saving ordinate from above, consumption at cash $x$ is at most $\max(x-s,w)$. Minimize over trial savings. For increasing ordinates the largest saving with $s+w\le x$ and the next suffice. File trail.cpp retains the lesser of the prior and new upper ordinates, both valid. It reports only savings through 30 for the distribution calculation. Restricting trial savings preserves the inequality.

Use label $j=\min(1200,\lfloor100a\rfloor)$. On each adjacent pair of ceilings $q<h$, cash is at least $R_i(h)j/100+ey_i(q)$, rounded down. Apply the upper curve at $h$ at this lower cash to bound saving from below and take the label. This works at all larger actual cash since true saving is nondecreasing. Minimize across these pairs. The final clipped ceiling is needed only as a lower endpoint. The code also takes the minimum with a redundant value at the degenerate endpoint 36.23. This can only weaken the lower bound and its validity is not needed. The resulting nondecreasing maps $M_v(j)$ are checked for each joint state $v=(i,e)$.

Let $D^n_v(j)$ bound the conditional probability of label at most $j$ given state $v$ and public history. Start with 1 for all nonnegative cutoffs and 0 at $-1$. With $r_v(j)$ the last parent label satisfying $M_v(r_v(j))\le j$, or $-1$ if none, update each child $w=(l,e')$ by
$$
 D^{n+1}_w(j)=\max_i\sum_{v=(i,e)}\frac{m_vP_{vw}}{Q_{il}m_w}D^n_v(r_v(j)).
$$
Here $m_v$ is the population fraction in the corresponding employment state conditional on the regime. The program checks that the two weights sum to one for each preceding regime. Employment transitions obey exact flows after each personal history, so assets of parents from a given state are distributed the same way within each child flow. The formula follows by induction. Mixtures round up in trillionths. The program checks the denominator bound for these signed 64-bit operations.

Stationarity permits 500 preceding quarters at any date. For each $v$ use the probability weights $D^{500}_v(j)-D^{500}_v(j-1)$ to integrate any increasing array for a lower bound, by summing nonnegative increments times upper-tail probabilities. Denote this average, including the employment weights at regime $i$, by $J_i$. Then $\mu_i(B)=J_i[\min(j/100,B)]$ bounds $E_t[\min(a,B)]$ from below.

## Direct upper bound

For each capital cell $[k,t]$ of width .1 let
$$
 h_e(a)=c_{ie}(R_i(K)a+ey_i(K))-.01R_i(K)a.
$$
This residual is concave and nondecreasing by the household shape results. At label asset $b=j/100$ a lower bound is
$$
 l_e(b)=L_{k,ie}(x+e\,\underline y_i(k))-.01x,
 \qquad x=\underline R_i(t)b
$$
with capital income rounded down. The lower cash slope compensates for omitted capital income. Denote by $\bar l_e$ the minimum over all labels at least the given label to correct rounding irregularities. Thus $E_t[h_e(a)]\ge J_i[\bar l_e]$. Resource accounting gives
$$
 K'-K\le .9964Y_i(k)-.03475k-J_i[\bar l_e].
$$
Here $.9964Y_i(K)-.03475K$ decreases on the tested high cells by the derivative at the first cell and concavity.

For each proposed ceiling $G$, verify on every cell from $G-1$ to $H$ that the jump bound is strictly below $\max(0,G-t)$. On cells ending at or below $G$ this implies $K'<G$. On cells starting at or above $G$ it implies a uniform strictly negative step. Lower stocks cannot reach $G$ by the .89 bound. Hence $K\le G$ is absorbing and every path enters in uniformly finite time. Stationarity proves the smaller ceiling. This gives 62 and then 61.

## A contraction for wealth above the threshold

For $A=18$ and $0\le B\le12$ integer use $T_b=E_t[(a-b)_+]$. On cells from $41.3$ to $H$, the program checks $\rho=\beta\overline R_i(k)<1$. This bounds the slope of true saving as a function of assets. Saving at asset $a$ is at most
$$
 u(a)=\max_e\{x_e-L_{k,ie}(x_e)\},
 \qquad x_e=\overline R_i(k)a+e\overline y_i(t).
$$
Indeed actual cash is below $x_e$ and saving increases with cash. Check $u(12)\le A$ and put $d=(u(A)-A)_+/(A-B)$. True saving $s_e(a)$ is convex, so $(s_e(a)-A)_+$ is zero through $B$ and below the chord of slope $d$ from $B$ to $A$. Above $A$ use the slope $\rho$. Consequently
$$
 T'_A\le(\rho-d)T_A+dT_B\le(\rho-d)T_A+d(t-\mu_i(B)).
$$
Every tested $d$ lies in $[0,\rho]$. On each cell take the minimum over $B$ of
$$
 \frac{d(t-\mu_i(B))}{1-\rho+d}.
$$
If all these minima are at most $L$, then $(T'_A-L)_+\le\rho(T_A-L)_+$. For $K<41.3$ use $T'_A\le41.3+.89-\min_i\mu_i(12)$, checked below $L$. The common contraction factor is at most .999922850. Since $T_A\le H$, the stationary essential supremum of the positive excess above $L$ is zero.

## Using the excess bound in consumption

For any rational $w\ge0$ and an asset with label asset $b\le12$, concavity on $[b,A]$ and monotonicity above $A$ give
$$
 h_e(a)-w\min(a,A)\ge \min\{l_e(b)-wb,l_e(A)-wA\}.
$$
Replace the right side by its suffix minimum over label assets as before, calling the resulting array $g_e$. Since $E_t[\min(a,A)]=K-T_A\ge k-L$, the improved residual floor is $w(k-L)+J_i[g_e]$. Apply the earlier stock cell test with this floor. Use the following exact parameters and lower bounds on the smallest jump margins, rounded down.

| Old ceiling | New ceiling | $L$ | $w$ | Bad margin | Good margin |
|---:|---:|---:|---:|---:|---:|
| 120 | 62 | — | 0 | .146643 | .004224 |
| 62 | 61 | — | 0 | .159136 | .008307 |
| 61 | 53.2 | 37.25 | .025 | .181183 | .011376 |
| 53.2 | 53 | 37.1 | .024 | .179669 | .008341 |

The last contraction test has largest high-cell minimum at most 37.083008 and low-stock bound at most 35.764393. All ceilings in these tests are multiples of the cell width. Run sh run.sh in this directory with Python, NumPy, and g++ supporting OpenMP and the undefined-behavior sanitizer. The verifier compares its output with verified.txt. Candidate thresholds were explored numerically. The comparisons in this directory use only integer and rational arithmetic. The jump margins measure stock bounds, not forecast errors.
