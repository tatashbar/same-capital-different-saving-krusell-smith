# Employment losses with history-dependent test weights

Use the stationary zero-benefit log benchmark and exogenous transitions in mid_lead/lead.md. Use the ordered employment coupling and .17 saving separation from ix_households/households.md. Write $i,j$ for current and next regimes, $Q_{ij}$ for their transition probability and $p_e=p_e^{ij}$ for next unemployment probability conditional on current employment $e$. Employment 0 means unemployed. The actual stock satisfies $36.23<K\le50.9$. Write $q=K'$.

At each date take a test tilt $\tau\in[.0055,.0075]$ chosen before the next regime, common to all current households. Write
$$
 t_{ij}=1+\tau(Q_{i1}-j),\qquad \theta_{ij}=Q_{ij}t_{ij}^2.
$$
The first row below is a direct conditional loss floor. Later rows are permissible in a weighted Euler test **with the correction described in Section 3**. Their numbers by themselves need not be conditional loss floors.

Each spread entry is multiplied by $10^7$. The four matrix entries in order BB, BG, GB, GG and the two caps in order B, G are multiplied by $10^{12}$.

|Depth|Spread B|Spread G|BB|BG|GB|GG|Cap B|Cap G|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0|495044|390776|57469572|19129719|67000266|19889494|0|0|
|1|505239|400053|59872212|20053678|69807530|20850753|3207922|1167627|
|2|510413|403367|61110560|20389080|71254569|21199706|4835954|1584736|
|3|512999|404680|61734290|20522744|71983450|21338770|5649655|1749993|
|4|514282|405246|62044930|20580499|72346468|21398860|6053360|1821232|
|5|514916|405504|62198725|20606852|72526196|21426278|6252852|1853704|
|6|515229|405626|62274723|20619320|72615010|21439250|6351339|1869059|

For tilts always at least .006 the depth-one row can instead use spreads $(505259,400076)$, losses $(59876974,20055996,69813095,20853165)$ and caps $(3214215,1170522)$ in these same units.

## 1. Household inequalities

Write $w(k)=(k/36)^{.36}$, $W=(2.557,2.549)$, and $D_i^n$ for the unscaled spread targets in row $n$. On every transition,
$$
 \frac{w(q)}{w(K)\rho_j(q)}\ge r_{ij},\qquad
 r=10^{-6}\begin{pmatrix}999283&997049\\1001459&999229\end{pmatrix}.
$$
To check it on each .01 cell $[l,u]$, use $q\ge .95475 F_i(l)-u_i$ in the decreasing discounted return $\rho_j$, and $q/K\ge .95475(.975+Y_i(u)/u)-u_i/l$ in the numerator. Here $u_0=.9375,u_1=.9485$ are the original consumption constants.

At fixed assets $a$, write $\Delta(a)=c_1(R_i a+y_i)-c_0(R_i a)$ and let $s_e(a)$ be current saving. The baseline spread $\Delta(a)\ge D_i^0 w(K)$ follows by the infimum proof in ks_path/pool/pool.md Section 3. Specifically with $x=(W_i-D_i^0)/99$ and $m_j=(p_0-p_1)r_{ij}D_j^0$, the tests give $x\ge p_1m_j/(1-p_0)$ and $[\sum_j Q_{ij}/(x+m_j)]^{-1}>D_i^0$. If the infimum ratio to the claimed spread were $b<1$, the two-outcome inequality of that note gives the same harmonic lower bound with $bm_j$ in place of $m_j$ at any node below ratio one. Concavity in $b$ and strict positivity at zero contradict the infimum.

Let $h_{ej}(a)$ be the conditional harmonic mean of the two child consumption levels at $s_e(a)$, divided by $\rho_j(q)$. Set
$$
 \gamma_e(a)=\sum_j\theta_{ij}h_{ej}(a)-c_e(R_i a+e y_i),
 \qquad \Gamma=\int\gamma_e(a)\,d\mu_t(a,e).
$$
These are nonnegative by Euler and Cauchy, since $\sum Q_{ij}t_{ij}=1$. Zero inputs use the continuous extension of the harmonic mean. The population law at the current history is $\mu_t$. Define
$$
 \delta_n(a)=(D_i^n w(K)-\Delta(a))_+,\qquad
 T_n=\int1_{e=0}\delta_n(a)\,d\mu_t(a,e).
$$
Thus $T_0=0$. For $n\ge1$ use $x=(W_i-D_i^n)/99$, $m_j=(p_0-p_1)r_{ij}D_j^{n-1}$. The checks give
$$
 x\ge p_1m_j/(1-p_0),\qquad \sum_j\theta_{ij}(x+m_j)>D_i^n .
$$
It suffices to check the smallest allowed tilt, since $m_0>m_1$ makes the sum increasing in nonnegative tilt. At a positive shortfall the employed parent saves at least $(W_i-D_i^n)w(K)$ more than the jobless parent. Each normalized child consumption rises by at least $xw(K)$ under this saving increase. At $s_0$ the normalized child spread is at least $(r_{ij}D_j^{n-1}w(K)-\delta'_{n-1,j}(s_0)/\rho_j(q))_+$. Applying the same two-outcome inequality and then subtracting the two current Euler identities gives
$$
 \delta_n(a)\le\gamma_1(a)+
 \sum_j\theta_{ij}(p_0-p_1)\delta'_{n-1,j}(s_0(a))/\rho_j(q).
$$
Here we discarded the nonnegative $\gamma_0$. The inequality is immediate at zero shortfall.

Write $o_{hi}=p_0^{hi}/(1-p_0^{hi})$ for the incoming transition from public regime $h$ to $i$. At each previous saving, the odds of current unemployment are at most $o_{hi}$. Therefore the integral of $\gamma_1$ among unemployed, using population weights, is at most $o_{hi}\Gamma$. The integral of the child shortfall among current unemployed is at most $T'_{n-1,j}/p_0$ by exact employment flows. With $Y_n=T_n/q$ and $G=\Gamma/q$, this proves
$$
 Y_n\le o_{hi} G+ E_t[r^*_{ij}Y'_{n-1}],\qquad
 r^*_{ij}=1.044(p_0-p_1)/p_0. \tag{1}
$$
Indeed $q'/q\le1.02$ by ks_path/forecast/forecast.csv, $\rho_j>.992$, and $1.0075^2(1.02)/.992<1.044$. Each listed cap bounds $Y_n$ since $Y_n\le m_i(1.14)(D_i^n-D_i^0)/36.23$ where $m_i$ is current unemployment mass.

## 2. Loss at a selected depth

Let $\mathcal L_{ij}$ denote the actual population arithmetic minus harmonic loss over child employment only, in child consumption units. For every row of the table,
$$
 \mathcal L_{ij}\ge L^n_{ij}-.05T'_{n,j}. \tag{2}
$$
To see this take a .01 cell $[l,u]$ containing $q$, let $C$ be the old polynomial consumption upper bound at $u$ from ks_path/poly/polynomial.md, and use a downward bound $w_-$ on $w(l)$. Put $d=D_j^nw_-$, $g=.0017+(p_0-p_1)D_j^0w_-$, $f=m_i$, $v_e=p_e(1-p_e)$, $b_e=2p_e-1$. For a parent write $Z$ for conditional mean child consumption and $d_*$ for the child spread. We have $d_*\ge d-\delta'_{n,j}(s_e)$, and the conditional means $Z_e=E[Z\mid e]$ satisfy $Z_1-Z_0\ge g$ by the ordered saving coupling, the .01 slope bound and the baseline employment spread. Also $f Z_0+(1-f)Z_1\le C$.

Set $x=C-(1-f)g+b_0d$ and $y=C+fg+b_1d$. The checks give $x,y>0$, $v_0y^2>v_1x^2$, and $2a+a^2<.05$ for $a=d/x,d/y$. Complete a square with $a_0=d/x$, $a_1=d/y$:
$$
 v_e\frac{d_*^2}{Z+b_e d_*}\ge v_e[(2a_e-b_ea_e^2)d_*-a_e^2 Z].
$$
The weighted sum of the linear terms in $Z$ on the right is smallest at $Z_0=C-(1-f)g$, $Z_1=C+fg$, because $v_0a_0^2>v_1a_1^2$. The shortfall term costs at most $.05T'_{n,j}$ since $v_e\le p_e$. The remaining value is $d^2[fv_0/x+(1-f)v_1/y]$, bounded below by the table by substitution on every cell.

## 3. Local corrections for an auxiliary chain

Take any bounded nonnegative test weight $\lambda_t$ chosen using information up to the current date, including independent auxiliary coins. In the weighted Euler test of mid_lead/lead.md the exact resource residual uses $\mathcal L_{ij}$ and retains a positive term $\lambda_t G$ on the left. Replacing the actual loss by $L^N$ thus adds at worst $.0522\lambda_t E_tY'_N$ on the right by (2), since $.05(1.044)=.0522$. All $Y$ and $G$ inequalities remain valid after adjoining the independent coins.

For depth one the easiest rule is to impose $\lambda_{t+1}\ge c_{ij}\lambda_t$ where
$$
 c=10^{-3}\begin{pmatrix}79&18\\157&27\end{pmatrix}.
$$
Since $c_{ij}\ge.0522o_{ij}$ and $Y'_1\le o_{ij}G'$, the positive term at the new date absorbs this cost. If this constraint fails, charge at most $(.0522\lambda_t-\lambda_{t+1}/o_{ij})_+$ times the child cap in the average. Equivalently one may blend the two rows on each edge, retaining the weighted loss
$$
 \lambda_t L^0_{ij}+\min(\lambda_t,\lambda_{t+1}/c_{ij})(L^1_{ij}-L^0_{ij}).
$$
Indeed apply the two lower bounds (2) separately with complementary nonnegative weights summing to $\lambda_t$. The edge may include the auxiliary coin because the parent loss conditional on the child regime is unchanged by that coin. In a tangent test expanding about the full $L^1$ matrix, the omitted part of the loss must be charged at its true price $t_{ij}^2/(q\rho_j(q))$ or an upper bound.

For any depth $N$, use a vector of incoming nonnegative coefficients $\beta_n$, initialized at zero. Select $0\le b_n\le\beta_n$ with $o_{hi}\sum_n b_n\le\lambda_t$. Charge $\sum_n(\beta_n-b_n)\operatorname{cap}_{i,n}$ on this date. On the edge to $j$, take
$$
 \beta'_N\ge.0522\lambda_t,\qquad
 \beta'_n\ge r^*_{ij} b_{n+1}\quad(1\le n<N).
$$
Keep all coefficients bounded. The claim follows directly by multiplying (1) by $b_n$ and summing:
$$
 \sum_n\beta_nY_n+.0522\lambda_t E_tY'_N
 \le \lambda_t G+\sum_n(\beta_n-b_n)\operatorname{cap}_{i,n}
       +E_t\sum_n\beta'_nY'_n.
$$
Averaging telescopes the extra potential. For almost-sure sample averages replace each bounded conditional mean by its realization using the bounded martingale difference law. The endpoint terms vanish. This justifies the correction before any further simplification of the capital forecast test.

## 4. An exact improvement with the existing witnesses

Use the constant .006 tilt and the original witnesses in mid_lead. Retain their entire verification, including all derivatives and error coefficients. The stronger loss at the true prices adds to the lower reward on each edge at least
$$
 10^6\frac{t_{ij}^2}{1.004(50.9)}
 \left[\lambda_t(L^0_{ij}-L^{\mathrm{old}}_{ij})+
 \min(\lambda_t,\lambda_{t+1}/c_{ij})(L^1_{ij}-L^0_{ij})\right]
$$
in ppm, in the average sense of Section 3. All differences are positive, so using the lower price factor is valid. The old matrix is that of mid_lead/groups.py. Use the special depth-one row for .006. In gain.cpp round the minimum down to a multiple of .001. Average the resulting reward over the 8,000 transition units at each auxiliary state and round down to units of $10^{-9}$ ppm. Denote this integer reward by $r$. With $P$ the auxiliary transition operator, compute $u_0=0$, $u_{n+1}=r+\lfloor Pu_n\rfloor$. Only the final inequality matters. The minimum component of $u_{501}-u_{500}$ is a lower bound on $r+Pu_{500}-u_{500}$ everywhere. This is an exact drift certificate on the finite auxiliary chain, with no approximation of population frequencies.

| Witness | Extra lower reward in ppm | Improved log RMSE floor in ppm | Improved log MAE floor in ppm |
|---|---:|---:|---:|
| a | .049030564 | 3.380511 | .128949 |
| b | .046492001 | 3.268653 | .125273 |

Add the extra reward to the $G$ of mid_lead/lead.md before dividing by its $\sqrt C$ or $F$. Both stationary and almost-sure limiting lower bounds follow as there. These are improvements for those two specified rules only.

## Reproduction

Run `python3 strength.py` to regenerate checked.txt, `python3 audit.py` for an independent check of the rows in checked.txt and the transition constants, and `python3 gain.py` for the last table. Keep the named directories as siblings and verify mid_lead/checked.txt with its original programs before using gain.py. The latter compiles C++17 with an undefined-behavior sanitizer. All tests use integers or rational arithmetic. The first check constructs the spreads by exact binary search and 25th-power comparisons. The second uses a separate price evaluation through ks_path/forecast/common.py at precision $10^{-14}$, checks all candidate spread inequalities directly, and verifies every cell against the stated loss floors.
