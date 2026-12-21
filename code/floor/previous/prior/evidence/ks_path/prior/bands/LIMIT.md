# How much can the grid cost?

## Define a limit before interpreting refinement

Hold the two proved Jensen corrections $(2123,1382)/10^8$ fixed. A finer run halves the aggregate mesh from .001 to .0005 and both household stock spacing and reporting cells from .01 to .005. It inserts the midpoint of every positive saving-knot interval, and halves the percentile cutoff spacing from .05 to .025. It retains the original ten offset candidates, original integer scales and the same two-side-page certificate. This comparison holds the calibration and class restrictions fixed.

A second calculation addresses an ideal continuum version. It encloses its worst radius rather than extrapolating a point estimate from two runs. Here the continuum version also permits all offsets in $[-200,200]$. Its radius can improve through the offset optimization as well as through removing all grids, so the total improvement is an **upper bound** on what gridding alone could cost. It does not measure the intrinsic width across equilibria.

Use $\mathcal T$ for the aggregate update in the proof with all trial stocks $q\in[36,45]$, exact prices and the two fixed corrections. Start at $A$ and iterate the minimum with $A$. The updates are decreasing because the map preserves order. They are increasing in $K$ with slopes at most one in $F_i(K)$, by the minimum and maximum formulas. Pointwise convergence on this compact interval is uniform by the common Lipschitz bound (use a finite net). The uniform limit $V$ is fixed by continuity of the operation. The rule $p_i=F_i-V_i$ is nondecreasing.

## A rigorous aggregate bracket

The two polynomials $v_i$ in exact_limit.py have coefficients in order of increasing powers of $K-36$, divided by $10^{13}$.

| State | Constant | Linear | Quadratic | Cubic | Fourth | Fifth |
|---|---:|---:|---:|---:|---:|---:|
| Bad |26873585912566|459879577426|−1984730557|26293260|−418270|5167|
| Good |27084741763535|460901460774|−1995895607|26482204|−421735|5214|

Put $v^\pm=v\pm10^{-5}$. The code checks $0.04<v'<0.051$, $|v''|<.0006$ by absolute sums of all nonconstant derivative terms on $[0,9]$. For either sign let $x=F_i-v_i^\pm$ and $H_i(w,q)=\sum Q_{ij}w_j(q)/(\beta R_j(q))-\epsilon_i$. Then $x$ increases and lies strictly in $[36,45]$. On a .01 stock mesh we check $A_i-v_i^+>0$ and $\pm[v_i^\pm-H_i(v^\pm,x)]>0$. Exact lower margins for the combined inequalities are $3773/10^{10}$ and $3944/10^{10}$ for bad and good. The check for the plus sign uses upper $x$, upper child values and lower returns. The minus sign reverses the directions.

The second derivatives of these differences have absolute value below .01. Indeed $1<R<1.014$, $|R'|<.0007$, $|R''|<.000032$ by differentiating $R-d$ twice. Thus $|(1/R)'|<.0007$ and $|(1/R)''|<.000034$. Product differentiation gives $|H'|<.054$ and $|H''|<.0008$ using $v^\pm<3.2$. Also $|x'|<1$ and $|x''|<.0013$. Apply the chain rule. Interpolation loses at most $.01(.01)^2/8$, below both margins, by subtracting the quadratic of the indicated curvature and using convexity or concavity. The same grid with $A-v^+<.014$ gives a continuous bound below .015.

For $q\le F_i-v_i^-$ the resource branch of the maximum is at least $v_i^-$. For larger $q$ monotonicity and the lower sign test give the same lower bound from $H$. This proves $V\ge v^-$. For the reverse let $\Delta=\max(V-v^+)_+\le.015$ and test the stock $q=F_i-v_i^+-\Delta/2$, valid since $F_i-v_i^+>36.009$ at 36. The resource branch is at most $v_i^++\Delta/2$. The other branch is at most $v_i^++(1/.99-.039/2)\Delta$, since $\partial_qH_i(v^+,q)\ge .04/(.99\cdot1.014)>.039$. Both coefficients are strictly below one. Taking the maximum implies $\Delta=0$.

## Continuum household and class operations

On the fictitious price tree with successor $p_i(k)=F_i(k)-V_i(k)$, let $c^*$ be optimal consumption. This is a comparison tree, never asserted to clear markets. Its stocks lie in $[36,45]$. For an actual node with $K\ge k$, the direct proof's successor inequality holds at every aggregate iteration and therefore at the limit. Thus $K'\ge p_i(k)$. Inducting on finite household horizons by the price-ratio inequality and passing to the limit shows $c^*$ is a lower cash bound.

Use the class formulas of PROOF.md at the exact stock with $c^*$ in place of $L$, all offsets in $[-200,200]$ and all possible 90th percentiles $t\in[\max(7/9,z(.9)),3]$. Use the greedy chord formula with upper endpoint exactly $t$, including $.10h(t)$ at the top. A zero capacity consumes no extra wealth. Minimize in $t$ before maximizing in the offset. Write $\ell^*_j(k,i)$ for this result including the proportional and employment adjustments. The exact continuum radius is

$$ E_j^*=\max_{36\le k\le45,\ i=B,G}\frac{V_i(k)-\ell_j^*(k,i)}{2k}.$$

For a precise iterated limit, first send mesh and rounding units to zero at each fixed finite number of updates, densify the offsets and let the largest saving knot go to infinity. The trial-stock min and polygonal approximation converge uniformly on compact inputs by uniform continuity. In the household step $s\mapsto s+J(s)$ has continuous graph, hence adjacent knots map to a cash mesh tending to zero. The concave hull stays within the ordinate error plus the cash modulus of continuity of the target curve, and majorizes adjacent chords. Extension to zero is uniform since the harmonic ordinate is bounded by $s/(\beta P_U)$ with total unemployment probability $P_U$. For finitely many backward steps the queried cash stays bounded.

For each aggregate depth restart the household iteration from $.01x$. Next send aggregate iterations to infinity at fixed household depth by uniform convergence of $V$. Finally send household depth to infinity. Updating the initial $.01x$ increases the policy and never exceeds the policy with terminal $x$. The lower limit satisfies Euler by continuity. Its consumption and saving have the same geometric bounds as in the proof, hence telescoping proves optimality. Thus it equals $c^*$. Continuity in stock and cash follows by diagonal extraction of optimal plans along pointwise converging trees. Monotone convergence of continuous functions on a compact set to a continuous limit is uniform. A chord term at vanishing capacity is continuous since weights stay bounded and the endpoints merge. Thus all class minima, maxima and worst radii converge in this iterated limit, not necessarily under fixed rounding.

Each finite corrected table has upper values at least $V$ by monotone induction over a subset of trial stocks with upward rounding. Its stock floors therefore lie below $p_i$. Its lower curves lie below the comparison policies by household induction. At the offset chosen by the finite calculation the continuum formula dominates its cell lower bound since its residual increases with cash and prices are no smaller. All finite offsets lie inside the allowed range because cash never exceeds 150 there. The finite percentile intervals relax the chord minimization. Consequently each finite corrected radius bounds $E_j^*$ above.

## Opposite bound at bad stock 36

Project successor $F_i(k)-v_i^-(k)$ upward to stock knots separated by .005 starting at 36. These are upper-stock transitions for the comparison tree by monotonicity of $p_i$. The table closes at 42.41. Let $D_t=(R_1\cdots R_t)^{-1}$. At stock ceiling $k$ bound future wages $h=E\sum_{t\ge1}D_te_ty_t$ by iterating $E[(e'y'+h')/R']$ with upper wages and lower returns. Start with 500, which dominates the geometric series since wages are below 3 and the gross return exceeds 1.006. Each of 2200 iterations remains an upper bound. Iterated Euler gives $E[1/(D_t c_t)]=\beta^{-t}/c_0$. By arithmetic versus harmonic means $E[D_t c_t]\ge\beta^t c_0$. Discounted budgets telescope to $\sum_{t<T}E[D_t c_t]\le x+h$, hence $c_0\le .01(x+h)$.

Start with the budget. Apply 220 backward upper household steps with projected transitions, taking the minimum with the wage bound at every evaluation. The last line of certificate gives upper bounds on consumption in six tests in units of $10^{-8}$. The preceding line gives unemployment and employment bounds indexed by normalized wealth in percent.

For each uncapped class put everyone at the rank floor. Assign all missing wealth to a vanishing fraction of the top group. Their additional consumption tends to $.01R$ times the missing capital by the wage bound and lower slope. With the cap, fill the bottom groups from the highest floor upward to exactly .70 of the mean with endpoint 3, and give the entire top tenth 3. Assign unemployment to the tenth with largest employed minus unemployed consumption upper bound. This minimizes the sum by exchanging labels. If zero assets give zero cash, transfer a vanishing amount from a positive donor holding above its minimum to each such zero atom. This keeps the mean, preserves lower floors and cannot increase the richest tenth's share. Costs converge by continuity. These are comparison tests, not equilibrium examples. Since the continuum class operation bounds consumption from below under every such test, each test upper bound bounds the operation from above.

Subtract those costs from $v_B^-(36)$ and divide by 72, rounding down. Lower bounds on $E_j^*$ in units $10^{-8}$ are 1291203, 925342, 411170, 407290, 232018 and 231002. Thus the grid cannot account for the entire band. See comparison for the enclosures. Exact decimal values and a decomposition uniquely attributing every bit of width to an individual mesh are not established.
