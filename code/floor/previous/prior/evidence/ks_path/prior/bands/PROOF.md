# What changes without the two extra arguments?

This supplement covers A1, A4, A5 and A6. The two side pages mean physical pages 5 and 6 of *How much can mean capital miss?*, on future capital and the strict Jensen correction. The direct proof does not need either. Only the corrected comparisons use those arguments. All percentages refer to current capital over 36 through 45 and both regimes.

## Six explicit rules

Locate each row in regime $i$ whose closed cell contains $K$. Capital bounds use units $1/100$ for base and main, $1/200$ for fine. For the indicated lower column take the largest matching integer $l_j$, and take the smallest matching upper integer $u$. Set $S=10^8$. For each row of the following table the exact rule and radius are

$$\widehat K'_j=F_i(K)-(l_j+u)/(2S), \qquad |K'-\widehat K'_j|\le(u-l_j)/(2S).$$

Divide these integers by $7,200,000,000$ for the exact uniform radius as a fraction of current capital. The columns in bands.csv use these names after “C lower”.

| Column | Without extra pages | Original | Reduction in numerator |
|---|---:|---:|---:|
| all | 93,833,220 | 93,792,362 | 40,858 |
| top cap | 68,343,874 | 68,267,999 | 75,875 |
| broad | 34,808,899 | 34,722,816 | 86,083 |
| broad+cap | 34,266,902 | 34,173,934 | 92,968 |
| stronger | 24,602,189 | 24,504,694 | 97,495 |
| stronger+cap | 24,330,243 | 24,228,621 | 101,622 |

The denominator is $2S\cdot36$. All maxima occur at 36 in bad times by exact comparison of cell widths divided by twice each left stock. Intersections cannot enlarge any bound and only one cell contributes there. This is the supremum of the certificate, not an estimate of realized error. For capital 39 in bad times removing the side pages raises the point ceiling from 2.82408327 to 2.82451458, and in good times from 2.84553185 to 2.84589058. Each summary gives unrounded integer point results at 36, 39, 42 and 45. Point results can improve on closed-cell lookups.

## Scope and classes

Order normalized assets $X=a/K$ from poorest to richest, splitting atoms by population rank. Require at least the indicated wealth floor on each group almost everywhere.

| Class | Consecutive population masses in percent | Floors in percent of mean |
|---|---|---|
| All | 100 | 0 |
| Broad | 5, 5, 15, 25, 25, 25 | 0, 5, 10, 25, 50, 75 |
| Stronger | 1, 4, 5, 15, 25, 25, 25 | 0, 5, 15, 25, 40, 65, 85 |

The optional cap bounds wealth of the top 10% by 30% of all wealth. Dependence of employment and assets is unrestricted. The direct proof below is adapted from the bands note. The model references are Krusell and Smith (1998, DOI 10.1086/250034) and Den Haan, Judd and Juillard (2010, DOI 10.1016/j.jedc.2009.07.001), with zero benefits.


## Economy and household policies

Use the original zero-benefit, common-discount-factor, capital-only benchmark [1], with labor units and transitions as in [2] and benefits reset to zero. Write $B,G$ for aggregate regimes, $U,E$ for employment states, and $d=1-\delta$. Parameters are
$$
 \beta=.99,\quad \alpha=.36,\quad d=.975,\quad z=(.99,1.01),\quad
 \ell=10/9,\quad L=(1,16/15).
$$
The unemployment rates are $(.10,.04)$. Use a unit mass of households with exact conditional population flows. In order $BU,BE,GU,GE$ the joint transition matrix is
$$
 P=\begin{pmatrix}
 21/40&7/20&1/32&3/32\\
 7/180&7/8-7/180&1/480&1/8-1/480\\
 3/32&1/32&7/24&7/12\\
 7/768&1/8-7/768&7/288&7/8-7/288
 \end{pmatrix}.
$$
Its aggregate transition matrix $Q$ has diagonal $7/8$. Conditional employment transitions divide the relevant entries of $P$ by $Q_{ij}$. Within each group they transport today's benchmark employment shares into tomorrow's. At aggregate capital $k$ in regime $j$, output, resources, gross return and employed income are
$$
 Y_j=z_j k^\alpha L_j^{1-\alpha},\quad F_j=dk+Y_j,\quad
 R_j=d+\alpha Y_j/k,\quad y_j=(1-\alpha)\ell Y_j/L_j .
$$
Households maximize $\mathbb E\sum_{t\ge0}\beta^t\log c_t$ subject to $c+s=x=R_j a+e y_j$, $s=a'\ge0$, $e\in\{0,1\}$. The mean of $s$ is $k'=F_j(k)-C$ where $C$ is mean consumption. Choices precede the next shock. With positive cash, saving zero would force zero consumption upon unemployment. Thus $1/c=\beta\mathbb E[R'/c']$.
The unit mass has nonnegative assets, finite mean and positive cash almost everywhere. Take any sequential competitive equilibrium with optimal plans of finite value and no additional aggregate shocks. There is no assumption that the wealth distribution is stationary. The result bounds every such equilibrium. The existence appendix establishes existence for every initial distribution meeting these conditions and the prescribed employment shares.


### Policy shape on the actual future price tree

At each node write $c_h(x)$ for optimal consumption given cash $x$ and joint state $h$. Hold the entire aggregate price tree fixed. If $j$ indexes child states, set
$$
 J_h(s)=\left(\beta\sum_jP_{hj}R_j/c_j(R_js+e_j y_j)\right)^{-1}.
$$
Then $c=J_h(s)$ and $x=s+c$. Each policy, extended by zero, is concave, increasing, and has secant slopes in $[.01,1]$. Also $c_E(x)\ge c_U(x)$ at the same cash and aggregate node.

To prove this, work back from $c=x$ at any terminal date. The weighted harmonic mean is increasing and concave, since $(\sum p_j/v_j)^{-1}=\min_{\sum b_j=1}\sum b_j^2v_j/p_j$ by Cauchy–Schwarz. Thus $J_h$ is increasing and concave with $J_h(0)=0$ by unemployment risk. The inverse of $s+J_h(s)$ is convex, and subtracting it from cash gives concave consumption. From $J_h(s)\ge .01s/\beta$ we have $c\ge .01x$. Concavity on the entire ray then bounds every secant slope below by $.01$. The conditional chance of employment is higher for an employed parent under each aggregate transition. This orders $J_E\ge J_U$ and hence $c_E\ge c_U$ at common cash.

## A bound from the aggregate Euler equation


### Passage to infinite time

Unemployment probability exceeds $.03$. Euler gives $1/c\ge .03\beta/s$, hence $s\ge .02x$ at all nonterminal nodes, including in equilibrium. From $K'\le F_G(K)$, $K'\ge .02F_B(K)$ and monotonicity, starting at $36\le K\le45$ keeps capital in $[10^{-4},400]$ since both endpoints point inward. Prices on the actual tree are bounded above and bounded away from zero.

For any given positive cash, finite-horizon optimizers admit a diagonal subsequence on this countable tree. Cash at step $t$ is at least $x_0(.02d)^t$ and at most an exponential in $t$. Thus discounted absolute log consumption is summable along the limit plan. Euler and budgets pass to the limit at every fixed node. Against any feasible alternative, concavity of log and telescoping budgets give
$$
 \mathbb E\sum_{t=0}^T\beta^t(\log\tilde c_t-\log c_t)
 \le \beta^T\mathbb E[(s_T-\tilde s_T)/c_T]\le99\beta^T.
$$
Positive parts are summable by the cash upper bound. Strict concavity implies uniqueness, so all subsequences have the same limit. This proves the preceding policy facts for every cash input. In particular, scaling cash down by a factor $\lambda\le1$ leaves consumption at least $\lambda$ times as large.


### A first upper bound

The harmonic mean is at most the arithmetic mean. Integrating Euler gives, with $q=K'$,
$$
 C\le \sum_j Q_{ij} C'_j/(\beta R_j(q)). \tag{1}
$$
Here $j$ indexes aggregate regimes. Set $b=.04525$, $u=(.9375,.9485)$ and $A_i(k)=bF_i(k)+u_i$. For every $q>0$,
$$
 \sum_j Q_{ij} A_j(q)/(\beta R_j(q))\le (u_i+bq)/(1-b).
$$
The check poly uses $1.052592$ above and $1.052591$ below $z_GL_G^{.64}$ in resources and returns. Substitute $q=t^{25}$ and multiply the difference by $\beta t^{32} R_BR_G$ with the lower returns. On the intervals cut at $0,1.14,1.15,1.16,1.17$, use $t=(a+b_*v)/(1+v)$ with endpoints $a,b_*$ and multiply by $(1+v)^{57}$. Use $t=1.17+v$ on the last ray. All resulting coefficients are positive.

For $D=\sup(C-A_i(K))_+$ over the tree, substitution in (1) yields $D\le (1-b)D/(\beta d)$ because $q=F_i(K)-C$. Thus $D=0$. The increasing floors $F_i-A_i$ exceed 36 at 36, so every future stock is at least 36.

## Tightening the two household bounds


### An aggregate upper table with two uses

On the grid from 36 to 45 with step $.001$, start $V_i(k)$ at $A_i(k)$ rounded up. Its two implications are
$$
 K\le k\ \Longrightarrow\ C\le V_i(k),\qquad
 K\ge k\ \Longrightarrow\ K'\ge F_i^-(k)-V_i(k).
$$
Here and below $+$ and $-$ denote upper and lower rational enclosures. The two claims follow initially by monotonicity of $A_i$ and $F_i-A_i$. For each trial $q$ on the same grid set
$$
 T_i(q)=\sum_j Q_{ij}V_j(q)/(\beta R_j^-(q))-\epsilon_i .
$$
Set both corrections to zero throughout the direct proof. If $K'\le q$, then $C\le T_i(q)$ by (1) with the correction. Otherwise $C<F_i(K)-q$. Thus both implications survive replacing $V_i(k)$ by the smaller of its old value and
$$
 \min_q\max\{F_i^+(k)-q,\ T_i(q)\}.
$$
For the second implication, in the first case $K'\ge F_i(k)-T_i(q)$, and in the second case $K'>q$. The trial grid need not contain the true successor. By monotonicity it suffices to test the two points surrounding the crossing. Repeat until unchanged.


### Lower and upper consumption at every cash level

For lower bounds $L$ use floors $36$ through 45 in steps of $.01$. At floor $k$ in regime $i$, round $F_i^-(k)-V_i(k)$ down to a floor $q$. For $K\ge k$, $K'\ge q$. Ignore the upper row and all references to $U$ for the direct proof. They apply only to the optional feedback below using a proved ceiling $H$. Start $L(x)=.01x$, $U(x)=x$. For each candidate saving $s$ bound $J_h(s)$ by the same formula, substituting
$$
 \begin{array}{c|ccc}
 &\text{child consumption}&\text{return}&\text{employed income}\\\hline
 \text{lower}&L_j\text{ at floor }q&R_j^+(q)&y_j^-(q)\\
 \text{upper}&U_j\text{ at cap }H&R_j^-(H)&y_j^+(H)
 \end{array}
$$
Indeed the true $c_j(rs+y)/r$ increases with $y$ and decreases with $r$ by concavity. This justifies using the same return twice even if the computed upper curve is not concave.

A lower value $w\le J_h(s)$ gives a point $(s+w,w)$ below the cash policy. Take chords with decreasing slopes at least $.01$ and extend at $.01$. An upper value $w\ge J_h(s)$ gives $c(x)\le\max(x-s,w)$ by comparing actual saving with $s$. Minimize over knots and the budget. Keep the best value at each saving knot until unchanged.

## Integrating over every allowed distribution


### Removing the unknown link between employment and wealth

For a closed cell $k\le K\le q$ of width $.01$ take $r=R_i^-(q)$, $y=y_i^-(k)$, $L_e$ at capital floor $k$ and $X=a/K$. For any rational offset $d_0$ define
$$
 A_e(z)=L_e(rkz+ey)-.01rkz,\qquad
 h(z)=\min\{A_U(z)+d_0,A_E(z)\}.
$$
These functions are nondecreasing and concave by construction. Since $a=KX\ge kX$, consumption in the aggregate satisfies
$$
 C\ge .01rk-u_i^{\mathrm{jobless}}d_0+\mathbb E h(X).
$$
Here $u_i^{\mathrm{jobless}}$ is the unemployment share. The only use of the mean is $\mathbb E X=1$. The checker tries ten offsets from differences $A_E-A_U$ at selected arguments, using rational approximations. Each is valid regardless of the wealth–employment correlation. Keep the largest lower bound. For the upper bound take $V_i(q)$.


### Lower-tail limits

Order households by wealth, splitting atoms as needed. The class table gives a step function $z(p)$ below the quantile of $X$ at population rank $p$. For example, the broad floors from poorest to richest are $0,.05,.10,.25,.50,.75$ on masses $.05,.05,.15,.25,.25,.25$. Thus $\mathbb E h(X)\ge\int_0^1 h(z(p))\,dp$. With no restrictions use the zero floor.


### Adding the cap on the top tenth

Let $t$ be the 90th percentile. The bottom 90% contribute at least $.70$ to $\mathbb E X$. They hold at most $t$ each, while the top tenth hold at least $t$. Therefore $7/9\le t\le3$. Cover all possible $t$ by intervals $[b-.05,b]$ with $b$ in steps of $.05$ up to 3, starting at $.80$ or at the largest imposed floor plus $.05$, whichever is greater. The top tenth contribute at least $.10h(\max\{b-.05,z(.9)\})$.

On each bottom group with floor $z$, every normalized asset lies in $[z,b]$. Replace $h$ there by the lower chord between $z$ and $b$. Its nonnegative slope decreases with $z$. To minimize this linear cost, allocate the amount still required to reach $.70$ first to the groups with largest $z$, up to their capacities. Exchanging a unit from a more costly group to an available cheaper one proves this rule. If the group has mass $p$ and receives extra wealth $d$, charge $d/(b-z)$ units of population at $h(b)$ and the rest at $h(z)$. This relaxes within-group ordering and remains a lower bound. Minimize over the intervals for $t$ and keep the better of this and the preceding bound.

## Optional feedback for main and fine only

Use the first pass to establish the next two results. Then repeat the aggregate and lower household proof with the stated positive corrections. The base forecast never uses these results.

## A ceiling for all future capital


### Growth in one quarter

Let $D_i(k)=(.99d-1)k+(1-.01\alpha)Y_i(k)$. This equals resources less current capital and $.01R_i(k)k$. The tangent to $D_G$ at 42 has negative slope and is below $2.58$ at 36. Hence $D_i(k)<2.58$ for $k\ge36$, and both functions decrease above 42. The employed consumption floors at 36 evaluated at the minimum employed wage, weighted by the employment shares, exceed $1.33$ in both regimes. The minimum slope $.01$ then gives $K'-K\le g=1.25$ everywhere.


### Excluding a first crossing

Take a proposed ceiling $H>45$ with $f=H-g\ge45$. Before the first violation the current stock must be in $[f,H]$. At least $n=\min(40,\lfloor(H-45)/g\rfloor-1)$ prior periods have occurred and $K_{-j}\ge f-jg$ for $1\le j\le n$. Use these lower stocks for wages and $H$ for lower returns. The first test uses only nonnegative assets. Later tests use household upper policies proved under the preceding, larger ceiling.

For each length $t\le n$ of consecutive employment immediately before today, start at zero assets $t$ quarters ago. For $j=t,\ldots,1$ update the asset floor $a$ to
$$
 \min_i \{x_i-U_{iE}(x_i)\},\qquad x_i=R_i^-(H)a+y_i^-(f-jg)
$$
with downward cash rounding. This works since $x-U(x)$ is nondecreasing. Denote the resulting floors by $a_t$, including $a_0=0$. They are nondecreasing.

Given employment status today, the conditional probability of employment one date earlier is at least $p_U=3/8$ or $p_E=59/64$, respectively. These are the minima over the four aggregate transitions of the employed-to-current-state flow divided by the current share. The conditional employment process is Markov in reverse time for a fixed aggregate history. Thus conditional on state $e$ the chance of a streak of at least $t\ge1$ is at least $p_e p_E^{t-1}$.


### Testing the cap

At the capital floor 45, the residual
$$
 b_e(a)=L_{ie}(R_i^-(H)a+e y_i^-(f))-.01R_i^-(H)a
$$
is nondecreasing. The actual consumption exceeds or equals $.01R_i(K)a+b_e(a)$. Average $b_e(a_t)$ under the preceding lower survival probabilities, truncating the streak at $n$, then average over employment to get $b_i$. If $D_i(f)\le b_i$ in both regimes, $K'\le K$ at the proposed crossing, which is impossible. Successive verified ceilings are $110.75,94,92,91.75$. No simulated history is used.


## Feeding the household bounds back


### A separation at common assets

Write $d_i(a)=c_{iE}(R_i a+y_i)-c_{iU}(R_i a)$. This compares policies on the same tree. The policy ordering and slope give $d_i(a)\ge .0254$. Write $p_{iej}$ for the conditional probability of unemployment next quarter given aggregate transition $i\to j$ and current employment $e$, and $\Delta_{ij}=p_{iUj}-p_{iEj}>0$.

At current assets $a$, let $s$ be the unemployed household's saving. If $s<1$, the upper knot at saving one implies $c_{iU}\le1.05$, whereas $c_{iE}\ge1.50$. For $s\ge1$, let $v_j$ and $v_j+D_j$ be the two child consumptions at assets $s$. From the ceiling, returns are in $[.99,1.014]$, and the floor at cash $.99$ gives $v_j\ge.4$. Suppose $D_j\ge w_j>0$. Then
$$
 J_E(s)-J_U(s)=\beta J_E(s)J_U(s)
 \sum_j Q_{ij} R_j\Delta_{ij}\frac{D_j}{v_j(v_j+D_j)} .
$$
Here $J_E\ge J_U\ge1/(\beta\sum_j Q_{ij}R_j/v_j)$. Use $D_j/(v_j+D_j)\ge w_j/[v_j(1+w_j/.4)]$ and Cauchy–Schwarz. The difference is at least
$$
 b_i^*=\left[\beta\sum_j Q_{ij}1.014(1/w_j+2.5)/\Delta_{ij}\right]^{-1}.
$$
At cash $R_i a+b_i^*$ the employed policy consumes at least $c_{iU}+b_i^*$ by the saving inversion. The remaining wage adds at least $.01(y_i-b_i^*)$. Updating $w_i$ to $.0254+.99b_i^*$ ten times, rounding down, gives $w_B\ge.042$, $w_G\ge.036$. All updates stay below $.1$.


### Strict improvement to (1)

Condition first on aggregate transition $i\to j$. For $p=p_{iej}$ and child consumptions $v,v+D$, the arithmetic mean exceeds the harmonic mean by
$$
 \frac{p(1-p)D^2}{p(v+D)+(1-p)v}
 \ \ge\ \frac{\min(p(1-p),(1-p)^2)\, w_j^2}{pv+(1-p)(v+D)} .
$$
Apply the arithmetic upper bound across aggregates after taking the conditional harmonic means. Integrate over parents and use Jensen for the reciprocal. Whenever $K'\le45$, $C'_j\le3.2$ by the first bound. Subtract from (1) at least
$$
 \epsilon_i=\sum_j Q_{ij}
 \frac{\min_e\{\min(p_{iej}(1-p_{iej}),(1-p_{iej})^2)\}w_j^2}
 {3.2\beta\cdot1.014},
$$
rounded down to $.00002123$ and $.00001382$. This is used only for the branch $K'\le q\le45$.

## Details of the short steps and hand audit

### Policy and averaging

- For the harmonic identity apply Cauchy–Schwarz to $b_j\sqrt{v_j/P_{hj}}$ and $\sqrt{P_{hj}/v_j}$. The dot product is one. Choose $b_j$ proportional to $P_{hj}/v_j$ to attain equality. The minimum of affine functions is concave. If $g(s)=s+J(s)$, then $g(\theta s_1+(1-\theta)s_2)\ge\theta g(s_1)+(1-\theta)g(s_2)$. Apply the increasing inverse to obtain convexity of saving. From $\beta c\ge.01(x-c)$ obtain $c\ge.01x$. Any secant below .01 would violate that lower bound far enough to the right.
- In the log comparison the numerator of $(\tilde c-c)/c$ equals $R(\tilde a-a)-(\tilde s-s)$. In the discounted sum, conditioning the asset term one period back gives exactly the preceding saving difference divided by consumption via Euler. Initial assets agree, and $s/c\le99$ covers the final term.
- The employed masses multiplied by labor per worker give $L_i$. Thus mean wages are $(1-\alpha)Y_i$ and capital income is $dK+\alpha Y_i$. In (1) integrate the arithmetic average of child consumptions divided by child returns. Conditional on the aggregate shock, exact individual transitions and the parent's optimal saving reproduce precisely the child population.

### Polynomial and aggregate table

Use $a_j^\pm$ for the output coefficients bracketed as above and $r_j=dt^{16}+\alpha a_j^-$. The polynomial in the sign check is
$$
 P(t)=\beta (u_i+bt^{25})r_0r_1/(1-b)-\sum_j Q_{ij}(u_j+bdt^{25}+ba_j^+t^9)t^{16}r_{1-j}.
$$
On $[l,l+h]$ form $v_a=\sum_{j\ge a}P_j{j\choose a}l^{j-a}$. After substituting $t=l+hx/(1+x)$ and clearing the denominator, the coefficient at degree $s$ is $\sum_{a\le s}v_a h^a{57-a\choose s-a}$. On the final ray use $v_s$ at $l=1.17$. The file polynomial.csv gives all 580 coefficients as fractions. The substitution for $D$ reads $(1-b)C\le u_i+b(F_i-C)+(1-b)D/(\beta d)$. Add $bC$ on both sides and take the positive-part supremum.

For each candidate next stock, the first branch of the maximum decreases and the other increases, so the first point with $q+T_i(q)\ge F_i^+(k)$ and its predecessor suffice. At either edge clip the index to the grid. To round by hand, obtain $S Y$ from the unique integer $n$ with $n^{25}\le S^{25} z_i^{25}k^9 L_i^{16}<(n+1)^{25}$. Use $n,n+1$ for bounds. Round $R,y$ outward to units of $1/S$. For the upper table round $V/R$ up, round the weighted average up, divide by $\beta$ rounding up, then subtract the integer correction. Minimize over trials and the old bound. Every update preserves the claimed inequalities, without any appeal to equality in the fixed-point limit.

### Household table

For $r\le r^+$, $rs+y\ge(r/r^+)(r^+s+y^-)$, so $c(rs+y)/r\ge c(r^+s+y^-)/r^+$ by concavity at zero. Reverse the comparisons for the other bound. If $w\le J(s)$ then actual saving at $s+w$ is at most $s$ by monotonicity of $g$. For an upper knot, actual saving either exceeds $s$, leaving consumption at most $x-s$, or is smaller, giving consumption at most $J(s)\le w$. Since knots and upper ordinates increase, between consecutive $s_j+w_j$ the best bound is $\min(x-s_j,w_{j+1})$.

For the lower calculation use saving knots .001 through .029 in increments of .001. Multiply the last one repeatedly by 1.035, rounding to nearest multiple of $10^{-8}$ (ties to even) until first reaching 180. In fine insert each adjacent midpoint rounded down. At each step take child cash rounded down. Evaluate on a chord by multiplying the cash increment by the ordinate increment, dividing by the knot distance and rounding down. At the last ray divide the cash increment by 100. If $r,v$ are scaled return and child consumption, round $10^{11}r/v$ up to $t_j$. Use
$$
 \left\lfloor\frac{100\cdot11520\cdot10^{11}S}{99\sum_j (11520P_{hj})t_j}\right\rfloor
$$
then round down to a multiple of ten. Retain larger previously proved ordinates. Starting at zero add points in order, deleting a middle point whenever the right slope would exceed or equal the preceding slope, discarding any final segment with slope below .01. These deletions only connect previously proved points. Start all child curves at $.01x$. Stock floors use the greatest listed stock no higher than the proved successor floor, capped at 45. The upper algorithm reverses rounding, keeps smaller values, and starts with the budget. Its knots run from zero to 6, 20, 100, 300 with respective increments .002, .01, .1, 1.

### Cap, employment and feedback

In the employment adjustment $h(X)\le A_e(X)+d_0(1-e)$. Subtract and average to obtain the stated term $-u_i^{\mathrm{jobless}}d_0$. For two lower endpoints $z_1<z_2<b$, concavity puts $h(z_2)$ above the chord from $z_1$ to $b$. Subtracting from $h(b)$ and dividing by $b-z_2$ proves the chord slope ordering. Increasing $b$ can only flatten that chord and widen the admissible set, justifying endpoint relaxation. For exact table replication round $rkX$ down, evaluate the lower policy, subtract one hundredth of the rounded cash component rounded up, and subtract two extra units of $1/S$ to cover the discarded input fraction. Generate offsets as the employed minus unemployed values at normalized wealth $0,.50,.75,.85,1,1.25,1.50,2,2.50,3$. Compute each weighted residual sum as a fraction and round down. Round the employment offset deduction up. Use the larger of uncapped and capped lower bounds when both apply.

In the optional first-crossing proof, if $T$ is the proposed first date over the ceiling, then $K_{T-1-j}\ge H-(j+1)g$ by summing $j+1$ one-step growth inequalities. Bayes' rule gives the backward probability of previous employment conditional on current state $e$ as previous employment share times $P_{iE,je}$ divided by $Q_{ij}$ times the current state share in the denominator. Multiplication of conditional probabilities gives the streak lower bounds. For survival probabilities $p_1,\ldots,p_n$, weight the consumption values by $1-p_1,p_1-p_2,\ldots,p_{n-1}-p_n,p_n$. Summation by parts gives the initial value plus the sum of successive nonnegative increments times their survival probabilities.

In the spread estimate put $A=\sum Q R/v$ and $B=\sum Q R\Delta/[(1/w+2.5)v^2]$. Then $(J_E-J_U)\ge B/(\beta A^2)$, and Cauchy–Schwarz gives $A^2\le B\sum QR(1/w+2.5)/\Delta$. The small-saving case follows by $c_U=J_U(s)\le J_U(1)$ and the upper knot at 1. Finally, multiply the conditional arithmetic-minus-harmonic gap by $pv+(1-p)(v+D)$. The resulting ratio of two linear forms in $v,D$ is bounded below by the smaller coefficient ratio, giving the displayed minimum. Applying convexity of $1/x$ after averaging over parents bounds this last denominator by the aggregate ceiling in the reciprocal estimate.

This gives hand calculations and all finite iteration prescriptions. The millions of intermediate household entries are regenerated by the verifier rather than printed or independently hand-audited. A short program-free proof of each numerical maximum remains unavailable.
