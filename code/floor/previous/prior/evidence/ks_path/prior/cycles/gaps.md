# Missing fixed points on disconnected capital supports

**Claim.** Assume the log benchmark and stationary equilibrium of the reversals note (R). If a pair of nonexpansive exact capital rules exists on any compact capital support $S$, each rule has a fixed point in $S$. Thus all the restrictions in R under its extra fixed-point assumption hold without that assumption. The critical fixed point with genuinely disconnected support still requires a separate argument.

Every rule maps $S$ into $S$ by continuity, stationarity and positivity of every regime transition. Two stocks $x<y$ constitute a two-cycle of a rule if that rule interchanges them.

## 1. Sensitivity of the consumption policy

By R and the stationary stock argument in the dynamics appendix all capital lies in $[36.23,120]$. On that interval, for both regimes,
$$
 .99<R<1.015,\quad 2.5<y<4,\quad |R'|, |(\log R)'|<.0007,\quad
 |(\log y)'|<.01,\quad |y'|<.04,\quad F(k)-k<3.12.
$$
The last inequality uses the tangent to good net output at 70. Use current cash as the argument of the policy. Suppose two trees have corresponding stocks within $D$ at every future node, with identical joint transition law. For all positive cash $z$, in the same personal and aggregate state,
$$
 |\log c_1(z)-\log c_0(z)|\le .0793D. \tag{A}
$$

For the return perturbation, hold wages fixed. Interpolate all corresponding stocks linearly in $t\in[0,1]$ to define returns. On finite trees policies are differentiable at positive cash by backward induction, since positive saving is forced before the terminal date. Write
$$
 J(s)=\left(\beta\sum_j P_{ij}R_j/c_j\right)^{-1},\quad
 c_j=c_j(R_js+e_j y_j),\quad
 \pi_j=\beta J P_{ij}R_j/c_j,\quad m=J_s.
$$
Thus $\pi$ sums to one and $m=J\sum\pi_j R_j c'_j/c_j\ge .01/\beta=1/99$. For this inequality use $c'_j\ge .01$ and $\sum P_{ij}(R_j/c_j)^2\ge(\sum P_{ij} R_j/c_j)^2$. If the child log derivatives in $t$ at fixed cash have magnitude at most $q$, the parent derivative at fixed cash is the partial log derivative of $J$ at fixed $s$ divided by $1+m$, by differentiating $z=s+J(s)$. The return term in the partial log derivative is a $\pi$-weighted sum of the returns' log derivatives with factors $R_js c'_j/c_j-1\in[-1,0]$ by concavity through zero. Consequently the derivative magnitude is bounded by
$$
 (q+.0007D)/(1+m)\le .99(q+.0007D).
$$
Thus $.0693D$ works by induction starting at derivative zero for the terminal policy.

For the wage perturbation hold returns fixed. All wage paths changed by a factor between $\exp(-.01D)$ and $\exp(.01D)$ where positive, and zero incomes stay zero. Consumption at fixed cash increases weakly with every future income by Euler inversion. Multiplying all future wages by $v\ge1$ multiplies the consumption function at cash $z/v$ by $v$ to give the new consumption at $z$, by scaling all budgets and the log objective. This is at most $v$ times the old consumption at $z$. Apply the bound in both directions. The log change is at most $.01D$. These two perturbations together give $.0793D$. This also bounds the absolute derivative in $t$ along simultaneous linear stock interpolation, by applying the same bound on every subinterval. The mixed price trees used to separate wages and returns satisfy the same positivity and policy-shape arguments. Integration and convergence on the infinite tree (R p. 3) prove (A). This argument for wages was proposed by the independent reader of this note.

## 2. A high two-cycle cannot have close continuation trees

Let $x_0=x<x_1=x+D$ form a two-cycle in regime $i$ and suppose $\rho_1=\beta R_i(x_1)<1$. Assume the two continuation trees in regime $i$ have corresponding stocks at distances at most $D$ everywhere. This follows from nonexpansion for an exact pair, even with gaps. This section also applies to continuous exact pairs satisfying just this comparison along the tested trees.

Take the compact public-state support of the existence appendix and keep the same regime at successive steps. There is a support point over $x_0$ in regime $i$. The deterministic two-step transition is continuous and stays over that stock with that regime. A weak limit of Cesàro averages is invariant under it. Average the population over this law and over its one-step image, yielding $\mu_0,\mu_1$. Their means are $x_j-d_j$ with deficits $d_j\ge0$. The policies are the same over each phase by exact continuous forecasting and uniqueness for a given tree. Write $P_j$ for the Markov operator on assets and employment induced by the saving policy of phase $j$ and the same-regime employment transition. Then $\mu_1=\mu_0 P_0$, $\mu_0=\mu_1 P_1$, and $d_{1-j}=\rho_jd_j$ by the missing-moment identity in the existence appendix. Thus either both deficits vanish or $\rho_0\rho_1=1$, in which case
$$
 |d_1-d_0|\le .0007D d_0.
$$
Indeed $\rho_1<1<\rho_0$ and the slope bound on returns applies.

At common assets $a$ and employment $e$, compare the policies by first changing the continuation at cash $R_i(x_0)a+e y_i(x_0)$ and then changing this cash. Using the deliberately looser bound $.27D$ from (A) and the unit slope of saving,
$$
 |s_1(a,e)-s_0(a,e)|
 \le D(.0007a+.04)+(\exp(.27D)-1)c_0(a,e),
$$
where $c_0$ is at phase-zero cash. Extend to zero cash by continuity. Mean consumption in phase zero is
$$
 F_i(x_0)-x_1-R_i(x_0)d_0+d_1
 \le 3.12-D.
$$
Since $.27(3.12)<1$, the geometric series gives
$(\exp(.27D)-1)(3.12-D)\le .27D(3.12)$.

### Alternating test function

Let $a$ denote the asset coordinate function. For each $n$ define
$$
 \psi_n=\sum_{r=0}^{n-1}(-1)^rP_1^r a .
$$
The secant differences in $P_1^r a$ for ordered initial assets with common employment are nonnegative and weakly decreasing in $r$. Couple the employment paths identically and use the slope bound $\rho_1<1$ at each step. The alternating sum gives an increasing 1-Lipschitz $\psi_n$ in assets at each fixed employment. Also $(I+P_1)\psi_n=a-(-1)^nP_1^na$. Under $\mu_0$ and $\mu_1$ the employment marginals agree, so couple conditional on common employment. Then $|(\mu_1-\mu_0)P_1^n a|\le\rho_1^n(x_0+x_1)\to0$.

Now $(\mu_1-\mu_0)(I+P_1)=\mu_0(P_0-P_1)$. Testing against $\psi_n$, coupling the child employment identically and sending $n$ to infinity gives
$$
 D\le |d_1-d_0|+\int |s_0-s_1|\,d\mu_0
 \le D(.0007\cdot120+.04+.27\cdot3.12)
 =\frac{604}{625}D.
$$
This contradiction proves the high-cycle test.

## 3. The gap that contains a missing fixed point

Suppose both rules are nonexpansive. Each displacement $f_i(x)-x$ is nonincreasing. If the rule has no fixed point on $S$, the last positive and first negative displacements occur at consecutive endpoints $x_0<x_1$ of a gap, by compactness and the inward endpoint signs. Then $f_i(x_0)\ge x_1$ and $f_i(x_1)\le x_0$. Nonexpansion forces equality at both ends. Thus these endpoints form a two-cycle.

If the good rule lacks a fixed point, its upper endpoint must exceed 42.2 since the lower floor $p_G(k)$ exceeds $k$ through 42.2. Section 2 excludes this. If the bad rule lacks a fixed point, Section 2 gives $x_1\le k_*$ where $\beta R_B(k_*)=1$. We exclude this case next. Here the product of the two bad multipliers exceeds one, so both phase deficits above vanish.

### Adapting the stock and wage bounds of R

Set $m=\min S$, $M=\max S$. We have $m\le x_0<x_1\le k_*<37.398$. A bad predecessor $l$ of $m$ exists since $p_G(m)>m$. Then $l\ge x_1$ by displacement signs. With $v_i=f_i(m)-m$, the proof in R p. 6 gives
$$
 l-m+\frac{7v_B}{8\rho_B(m)}\le .009,\qquad v_G\le .226 .
$$
Indeed the first bound comes from subtracting the lower bound for the good displacement from the Euler allowance, exactly the quantity called gap in extra.py. Nonexpansion also gives $v_B=|f_B(m)-f_B(l)|\le l-m$. Both $l-m$ and $v_B$ are at least $D=x_1-x_0$ by the displacement order. As $7/(8\rho_B(m))>.86$, we get $D<.005$.

The greatest good fixed point $g$ exists and exceeds 42.2. The upper endpoint proof in R pp. 6–7 is unchanged. A bad predecessor of $M>g$ would have to lie at or below $x_0$, but its successor is at most $x_0+v_B<38$. For a good predecessor use $M-g\le v_G/2\le.113$ by nonexpansion. Above 42.3 the bad displacement is negative. These are all the facts about the bad rule needed for R's reflected floor test. Thus $g\le43.5$ and $M\le43.65$.

Use the labor present values $H_B,H_G$ of R pp. 10–11. Their ceiling 330, individual adjustment $h_{BE}\le H_B+.30$, and 26-Lipschitz bound hold since the stock enclosure and nonexpansion hold. Denote the essential asset maxima of $\mu_0,\mu_1$ by $A_0,A_1$. Both are finite. Indeed the infinite budget bound implies a two-step saving lower bound $\rho_0\rho_1 a-C$ with finite $C$ independent of employment. Above $2C/(\rho_0\rho_1-1)$ assets would grow geometrically, contradicting bounded mean under the cycle. Both employment states occur at each support maximum since employment is drawn after saving with positive probabilities. Consequently
$$
 A_{1-j}\ge s_{j,E}(A_j)
 \ge \rho_jA_j+\beta y_B(x_j)-.01(H_B(x_j)+.30).
$$
Add the two inequalities. As both $\rho_j\ge1$, the average of the two $H_B(x_j)$ is at least the average of $99y_B(x_j)-.30$, hence at least $253.488799$ by R p. 10.

In the two bad recursions the other phase appears as the successor. Subtract, moving the difference of the bad child values to the left. The fixed-child price derivative in R p. 11 is at most $26(1-1/R)$. Thus
$$
 |H_B(x_1)-H_B(x_0)|\le
 D\,\frac{26(1-1/1.015)+26/8}{1+7/(8\cdot1.015)}<2D .
$$
Both phases therefore exceed $253.48$. Pick a phase $j$ with $H_B(x_j)\ge99y_B(x_j)-.30$. Set $q=x_{1-j}$. Then $H_B(x_j)\ge99y_B(q)-.30-.02$ by the wage derivative, while $H_B(q)\le H_B(x_j)+.01$. Solving the bad recursion for $H_G(q)$ gives
$$
 H_G(q)=R_G(q)\left[8H_B(x_j)-7\frac{H_B(q)+W_B(q)}{R_B(q)}\right]-W_G(q).
$$
Relative to R p. 10 at $q$, the loss is bounded by $1.015(1.11\cdot.02+7\cdot.01)$. Thus $H_G(q)>257.30$ from the lower test $257.408371$.

For either stock in the cycle, comparison with smaller stocks costs at most $26(.009)$ since $x_1\le l$. For larger stocks use R's reversal bound 3.9. It uses only nonexpansion, the floors and $v_B\le .009$, $v_G\le.226$. Hence the global floors $(249,253)$ hold exactly as before. The comparison with $g$ is unchanged. The four good fixed-point tests of R pp. 12–15 now yield the global ceiling 285.

## 4. Aligning the two wealth maxima

Apply R p. 16 in each phase. In particular
$$
 s_E(80)\le 80+.177,\qquad c_U(z)\ge .01z+2.398662\quad(z\ge80),
$$
where $s$ takes assets as input and $c$ takes cash. Thus $s_U(80)<80-2.3$ since $80(\beta R_B(36.23)-1)<.098662$. Also, for all $a\ge80$,
$$
 s_E(a)-s_U(a)\ge .99 y_B(x_j)+2.398662-2.853>2.08 .
$$
This uses R's infinite budget upper estimate at the global wage-value ceiling 285.

Let $A=\min(A_0,A_1)$. The maximum in the next phase equals the maximum of the two saving functions at the current maximum. This follows from monotonicity, continuity and the support observation in Section 3. Consequently $|A_0-A_1|$ is at most the maximum policy difference at $A$ over the employment states. Indeed compare the maximum at $A$ in the phase giving rise to the larger successor with the maximum in the opposite phase evaluated at $A$ instead of its possibly larger actual input. Since $D<.005$, the geometric series gives $(\exp(.27D)-1)/D\le.27/(1-.27D)<.28$. By Section 2's cash comparison and by the infinite budget estimate the difference is bounded by
$$
 d(A)=.005\left(.0007A+.04+.28\cdot.01(1.015A+2.75+285.30)\right).
$$

If $A\le100$ then $d(A)<.01$. At each phase maximum at least 80, saving is therefore bounded by $A_j+.01$ in employment and $A_j+.01-2.08$ in unemployment. Interpolating by convexity between 80 and this maximum gives the two tail bounds $a+.177$ and $a-2$ of R p. 16. If the phase maximum is below 80 no tail bound is needed in that phase.

If $A>100$, set
$$
 u_j(a)=\min\{a,80+\theta_j(a-80)\},\qquad
 \theta_j=(A-80)/(A_j-80).
$$
Then $.999<\theta_j\le1$ since $d(A)/(A-80)\le d(100)/20<.001$. Each phase maximum is mapped to $A$. Up to 80 the input is unchanged and the output can only decrease. For larger inputs write $a=(1-t)80+t A_j$. Bound transformed saving by
$$
 u_{1-j}(s_e(a))\le80+\theta_{1-j}(s_e(a)-80).
$$
The right side is convex in $a$. At 80 it is at most $80+.177$ in employment and at most $80-2.3(.999)<78$ in unemployment. At $A_j$ it is at most $A$ in employment and $A-2.08(.999)<A-2$ in unemployment. Thus interpolation proves the same tail bounds with $u_j(a)$ replacing $a$.

In both cases the phase-by-phase transformed inputs have means at least $.999(36.23)$. Use identity transformations in the first case. Each transition now satisfies the saving bounds used by the last Vbad test of R, including the chords up to 80. Its potentials are increasing. Integrate the drift inequality over the two transformed laws with equal weights. The forward and current potentials cancel and have finite means by the asset caps. The mean transformed stock is at most $31.015066$, a contradiction. This finishes the missing-fixed-point argument.

## Reproduction and scope

Run **python3 check.py** without disabling assertions to check the additional rational bounds. The script uses only Python's standard library and a bisection by integer powers for the price bounds. It supplements R, the stationary stock lemma and the missing-moment argument, whose assumptions and proofs are used above. The compact support of the public process is allowed to include weak limits with missing wealth. No uniform tail assumption is used. The high-cycle argument uses only distances along the two tested trees. The deduction of fixed points and the low-cycle argument still require the global nonexpansion hypothesis.

## 5. Finite amplification tests for arbitrary continuous pairs

These tests impose no forecast slope bound and allow arbitrary disconnected support. Take one word of aggregate regimes of length $r=1,2,3$ and its associated composition of capital rules. Suppose the composition interchanges $x_0$ and $y_0=x_0+D$ with $D>0$. Write $x_t,y_t$ for the respective stocks at step $t$ following the common word. Suppose the product of $\rho_{i_t}(y_t)$ over $0\le t<r$ is strictly below one. For $r=1$ this applies to every two-cycle of the good rule, since the upper endpoint must exceed 42.2 by the floor $p_G$.

Let $n$ be the smallest positive integer with $2^n D\ge 10000$. Then on some common continuation of length at most $100n+2$, starting with the first regime of the word, the two forecast stocks must differ by **more than $h_rD$**, where
$$
 h_1=3.7,\qquad h_2=1.5,\qquad h_3=1.05.
$$
The continuation may leave the prescribed word. The theorem does not assert existence of any of these cycles.

### Sensitivity on the first part of the tree

Assume the amplification fails. For any pair of corresponding stocks through step $r-1$ of the word the next $100n$ levels of the two continuation trees are within $h_rD$. Change just those levels first, paying $.0793 h_rD$ in log consumption by Section 1. Then interpolate all deeper stocks, which are within 84 of each other. On finite trees of sufficient depth the derivative estimate of Section 1 gives $.0793(84)$ at depth $100n$. At earlier depths immediate child prices are unchanged, so the derivative bound is multiplied by at most $.99$ per step. Passing to the limit gives a total log-policy change at fixed cash of at most
$$
 .0793 h_rD+.0793(84)(.99)^{100n}
 \le .0793(h_r+84/10000)D<.08h_rD
$$
since $(.99)^{100}<1/2$.

### Comparison over a whole word

Form the two phase laws exactly as in Section 2 by averaging under the twice repeated word, placing the first regime again at its endpoint. Denote the two full-word operators on household states by $P_x,P_y$. The identity $(\mu_y-\mu_x)(I+P_y)=\mu_x(P_x-P_y)$ still holds. With identical employment paths inside the word, $P_y$ has the same slope property used in Section 2 because its product of asset Lipschitz bounds is below one. The same alternating argument bounds the difference of the two asset means by the expected absolute difference in final assets starting both operators at $\mu_x$ with identical employment draws.

Write $d_t$ for the deficits along the $x$ path, including $d_r$ at the start of the $y$ phase. Write $\rho^x_t,\rho^y_t$ for the multipliers along the two paths and $W_t=\prod_{j=t+1}^{r-1}\rho^y_j$. If $d_0$ is positive, the two products are reciprocals and the $x$ product exceeds one. In either case, telescoping the product difference gives
$$
 |d_r-d_0|\le\sum_{t=0}^{r-1} W_t |\rho^x_t-\rho^y_t|d_t .
$$
Bound the absolute asset difference at each next step by $\rho^y_t$ times its previous value plus the policy difference evaluated at the $x$ assets. Use Section 2's cash comparison, now with log sensitivity $.08h_rD$. Together with the deficit estimate this gives
$$
 D\le \sum_{t=0}^{r-1} W_t\left(
 x_t |R_{i_t}(x_t)-R_{i_t}(y_t)|
 +|y_{i_t}(x_t)-y_{i_t}(y_t)|
 +(\exp(.08 h_rD)-1)C_t
 \right).
$$
Here $y_i(k)$ denotes employed income and $C_t$ is the consumption of the $x$ population at step $t$. The combined exposure to return changes is at most $x_t$ since the population mean is $x_t-d_t$. Also
$$
 C_t=F_{i_t}(x_t)-x_{t+1}-(1-\beta)R_{i_t}(x_t)d_t,\qquad
 \sum_{t<r}C_t\le 3.12r-D .
$$
Thus $D\le3.12r$. By the geometric series as in Section 2, the sum of the consumption terms before multiplying by $W_t$ is at most $.08h_rD(3.12r)$.

For $r=1$ the initial gap is $D$. The two price terms sum to less than $.052D$, since $x_0|R'(k)|\le .64(R(k)-.975)<.026$ over the intervening interval and $|y_i'(k)|<.026$. This gives $1\le .052+.08(3.7)(3.12)<1$ after division by $D$, a contradiction.

For $r=2,3$ we have $|x_t-y_t|\le h_rD\le 3.12rh_r<10$, hence $x_t/\min(x_t,y_t)\le1+10/36.23$. The price terms are therefore bounded above by $.06h_rD$ together, since $.026(2+10/36.23)<.06$. Also $W_t\le(.99\cdot1.015)^2$. After division by $D$ we obtain
$$
 1\le(.99\cdot1.015)^2 r h_r(.06+.08\cdot3.12)<1
$$
in both cases. The rational comparisons are checked at the end of check.py.
