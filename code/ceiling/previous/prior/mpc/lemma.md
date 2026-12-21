# A. Marginal propensities on arbitrary continuations

Consider the benchmark strictly stationary sequential equilibrium with exact conditional employment flows, positive finite capital, finite household values and no additional aggregate innovations. Public histories may include the population and entire continuation. We use the household shape and Euler results of ks_path/prior/existence/existence.md, Section 2, and the stock and increment bounds of ks_path/forecast/forecast.md and its forecast.csv. Specifically, $36.23\le K\le50.9$ and $K'-K\le.45$ at every node. The maxima of the two increment columns are .293714 and .449364 in level units. Take the joint full-probability event at all dates and finite continuations, using positive probability of each finite regime word. The lemma requires no capital-only law and no bound on individual wealth.

In state $v=(i,e)$ let $x=R_i a+e y_i$ be cash and $c_v(x)$ consumption on that tree. Its omitted argument is the continuation. Write $m_v(x)$ for either one-sided derivative at positive cash. For $a\ge a_0$ the bounds are $0.01\le m_v(x)\le M_v(a_0)$, with upper values in millionths in checked.txt. In particular at $a_0=12$ the four upper values are .099516, .058552, .086781 and .056363. At $a_0=40$ they are .030199, .027440, .029200 and .027237. These intervals also cover each corresponding cash secant on that ray of the same policy. To obtain changes per unit of inherited assets, multiply both endpoints by the current gross return. The last two columns bound $10^6(c_{i1}(R_i a+y_i)/c_{i0}(R_i a)-1)$ for all assets above the indicated threshold.

## The risk tolerance identity

Order joint states as $B0,B1,G0,G1$. The parameters are $\beta=.99$, $Y_i=z_i K^{9/25}L_i^{16/25}$, $z=(.99,1.01)$, $L=(1,16/15)$, $R_i=.975+.36Y_i/K$, $y_i=(32/45)Y_i/L_i$. The joint transition law is
$$
P=\frac{1}{11520}\begin{pmatrix}
6048&4032&360&1080\\
448&9632&24&1416\\
1080&360&3360&6720\\
105&1335&280&9800
\end{pmatrix}.
$$
Suppress $v$ and write $s=x-c(x)>0$, $x'_w=R'_w s+e_w y'_w$ and $c'_w=c_w^{\rm child}(x'_w)$. Primes on child quantities denote the successor date. Euler and the cash parametrization give
$$
 c(x)=J(s)=\left[\beta\sum_w P_{vw}R'_w/c'_w\right]^{-1},\qquad x=s+J(s).
$$
Policies are increasing, concave, 1-Lipschitz and zero at zero, with slopes at least .01. At common cash, employment increases consumption weakly. These facts hold on arbitrary bounded positive price trees. Both one-sided derivatives of $J$ are finite and positive for positive $s$. By increasing inversion, each choice of side gives
$$
 \frac{m}{1-m}=\beta c^2\sum_w P_{vw}(R'_w)^2m'_w/(c'_w)^2.
$$
The child MPCs use the same side. Define the excess of risk tolerance over cash by $b=c/m-x$. It is nonnegative by concavity through zero. It increases weakly in cash since, at $u<t$, $c(t)\ge c(u)+m(t)(t-u)$ and $m(t)\le m(u)$. Define tilted probabilities $\theta_w=\beta c P_{vw}R'_w/c'_w$. Substitution gives the identity
$$
 b=\left[\sum_w\frac{\theta_w}{s+(e_w y'_w+b'_w)/R'_w}\right]^{-1}-s.
$$
For any fixed probability vector and nonnegative additions $z_w$, the harmonic mean of $s+z_w$ less $s$ increases weakly with $s$, by Cauchy–Schwarz after differentiation. It increases weakly with each $z_w$. These comparisons permit a finite propagation of lower bounds starting with zero. There is no numerical differentiation or comparison of derivatives across different trees.

## Lower and upper consumption curves

All calculations round outwards in units $1/S=10^{-8}$ unless another scale is specified. The code uses 25th powers for the price bounds. Let $L_v(x)$ now denote a lower cash curve, distinct from labor $L_i$. The upper curves $U_{h,v}(x)$ are indexed by a ceiling $t_h$ on **next** capital. Start the knots at $t_0=36.23$ and take successive steps of .45, clipping at $t_H=50.9$. The stored ceilings have indices $1,\ldots,H$. Under ceiling $t_h$, the following stock is at most $t_{h^+}$, $h^+=\min(h+1,H)$.

For any fixed true child policy, $c(Rs+e y)/R$ decreases weakly with $R$ by concavity through zero, and increases weakly with $y$. For lower Euler ordinates use high returns and low incomes at 36.23, child cash rounded down and the previous lower curves. Start with $.01x$. At any trial saving $s$, a lower ordinate $l\le J(s)$ gives $c(s+l)\ge l$ by the unit Lipschitz bound. Interpolate chords with the origin, and extend from the last retained point at slope .01. Omitting knots is valid. The included lower kernel is the one from ks_path/forecast/floor.cpp, restricted here to one stock floor. Apply 1,300 updates on savings .001 to .029 by .001, then multiply by 1.015 with nearest-unit rounding up to the first knot at least 600.

For upper ordinates, use low returns and high incomes at $t_h$ and round cash upward. An upper ordinate $u\ge J(s)$ yields $c(x)\le\max(x-s,u)$ by splitting true saving above or below $s$. Minimize over trial savings. Nondecreasing ordinates allow searching only at the last knot satisfying $s+u\le x$ and the next when present. Start with zero at the origin and 100000 at every other knot. This gives the cash bound $\min(x,100000)$ at all first child queries, each within the allowance. The initial allowance also bounds the true Euler ordinates at every trial saving since every child consumption is at most its cash and $R>1$, $y<3$, $s\le600$. Iterate 600 times at the global ceiling and once for each lower ceiling in descending order, retaining the smaller of the old and new ordinates. The previous curve applies at the successor by the stock increment bound. Upper savings knots range from 0 to 6 by .002, 6 to 20 by .01, 20 to 100 by .05 and 100 to 600 by .1. The last trial point gives a unit-slope bound for larger cash. In both kernels the terms $R/c$ use scale $10^{11}$, rounded up for lower ordinates and down for upper ordinates, then the reciprocals round outward.

## Interlocking employment and MPC bounds

Use the grid $G$ from 0 to 50 by .02, to 200 by .1 and to 500 by .5. A query $[u]$ selects the last grid point at most $u$, clipped at 500. On each pass use

* $B_{h,v}(x)$ as a lower bound on $b_v$ for any cash at least $x\in G$ and next stock at most $t_h$,
* $D_i(a)$ as an upper bound on the excess ratio $d_i(A)=c_{i1}(R_i A+y_i)/c_{i0}(R_i A)-1$ at all $A\ge a\in G$, $A>0$, without a local stock condition.

Initially use zero and infinity respectively. Bounds on the right-hand side come from the previous pass. For current regime $i$ and successor regime $j$, denote by $p_e^{ij}$ the unemployment probability from employment type $e$ conditional on the aggregate transition, obtained from $P$. Put $\lambda=p_0^{ij}-p_1^{ij}>0$ for that pair.

**Updating $D$.** With $x=R_i A$ and $s_0=x-c_{i0}(x)$, concavity and the definition of $b$ give
$$
 \frac{c_{i1}(x+y_i)}{c_{i1}(x)}\le1+\frac{y_i}{x+b_{i1}(x)}.
$$
At common cash, employed parents save weakly less. Thus $c_{i1}(x)/c_{i0}(x)\le J_{i1}(s_0)/J_{i0}(s_0)$. This ratio is bounded by the largest ratio of conditional marginal utility sums over the two aggregate children. In child regime $j$ the ratio is
$$
 1+\frac{\lambda d_j^{\rm child}(s_0)}{1+p_1^{ij}d_j^{\rm child}(s_0)}.
$$
Use global lower cash $x_-=\underline R_i a$ at each positive grid point, $b_{i1}(x)\ge B_{H,i1}([x_-])$, and $s_0\ge x_--U_{H,i0}(x_-)$ by monotonicity of saving. Replace incomes by their upper bounds and child ratios by the old $D$ at this lower saving rounded down to $G$. Use $\lambda/p_1^{ij}$ for the excess if the old bound is infinite. Multiply both ratio bounds, subtract one and round up. On a finite grid cell $[a,\tilde a)$ also cap this excess by
$$
 \frac{U_{H,i1}(\overline R_i\tilde a+\overline y_i)}{L_{i0}(x_-)}-1.
$$
Use no cell cap on the infinite last interval. Take descending suffix maxima to cover every $A\ge a$, retaining the minimum with the previous bound. At zero keep infinity.

**Updating $B$.** At cash grid point $x$, restrict next stock to $[t_{h-1},t_h]$. For each child $w=(j,e')$ use the price bounds $r_w^-,r_w^+,y_w^-,y_w^+$ on this interval. Define
$$
 s_-=x-U_{h,v}(x),\quad s_+=x-L_v(x),\quad
 X_w^-=r_w^-s_-+e'y_w^-,\quad X_w^+=r_w^+s_++e'y_w^+.
$$
Round outwards. If $s_-=0$ use zero for the new bound on this stock cell. Otherwise the tilted weight $\theta_w$ before normalization has lower and upper bounds, up to the same positive factor,
$$
 P_{vw}r_w^-/U_{H,w}(X_w^+)\quad\text{and}\quad P_{vw}r_w^+/L_w(X_w^-).
$$
Round each price/consumption quotient before multiplying by the integer weight. Obtain lower and upper bounds on tilted recession probability by using the lower recession sum against the upper expansion sum and conversely. Within successor regime $j$, the exact tilted unemployment probability is $p(1+d_j^{\rm child}(s))/(1+p d_j^{\rm child}(s))$, where $p=p_e^{ij}$. Bound it below by $p$ and above by the same expression with $D_j([s_-])$ in place of $d$, or one at infinity.

In the harmonic identity replace $s$ by $s_-$ and the additions by
$$
 \frac{e'y_w^-+B_{h^+,w}([X_w^-])}{r_w^+}
$$
rounded down. Evaluate first the conditional harmonic means in each aggregate regime and then the outer one. At both stages maximize the probability of the smaller argument within the allowed interval, and round the result down. Subtract $s_-$. These choices give a lower bound even when the probability extremes cannot occur simultaneously. Take ascending prefix minima across stock cells to cover all stocks through $t_h$, and prefix maxima across cash by monotonicity of $b$. Retain the maximum with the previous pass. In code, the previous stock prefix may already include the cash and old-bound improvements. This is valid recursively since its bound applies to the entire lower-stock range.

Apply 420 passes. For assets at least $a_0$, let $x_*=\underline R_i a_0+e\underline y_i$ rounded down. Concavity gives
$$
 m_v(R_i a+e y_i)\le m_v(x_*)\le
 \frac{U_{H,v}(x_*)}{x_*+B_{H,v}([x_*])}.
$$
Round up to millionths. All grid and iteration counts are finite choices for strength, with no extrapolation in iteration count. The infinite asset interval is covered by monotonicity, the last-cell ratio argument and true slope bounds.

## Uniform limit and replication

With $r=1.0038$ and $w=2.898$, the 25th-power price check gives $R\ge r$ and $y\le w$ uniformly. The horizon budget bound in the existence appendix, Section 5, permits these replacements in the discounted wage sum. Letting the horizon increase gives $c(x)\le.01(x+w/(r-1))$. Hence for all $x>0$,
$$
 .01\le m_v(x)\le .01+\frac{.01w}{(r-1)x}.
$$
The MPC converges to .01 uniformly over continuation trees. This rate is useful at extreme wealth, while the finite table is tighter for moderate thresholds.

Run Python 3.10+ with the command 'python3 check.py' and compare stdout with checked.txt. The source uses Python integer and fraction arithmetic and C++17 signed integer arithmetic with checked quotients, 128-bit products and undefined-behavior trapping. The output entries are rounded upper endpoints. No strict inequality in the propagation depends on a fitted slack or a numerical solver tolerance.
