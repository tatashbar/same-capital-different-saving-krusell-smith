# How employment histories sharpen the stock ceiling

**Claim.** Under the hypotheses of the preceding top-stock proof, $M<43.33$. Consequently expected discounted future aggregate payroll is at most 320 at every support point. This is the link to the two tests under ceiling 320.

## The last move into the highest stock

We already know $M\le43.47$. Suppose $M\ge43.33$. Repeat the limiting-predecessor argument of top.md, taking actual histories with successor stocks $q\to M$. A bad predecessor $z\le42.2$ is impossible by the lower consumption test in certify.py at the global floor 36. A larger bad predecessor cannot reach the maximum since $f_B(z)<z$ there. Thus these histories can be chosen in good times and the limiting predecessor has $z<43.25$. The histories can also be chosen with a past of 100 quarters where all inequalities hold, by starting the stationary law that much earlier and discarding null sets. Eventually $43.30\le q\le43.47$.

Use the same harmonic loss $D_e$ and four inputs $v$ as in top.md. The goal is a bound on the mean loss, retaining information about how much the employed and unemployed can save. No independence between assets and employment is assumed.

## Bounding the loss at each level of saving

Use the lower household calculation of R with 1,250 updates from $.01x$, stock floors 36 through 43.3 in increments of .1 and successor floors $p_i$ rounded down. Use the upper ordinate calculation of top.md with ceiling 43.47. Both bound the actual infinite-horizon policies by induction. The exact knot construction is in build.py. The upper trial savings reach 240, so every input cash used in the iteration is below the initial allowance 100000. For a query between two consecutive cash knots $s_l+w_l$ and $s_h+w_h$, the lesser of $x-s_l$ and $w_h$ bounds consumption above. Beyond the final knot use $x-s_l$.

For a saving cell $[l,h]$ the lower input is the lower consumption curve at the cash from $l$, lower return and lower income, divided by the upper discounted return. Reverse these directions at $h$ for the upper input. Use the floor at 43.3 for the child. Bound the convex loss at the sixteen corners of this box, rounding the maximum up in billionths. The mesh boundaries are 0, 1, 5, 20, 100, 160, with successive steps .01, .025, .1, .5, 1.

For $s\ge160$ use a final box. The lower input at 160 plus $(s-160)/99$ remains valid because of the .01 slope bound. At the global ceiling 43.47 the constant vector $(324,322.55)$ is a supersolution of the payroll recursion. This is checked by inserting it into the recursion at 43.47, which maximizes the right side. Induct from zero. The individual adjustment of at most 3 in top.md and the budget inequality give
$$
 v_u\le s/99+(324+3+2.76)/99<s/99+3.34 .
$$
Use the upper endpoint $160/99+3.34$ in all four coordinates and the lower inputs at 160. The common shift cannot increase the loss by the derivative argument in top.md. Finally replace every cell bound by the maximum of itself and all bounds to its right. Denote this nonincreasing upper function by $B_e(s)$. At a boundary use the cell beginning there.

## A distribution bound from the preceding 100 quarters

Use the integer label $k(a)=\min(1200,\lfloor100a\rfloor)$ for nonnegative assets $a$. At parent state $v=(i,e)$ and label $k$, compute
$$
 x=\underline R\,k/100+e\,\underline y_i,\qquad
 T_v(k)=\min(1200,\lfloor100(x-U_v(x))\rfloor).
$$
Here $\underline R$ is the smaller lower return at 43.47 and $\underline y_i$ the lower income at 36.23. Round cash down. By monotonicity of actual saving and the upper consumption bound $k(s)\ge T_v(k(a))$. The code checks all four maps are nondecreasing and nonnegative.

Start from $A_v^0(k)=1$ on the label grid, zero at $-1$. This bounds every conditional cumulative distribution of the labels. For each child $w=(j,e')$ and prior aggregate state $i$, the proportion from parent $v=(i,e)$ equals
$$
 \pi(v\mid w,i)=m_v P_{vw}/(Q_{ij}m_w).
$$
Here $m_v$ is the respective employment-state mass conditional on its regime. The code verifies the two fractions sum to one. Conditional on parent and child employment and the aggregate transition, the distribution of parent assets is unchanged because these transition probabilities apply after every personal history.

Let $l_v(k)$ be the largest label with $T_v(l_v(k))\le k$, or $-1$ for an empty set. Form
$$
 A_w^{n+1}(k)=\max_{i}\sum_{v=(i,e)}\pi(v\mid w,i) A_v^n(l_v(k)).
$$
Round each bound upward to a multiple of $10^{-12}$. A child with label at most $k$ necessarily had a parent label at most $l_v(k)$. Conditioning on that parent's state proves the recursion by induction. Maximizing over prior regimes separately at each label only relaxes the bound. The resulting functions are nondecreasing, take value 1 at 1200 and bound the actual cumulative probabilities from above.

After 100 steps, for either current employment state $e$, use $v=(G,e)$ and assign mass $A_v^{100}(k)-A_v^{100}(k-1)$ to label $k$. Its expected value of $B_e(T_v(k)/100)$ bounds the true average loss from above. Indeed for any nonincreasing array $d(k)$ the expectation is $d(1200)+\sum_{k<1200} \Pr(\text{label}\le k)(d(k)-d(k+1))$. Every coefficient of a cumulative probability is nonnegative. Here $B_e$ decreases weakly and $T_v$ increases weakly. No actual balances are clipped in the model.

## Contradiction

The two conditional loss ceilings rounded up are .224243 and .028383. Weighting by .04 and .96 gives less than .04. Taking the same limit as in top.md gives
$$
 F_G(43.25)-43.33\ge\sum_jQ_{Gj}\frac{F_j(43.33)-43.33}{\beta R_j(43.33)}-.04 .
$$
The right side exceeds the left by at least .014378329. Hence $M<43.33$. The payroll recursion at 43.33 with constant vector $(320,318.577)$ maps both entries strictly below themselves, with margins at least .000253296 and .000138100. Monotonicity and induction on truncated sums give the claimed ceiling on infinite wage values.

Run python3 certify.py from the sharp directory to reproduce cert.txt.
