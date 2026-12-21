# A two-sided Euler restriction on the dynamics of excess saving

Take any strictly stationary sequential equilibrium of the quarterly zero-benefit benchmark. Utility is logarithmic, the discount factor is $\beta=.99$, assets are nonnegative, capital is positive and finite, and optimizing households have finite values. Use market clearing, the prescribed regime transitions with no other aggregate innovations, and exact job flows conditional on personal histories. The population and continuation tree can be public state variables. No ergodicity or capital-only transition law is required. Every assertion is almost sure at every date, including finite successor histories.

Use the production, price and transition notation of the earlier ceiling note. At current regime $i$ and stock $k$ write $q=K'$, $C=F_i(k)-q$, $\rho_j=\beta R_j$, $p_i=F_i-H_i$ with the earlier transferred polynomials, and $e=q-p_i(k)=H_i(k)-C$. The excess is nonnegative. The regime transition matrix $Q$ has diagonal $7/8$, and $P$ is the full joint transition matrix on types B0, B1, G0, G1. Child regimes are indexed by $j$.

## Theorem

The arithmetic Euler gap has the following two-sided bound, where the left side is the previous one-period loss bound and the right side is obtained below.
$$
 \sum_j Q_{ij}\ell_{ij}/\rho_j(q)
 \ \le\ \sum_j Q_{ij}C'_j/\rho_j(q)-C
 \ \le\ L_i(q).
$$
Here $\ell=10^{-9}((54826,18563),(63790,19292))$ in row order. Read $L_i(q)$ as column three or four of checked.txt divided by $10^6$ on each closed cell in the first two columns, with the upper endpoint divided by ten. Take either row at a shared endpoint. In particular $L_B\le .038911$, $L_G\le .027084$. Consequently
$$
 \mathbb E_t[e'/\rho_j(q)]\ \ge\ 1.038e-L_i(q),
 \qquad
 \mathbb E_t[e']\ \ge\ .99(1.038e-L_i(q))_+ .
$$
Thus a large excess cannot reset immediately in every branch. If $e\ge.1688$, the conditional mean of the next excess exceeds $.1349$. In the 480-quarter construction of the earlier aggregate obstruction, the last peak before each reset has excess at least $.169-.014(.01)-.0000401>.1688$, while the next quarter has excess at most $.0025+.0000401<.00255$ in both branches. This particular process violates the new restriction. The earlier impossibility result for the earlier set of aggregate inequalities remains valid. Ruling out this process does not establish a 1,000 ppm RMS ceiling.

## 1. The gap at given saving

For current joint type $v$ and saving $s$, define four positive child inputs
$$
 x_w=\frac{c'_w(R_j(q)s+b y_j(q))}{\beta R_j(q)},\qquad w=(j,b).
$$
Zero inputs can be handled by continuous extension, assigning the harmonic mean zero there. The household Euler equation gives current consumption as the harmonic mean with weights $P_{vw}$. By exact flows, the middle expression in the theorem is exactly the population average of
$$
 J_v(x)=\sum_w P_{vw}x_w-\left(\sum_w P_{vw}/x_w\right)^{-1}.
$$
The harmonic mean is concave by its representation as the infimum of $\sum_w P_{vw}u_w^2x_w$ over $\sum_w P_{vw}u_w=1$. Thus $J_v$ is convex. It is nonincreasing under addition of the same nonnegative constant to every coordinate, by superadditivity of the harmonic mean.

Use the following results from the earlier ceiling package.

* The stock range is $36.23<K\le50.30$. The lower cash curves from Appendix 1 are valid at a stock knot no larger than the true stock by the comparison and monotonicity arguments there. The Appendix 2 affine upper cash lines are valid at any stock up to their selected ceiling. Cash policies are increasing, concave through zero, with slopes in $[.01,1]$.
* At fixed inherited assets, employed child consumption is weakly higher than unemployed child consumption. The last two columns of the Appendix 4 MPC output bound their ratio minus one in millionths on rays of inherited assets. The Appendix 7 human wealth bound gives $c_w(x)\le.01(x+581)$. In particular $x_w\le s/99+6$ since $R_j>1$ and $y_j<3$.
* For a parent type conditional on the full current history, use the Appendix 3 inherited-asset CDF calculation before the next shocks. Its use here is detailed below.

Fix a closed stock cell $[h,u]$ from the output and a saving interval $[a,b]$. A lower input follows by taking $s=a$, high return at $h$, low wage at $h$, and the lower cash curve at knot $h$. An upper input follows by taking $s=b$, low return at $u$, high wage at $u$, and the upper cash lines for ceiling $u$. For a fixed actual child policy, the normalized consumption $c(Rs+y)/R$ is nonincreasing in $R$ by concavity through zero, so return substitution precedes the policy comparison. At $[1000,\infty)$ use the lower values and the bound $s/99+6$ at 1000, with the same increment $(s-1000)/99$ added to all endpoints. This covers the entire ray by the cash slope floor. The common increment only decreases the gap.

In each regime intersect the resulting rectangle with $x_0\le x_1$ and, where available, $x_1\le(1+D_j(a))x_0$ using the last applicable ratio test. For the tail the same multiplier also covers the vector after subtracting the common increment because one must justify this separately because subtracting a constant need not preserve a ratio bound. **For the tail the verifier therefore drops the upper ratio bound.** The lower ordering is translation invariant. The maximum of the convex gap over the product of the two polygons is bounded by its largest value at a pair of vertices. The only possibilities are box corners and intersections of a side with an ordering or ratio line. The common origin, when relevant, is a box corner.

## 2. From saving intervals to population averages

The saving grid has spacing $.005$ up to 20, $.05$ to 100, $.25$ to 400, and 1 to 1000, plus the tail. For every coefficient $\lambda$ among $0,10^{-5},\ldots,.0015$, subtract $\lambda a$ from the gap upper bound on the interval starting at $a$. The suffix maximum at label $n$ gives a nonincreasing majorant for $J_v-\lambda s$ at all $s\ge n/200$, $0\le n\le4000$.

Use Appendix 3 with its original forecast increment table, no change to the household updates, and all 4,000 cutoffs $n/200$ in place of integer cutoffs. For previous regime $i$ (today's regime) the predecessor ceiling is the smallest grid ceiling whose certified increasing lower stock predictor from the older forecast note is at least $u$, defaulting to 50.9. If this ceiling is $b_*$ and $T_v^{b_*}$ is the lower saving label, the conditional probability $\Pr(s<n/200\mid v)$ is at most the upper CDF of the current asset label evaluated at the last index with $T_v^{b_*}<n$. The value is zero for an empty set. Round the bound upward and difference the resulting CDF, putting remaining mass at 4000. By quantile coupling, averaging the suffix maximum over these masses bounds the actual conditional average from above. Mix types with their exact regime shares and add $\lambda u$ since mean saving is $q\le u$. The least of these verified bounds gives the displayed table.

## 3. From the gap to persistence

Write $A_i(q)=\sum_j Q_{ij}H_j(q)/\rho_j(q)$. The price and polynomial bounds on page 5 of the earlier note give $A_i'>.039/1.004>.038$, $A_i'<.054$ and $|A_i''|<.001$ by direct differentiation, without subtracting any losses. Hence $|[A_i(p_i(k))-H_i(k)]''|<.002$. On knots from 36.22 to 50.30 at spacing .02, base.py evaluates $p_i$ downward, then bounds normalized $H_j$ there from below by upward returns. It uses 25th powers to bracket output at scale $10^{13}$. After subtracting $.002(.02)^2/8$ for interpolation, the remaining margins exceed 65,583 and 36,570 billionths respectively. Thus
$$
 A_i(q)-C\ge H_i(k)+.038(q-p_i(k))-C=1.038e.
$$
Subtract the arithmetic gap, then use $e'\ge0$ and $\rho_j>.99$ to get both claims.

## 4. Replication

Run sh run.sh with the earlier ceiling package directory and the cash.dat exported by its lower/run.sh as arguments. The script reuses the verified Appendix 1, 2 and 3 kernels, takes the Appendix 4 ratios as input, and compares all new outputs with checked.txt. The coefficients in base.py are the old transferred coefficients. Cash, CDF and gap endpoints use units $10^{-8}$ with the conservative direction of rounding. The C++ program uses 128-bit intermediate integers and undefined-behavior trapping. For each polygon vertex it rounds the arithmetic mean up and the harmonic mean down. Given lower inputs in integer units it rounds $10^{24}/x$ upward before the weighted reciprocal, again dividing down. A zero lower input gives the lower harmonic bound zero. Vertex feasibility tests discard only provably infeasible points. All slope, cutoff, mass and tie comparisons in the upper-gap program permit equality. Final gaps round upward to millionths.

## 5. Use in an occupation inequality

Let $d_t=e_t/\rho_i(k)$ and $B_t=A_i(q)-C-L_i(q)$. For every increasing convex function $\phi$ finite on the working interval and every bounded nonnegative pair $G_i$, the expression
$$
 G_i(q)\phi((B_t)_+)-G_{i_{t-1}}(k)\phi(d_t)
$$
has nonpositive stationary mean and almost surely nonpositive upper limiting time mean. Indeed Jensen gives $\mathbb E_t\phi(d_{t+1})\ge\phi((B_t)_+)$, and the multiplier is known today. Shift one period and apply the strong law for bounded martingale differences. In an upper score such as equation (1) of the preceding ceiling note one can therefore add the negative of this expression. This has the opposite orientation from the preceding increasing concave tests.
