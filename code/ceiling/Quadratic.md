# A common quadratic potential for the household bounds

The 201 rows of `potential.txt` correspond to integer assets 0 through 200. Divide every entry by $10^8$. Each of the three successive blocks of five columns gives coefficients of a single degree $r=0,1,2$ in this order,
$$
V^r_{BU},\quad V^r_{BE},\quad V^r_{GU},\quad V^r_{GE},\quad U^r.
$$
Interpolate each coefficient linearly in assets. For stock $k$ and assets $a$ use
$$
V_v(k,a)=\sum_{r=0}^2 V_v^r(a)(k-40)^r,\qquad
U(k,a)=\sum_{r=0}^2 U^r(a)(k-40)^r.
$$
Continue $V_v(k,\cdot)$ from 200 with slope one and $U(k,\cdot)$ with value zero. The exact checks give $V_v^2\ge0$ and $U^2\le0$ everywhere. All degree-two coefficients vanish on $[191,\infty)$, and all coefficients of $U$ vanish on $[0,1]$ and $[191,\infty)$. The checks of slopes between .15 and 1 on the tail remain sufficient since those slopes are affine in $k$.

At a pre-shock history, integrate the following expression over the actual population of inherited assets $a$ and previous types $v$,
$$
\Pi=\int\left[V_v(k,a)-\sum_{w=(j,e)}P_{vw}\frac{R_j(k)U(k,a)}{c_w}\right]d\mu .
$$
Here $w$ indexes current regime and job, $P_{vw}$ is the exact joint transition probability and $c_w$ is the consumption chosen for that branch. The notation permits arbitrary dependence on the full history. This quantity is bounded by bounded stock, linear growth in assets, market clearing and $c_w\ge .01 R_j(k)a$ on the support of $U$. For saving $s_w$, successor stock $q_j$ and date-to-date change $\Delta\Pi$, the household Euler equality gives
$$
\mathbb E_{-}\Delta\Pi
=\int\left[\sum_{w=(j,e)}P_{vw}\left(
 V_w(q_j,s_w)+\frac{R_j(k)U(k,a)-U(q_j,s_w)/.99}{c_w}
\right)-V_v(k,a)\right]d\mu .
$$
In particular the conditional change on the left is the same in all the tables. This is essential for taking the pointwise minimum of appropriate bounds.

## Interpolation used by the checkers

Hold the actual asset, savings, consumptions, prices and transition probabilities fixed during this interpolation. The contribution depending on $q_j$ is convex because its quadratic coefficient for each household and job is
$$
 V_w^2(s_w)-\frac{U^2(s_w)}{.99c_w}\ge0.
$$
An upper bound at the artificial successor coordinates therefore extends by taking chords, also when the two regimes have separate coordinates. Linear interpolation in savings between integer asset knots is exact at a fixed successor stock. At those knots the checkers round future $V$ up and future $U$ down, including the quadratic terms.

For current stock let $k_0=h/50$, $k_1=(h+1)/50$, $k=(1-x)k_0+x k_1$. Then
$$
(1-x)(k_0-40)^2+x(k_1-40)^2-(k-40)^2=x(1-x)(.02)^2\le .0001.
$$
The checkers replace $(k_b-40)^2$ at each current endpoint by $(k_b-40)^2-.0001$ before evaluating the current potential. The interpolated result gives a lower bound for current $V$ and an upper bound for current $U$. These are precisely the directions needed for $-V+R_j U/c_w$ since $R_j/c_w>0$. When the algorithm bounds the return in an interval, multiplication by the upper endpoint for nonnegative current $U$ and the lower endpoint for negative current $U$ gives a valid upper bound. Rounding $U$ up before this operation is safe because both return endpoints are positive. The adjustment applies to the current argument alone.

Equivalently, at a fixed normalized successor coordinate the artificial successor stocks interpolate affinely between the two current endpoints. The future convexity inequality and the current-stock correction may then be applied with the same weights $1-x,x$. Consumption prices and the job-risk charge only involve the actual choices and price data, so this step does not interpolate different household policies. Bounds for predictor errors, stock-cell prices, the asset distribution, and the tail are supplied by the corresponding table proofs. For any price refinement using endpoint-specific prices, that refinement must also cover the variation of actual prices across the stock cell.
