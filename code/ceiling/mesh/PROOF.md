# Household transport at intermediate successor stocks

## Claim and assumptions

Use the quarterly log benchmark in the preceding KS_Dynamics note with finite household values, nonnegative assets, positive finite capital, market clearing, exact job flows at every personal history and the prescribed regime transition as the only source of new public shocks. Work in any strictly stationary sequential equilibrium on the full-probability set of all finite continuations. The public state may contain the population and continuation tree.

Use the household potential in the local potential.txt and the notation and drift formula (1) of KS_Dynamics/final/PROOF.md. For every pre-shock history with previous regime $i$, stock $k$ in the closed cell $[h,h+1]/50$, and saving coordinates $u_B,u_G$ defined there, the conditional expected change satisfies
$$
 {\mathbb E}_{-}(\Pi'-\Pi)
 \le B_{hi\eta}(u_B,u_G)-\eta\sum_j Q_{ij} C_j.
$$
Here $B$ is piecewise bilinear on the unit square, determined by the 25 values in columns 4 through 28 of upper.txt in units of $10^{-10}$. Column $4+5b+g$ gives the node $(u_B,u_G)=(b/4,g/4)$ for integers $0\le b,g\le4$. The first three columns are $h,i,1000\eta$. The bound holds simultaneously for all thirteen coefficients. There is a single bounded population potential, so the minimum over coefficients has nonnegative stationary mean and almost surely nonnegative lower limiting sample mean by telescoping and the strong law for bounded martingale differences.

## Household potential

The 201 lines of potential.txt are for integer assets $0$ through $200$. Each line contains three successive blocks of five integers. In units of $10^{-8}$ block $r$ gives $V^r_v(a)$ for the four types in order BU, BE, GU, GE, then $U^r(a)$. Interpolate between consecutive asset knots. For $X=V_v$ or $U$ put
$$
 X(k,a)=X^0(a)+(k-40)X^1(a)+(k-40)^2 X^2(a).
$$
As in the earlier transport proof, extend $V_v$ with slope one at assets above 200, and $U$ by zero. The checks require $V_v^2\ge0$, $U^2\le0$, all quadratic coefficients zero on $a\ge191$, and every coefficient of $U$ zero on $a\le1$ or $a\ge191$. Thus the previous boundedness and Euler calculation apply directly. Specifically, integrate $V_v(k,a)-\sum_wP_{vw}R_j(k)U(k,a)/c_w$ over the pre-shock population to define $\Pi$. The slope floor for consumption and the support of $U$ bound the fraction, and aggregate capital bounds the integrated linear tail. The conditional increase plus $\eta\sum_jQ_{ij}C_j$ is the integral of
$$
 \sum_{w=(j,e)} P_{vw}
 \left[V_w(q_j,s_w)+\eta c_w+
       \frac{R_j(k)U(k,a)-U(q_j,s_w)/.99}{c_w}\right]-V_v(k,a).
$$
Only the Euler equality and exact conditional job flows enter this identity. No differentiability of household policies in capital is required.

## Saving bounds from affine consumption majorants

Let $D=4$ and let $a_n=n/D$ for $0\le n\le200D$. At a stock cell and shock type let $x^-(a),x^+(a)$ denote the lower and upper price bounds on cash as affine functions of inherited assets. Evaluate the previous lower consumption comparison using the cash table at $x^+(a_n)$ rounded upward. The interpolation in cash and in $k^8$ is unchanged. Subtract this lower bound from that rounded upper cash to obtain an upper saving vertex. Running maxima preserve the bound. The upper chord on each strip is valid because actual saving is nondecreasing in cash and convex in assets.

Use the previously certified global stock ceiling 50.30 and increment table improved.csv to construct upper cash lines $mx+b$ with the tangent argument of the earlier wealth proof, using 750 global and 160 conditional updates. All selected lines bound consumption at every cash on the covered stock range. Every retained slope lies in $[0,1]$.

For each strip choose a line by querying at its midpoint lower cash rounded down. On the entire strip the true saving obeys
$$
 s(a)\ge (1-m)x^-(a)-b .
$$
Indeed at actual cash $x$ the saving is at least $(1-m)x-b$, which is nondecreasing in $x$. At a shared asset knot take the smaller of the two adjacent affine lower estimates evaluated at the lower cash rounded down, rounding the product down too. The resulting chord lies below the selected line everywhere on the strip. If a knot estimate is negative, replace all entries through one knot past the last negative entry by zero. On entirely zero strips use nonnegative saving. At the next strip the previous shared estimate was already nonnegative, hence setting that endpoint to zero is safe. Suffix minima restore monotonicity without raising any lower value. These constructions use integer scale $10^8$.

## Finer distribution labels

Use the conditional inherited-asset proof in KS_Dynamics/prior/extension/PROOF.md with stock ceiling 50.30, improved.csv, 750 global and 160 conditional upper-policy steps, 500 global and 140 conditional mixture steps, and the same 4,001 household labels. The original increasing lower stock forecasts remain valid for finding a covering predecessor ceiling. If none passes the endpoint comparison, use 50.30.

Let $A_v(k,r)$ be the resulting upper CDF in trillionths for joint type $v$ and predecessor ceiling $k$. Let $T_v^k$ be the smaller saving-label map valid for all these stocks. The probability given the previous type of inherited assets strictly below $n/D$ is at most
$$
 10^{-12} A_v(k,\max\{r:T_v^k(r)<(200/D)n\})
$$
for $1\le n\le20D$, with value zero on the empty set. This follows from the same quantile comparison since $200/D$ is an integer. Round the upper probabilities up to $10^{-8}$ and place the remaining mass at index $20D$.

## Checking the fine polygons

The basic test uses $D=4$. A second test for $h<2100$ and $1000\eta\in\{-150,-100,-50,-25\}$ uses $D=20$. For this test subdivide each quarter strip into five equal parts. Interpolate the same certified saving bounds and round lower endpoints down and upper endpoints up at the new knots. This enlarges the permissible set. Keep the same quarter-asset mass labels, now at indices divisible by five. The cumulative entries are copied five times in succession so only multiples of five carry any added mass.

For both tests the potential coefficients at the new assets interpolate the original integer coefficients exactly before directed rounding at the artificial stock corners. At every fine knot round the current $V$ down and $U$ up. The bound on the product with the return uses its upper endpoint for a nonnegative rounded $U$, lower endpoint otherwise. Future arguments of $V,U$ retain the original integer knots. The integer geometry for a vertex $(a,s,w)$ in combo.cpp represents physical assets $a/(Dw)$ and saving $s/w$. Thus the product of cash with $10^8Dw$ is the integer used in the denominator calculation. The upper contribution of the current consumption term uses the price endpoint appropriate to the sign of $\eta$.

On each strip restrict choices to the polygon just proved and split it at integral savings. Apply the quadratic edge test from Appendix 2 of KS_Dynamics/prior to the same expression (1) in the earlier transport proof. This suffices because, holding positive consumption fixed, the objective on each polygon piece is affine. On each edge we can first replace the affine term by the chord of its computed endpoint upper values. This covers the separate upward roundings in future value, consumption contribution and the negative of the subtracted base. For the resulting chord the affine part is exactly the integer D in endpoint units. The positive product in the Appendix 2 edge test is then covered by its displayed +1 allowances, irrespective of the total number of upward roundings used to produce D. The edge test uses the denominator rounded down and the quotient rounded up above this chord. The first pass bounds each vertical. Subtract its bound at each endpoint of a strip and interpolate the amount subtracted affinely. The excess on a vertical is already bounded above by zero, so the second pass starts at zero and checks the two sloping boundaries and the horizontal cuts. At a shared asset knot add the larger of the two neighboring excess bounds. Positivity is checked for each price endpoint with the zero-cash zero-numerator exception at the origin.

Mix shocks at each common inherited asset and subtract the lower bound for the current potential. For the adjustment integer $t$ add $tn$ to the upper drift at index $n$, in units of $10^{-8}$. This is a slope of $Dt/10^8$ per physical asset. Accordingly the permissible adjustment is the previous mixed tail cap divided by $D$ and rounded down. Above 200 the original tail proof applies since both saving checks at 200 are at least 191, $U$ vanishes, and the future $V$ slopes on that range lie between .15 and 1. Each suffix maximum therefore bounds the adjusted drift on the whole corresponding ray. For the indices at or above $20D$, the checker first discards interior points lying on or below chords between two surviving neighbors in the index-value plane. This leaves the maximum unchanged for every linear tilt. On the remaining upper hull the successive slopes decrease, so the reverse scan stops at the first failure to improve. Average with the smaller labels constructed above and the exact previous-employment shares. Subtract the smaller adjustment times stock over the cell endpoints. The code uses the location of suffix maximizers to propose adjustment candidates, always at or below the tail cap, and retains the least evaluated bound. The proof does not require an optimal choice. Take the larger bound at the two current-stock endpoints.

## Holding the household data fixed at intermediate stocks

Fix a true pre-shock history, a stock cell and $\eta$. Freeze the population, its asset labels and assets, all job-contingent savings and consumptions, and the prices from that history. In particular the quantity $\eta\sum_jQ_{ij}C_j$ is frozen. In expression (1) of the earlier transport proof, vary **only the arguments of the potential functions**. Replace the current capital argument by $K$ in the closed cell and the two next capital arguments by
$$
 Q^*_j(K,x_j)=(1-x_j)L_j(K)+x_j(K+b_j),\qquad 0\le x_j\le1 .
$$
Here $L_j$ is the earlier downward chord of $p_j$. Write $F(K,x_B,x_G)$ for the resulting population integral including the frozen consumption term. The fresh symbols $x_j$ do not alter actual saving choices or any household prices. For fixed $K$ it is convex in each $x_j$, since $V_w^2\ge0$ and $U^2\le0$. For fixed $x_B,x_G$ its future terms are convex in $K$ by the same signs and affinity of the two artificial stock arguments. Current terms can have negative curvature. In each current potential at both stock endpoints the program uses $(K-40)^2-.0001$ in place of $(K-40)^2$. Indeed the chord of the quadratic minus its actual value on an interval of length .02 is at most $.02^2/4=.0001$. As every current quadratic coefficient in the drift is nonpositive, including the one in $R U/c$, interpolation of these modified endpoint terms bounds each true current term from above. All pointwise polygon, asset-distribution and tail bounds above cover the full underlying cell, hence they hold for the frozen data at every artificial argument. The artificial points need not be feasible equilibria.

At both endpoints of $K$ and at every pair of quarter nodes for $(x_B,x_G)$, combo.cpp bounds $F$ using the same population assumptions. The stock coordinates in grid.dat have scale $10^8$. For a quarter index $b$ the program passes $(4-b)L+b(K+b_j)$ in these units, then accounts for the factor four by using scale $4\cdot10^8$ in the future potential interpolation. The current stock interpolation has the original scale. At each of the 25 nodes take the larger of the two endpoint bounds. Thus this value bounds $F(K,x_B,x_G)$ on the entire stock cell for the specified artificial pair. For each applicable node the smaller of the two asset mesh bounds is used. They bound the same frozen expression at the same artificial arguments.

## Convexity of the tabulated interpolant

At any interior node of a row or column, convexity in that coordinate bounds $F$ by the average of its two neighboring values. Therefore we may replace an upper node by the smaller of its old value and the average of its two neighboring upper nodes rounded up. Repeat for rows and columns. No convergence assertion is needed. The program then adds $(b-2)^2+(g-2)^2$ in units of $10^{-10}$ to absorb rounding defects, and checks that all resulting second differences are nonnegative. This increases each bound by at most eight units before the coordinate change.

Within each little square the piecewise bilinear interpolant dominates $F$ by interpolation. It is convex in either coordinate separately because the slope jumps across the corresponding grid lines are nonnegative at both ends of every segment, and vary linearly along it. The program verifies the absolute first partials at all patch corners are at most .075, and that the constant mixed partial on each patch has absolute value at most .6. These tests use factors 4 and 16 on the relevant node differences.

At the true stock choose $x_j=(q_j-L_j)/(k+b_j-L_j)$. The artificial arguments then recover the actual ones. As in the earlier chord proof,
$$
 0\le p_j-L_j\le1.85\cdot10^{-7},\qquad k+b_j-L_j>.16 .
$$
Consequently $|x_j-u_j|\le1.85\cdot10^{-7}/.16$. The interpolant changes by at most $2(.075)(1.85\cdot10^{-7})/.16=1.734375\cdot10^{-7}$. Add 2,500 units to every node to cover this, leaving slack $7.65625\cdot10^{-8}$. The resulting function of $(u_B,u_G)$ is the table in the claim.

## Use in the aggregate check

For fixed stock, $u_j$ is affine in the corresponding saving excess. Separate convexity gives the ordinary upper chord comparison without inserting knots for the internal stock mesh. For interpolation in $k$ at fixed excesses, use smooth derivatives on each patch. Every nonzero jump in the derivative from crossing a grid line is upward, because the kink is convex in the crossing coordinate. At simultaneous crossings the two contributions add. On a grid line that is followed for an interval there is only a tangential derivative. Thus a lower second derivative bound on each smooth piece suffices for the same upper chord estimate. This argument uses $u_B,u_G\in[0,1]$ throughout the enlarged interpolation cover, which should be checked at the saving caps.

## Replication

Run the local run.sh with arguments giving the preceding KS_Dynamics package and the cash.dat generated by its prior/lower/run.sh. The script regenerates the polygon and distribution inputs, checks their recorded hashes, compiles the signed-integer verifier with undefined-behavior trapping, processes four blocks at each asset resolution and checks all 18,304 rows and 457,600 nodes, with 57,800 additional checks on the fine asset grid. The node differences, convexity and coordinate correction are tested by post.py. The household files inherited from the earlier benchmark retain their original review qualifications.
