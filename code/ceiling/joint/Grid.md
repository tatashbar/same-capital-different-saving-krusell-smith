# Quarter-asset geometry and conditional mass bounds

This appendix supplies the household input bounds used by joint.cpp. The argument is the quarter-asset version of the stock and household comparisons in KS_Dynamics/final/PROOF.md. The grid spacing is .25 in inherited assets, with integer knots for saving.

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

The potential coefficients at quarter assets interpolate the original integer coefficients exactly before directed rounding at the artificial stock corners. At every fine knot round the current $V$ down and $U$ up. The bound on the product with the return uses its upper endpoint for a nonnegative rounded $U$, lower endpoint otherwise. Future arguments of $V,U$ retain the original integer knots. The integer geometry for a vertex $(a,s,w)$ in joint.cpp represents physical assets $a/(Dw)$ and saving $s/w$. Thus the product of cash with $10^8Dw$ is the integer used in the denominator calculation. The upper contribution of the current consumption term uses the price endpoint appropriate to the sign of $\eta$.

On each strip restrict choices to the polygon just proved and split it at integral savings. Apply the quadratic edge test from Appendix 2 of KS_Dynamics/prior to the same expression (1) in the earlier transport proof. This suffices because, holding positive consumption fixed, the objective on each polygon piece is affine. The first pass bounds each vertical. Subtract its bound at each endpoint of a strip and interpolate the amount subtracted affinely. The excess on a vertical is already bounded above by zero, so the second pass starts at zero and checks the two sloping boundaries and the horizontal cuts. At a shared asset knot add the larger of the two neighboring excess bounds. Positivity is checked for each price endpoint with the zero-cash zero-numerator exception at the origin.

Mix shocks at each common inherited asset and subtract the lower bound for the current potential. For the adjustment integer $t$ add $tn$ to the upper drift at index $n$, in units of $10^{-8}$. This is a slope of $Dt/10^8$ per physical asset. Accordingly the permissible adjustment is the previous mixed tail cap divided by $D$ and rounded down. Above 200 the original tail proof applies since both saving checks at 200 are at least 191, $U$ vanishes, and the future $V$ slopes on that range lie between .15 and 1. Each suffix maximum therefore bounds the adjusted drift on the whole corresponding ray. Average with the smaller labels constructed above and the exact previous-employment shares. Subtract the smaller adjustment times stock over the cell endpoints. The final tested adjustment is always admissible, regardless of the search. Take the larger bound at the two current-stock endpoints.

