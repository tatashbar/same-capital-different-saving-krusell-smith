# Transport of household assets with capital-dependent multipliers

## Statement

Assume every hypothesis of Sections 1–3 of the previous research note in KS_Ceiling and the input bounds in its Appendices 1, 2 and 3. The result is for all strictly stationary sequential equilibria with exact job flows conditional on personal histories, positive finite aggregate capital, full information about the public continuation tree, optimizing households of finite value, and the regime process as the sole new public shock. No uniqueness, irreducibility of the population process or stock-only law is needed.

As in that note, at a pre-shock history let the previous regime be $i$, today's capital $k$, the two branches $j=B,G$, $q_j$ the next stocks, $C_j=F_j(k)-q_j$ and $Q$ the regime transition. Select an applicable cell $[h,h+1]/50$ with $1811\le h\le2514$. Let $p_j$ be the transferred lower stock predictor and $b_j$ the improved upper increment on this cell. Set
$$
 u_j=\frac{q_j-p_j(k)}{k+b_j-p_j(k)}.
$$
The denominator is positive and $0\le u_j\le1$.

The table upper.txt has rows $h,i,t,A_{00},A_{01},A_{10},A_{11}$. Let $\eta=t/1000$ and $B_{it}$ be the bilinear interpolant on the unit square with corner values $A_{bc}/10^{10}$, where $b$ is the coordinate of branch B and $c$ of G. All 13 inequalities
$$
 \mathbb E[\Pi_{t_0+1}-\Pi_{t_0}\mid \mathcal F_{t_0^-}]
 \le B_{it}(u_B,u_G)-\eta\sum_j Q_{ij}C_j
$$
hold simultaneously at the pre-shock history of date $t_0$ for one bounded population quantity $\Pi$. Consequently their pointwise minimum has nonnegative stationary expectation and almost surely nonnegative lower limiting time average. For an alternative bound constant in the $u$ coordinates, the scalar fourth column of plain.txt divided by $10^{10}$ may replace $B_{it}$.

## A capital-dependent population quantity

The witness potential.txt has rows for integer assets 0 through 200 and ten columns in units of $10^{-8}$. The first four columns specify $V_v^0(a)$ for joint types in the order BU, BE, GU, GE. Column 5 gives $U^0(a)$. The last five columns give $V_v^1(a),U^1(a)$ in the same order. Interpolate all functions affinely between consecutive asset knots and set
$$
 V_v(k,a)=V_v^0(a)+(k-40)V_v^1(a),\qquad
 U(k,a)=U^0(a)+(k-40)U^1(a).
$$
For $a\ge200$, continue $V_v(k,a)$ at slope one. The function $U$ vanishes for $a\ge191$ and $a\le1$. The verifier checks that every slope of $V_v(k,\cdot)$ at assets at least 191 is between .15 and 1, by testing both stock endpoints 36 and 51. Other asset slopes may have either sign.

At a pre-shock history, each household has previous joint type $v$ and asset $a$. Write $w=(j,e)$ for the new joint type, $P_{vw}$ for its probability, and $s_w,c_w$ for actual saving and consumption in that branch. Define $\Pi$ by integrating
$$
 V_v(k,a)-\sum_wP_{vw}R_j(k)U(k,a)/c_w
$$
over the population. Since $c_w\ge .01R_j(k)a$ and $U$ vanishes near zero and outside a compact asset interval, the second term is bounded. Bounded capital and the tail slope of $V$ bound the population integral of the first. Exact conditional job flows and the household Euler equation give the conditional increase of $\Pi$ plus $\eta\sum_jQ_{ij}C_j$ as the integral of
$$
 \sum_wP_{vw}\left[V_w(q_j,s_w)+\eta c_w+
 \frac{R_j(k)U(k,a)-U(q_j,s_w)/.99}{c_w}\right]-V_v(k,a). \tag{1}
$$
Indeed $q_j$ and $s_w$ are known before the next draw so $U(q_j,s_w)$ can be multiplied into the Euler equality. The calculation works for either sign of the multiplier. Positive cash and interior saving hold for almost every household by the preceding Euler proof.

## The eight corner tests

The lower stock coordinates used in grid.py are the two endpoint values of $p_j$ computed with output rounded down in units of $10^{-8}$ by 25th powers, rounded down again after subtracting the exact consumption polynomial, then lowered another $10^{-7}$. Write $L_j(k)$ for their chord. The verified derivative bound $|p_j''|\le.0013$ yields
$$
 0\le p_j(k)-L_j(k)\le 10^{-7}+2\cdot10^{-8}+.0013(.02)^2/8
 =1.85\cdot10^{-7}.
$$
The extra downward charge exceeds the interpolation cost by $3.5\cdot10^{-8}$. The exact upper stock chord is $k+b_j$. Put $x_j=(q_j-L_j)/(k+b_j-L_j)$. The verifier checks both endpoints of every chord width are above .16.

Fix the actual population, assets, savings, consumption and returns at their realized values in (1). Treat only the arguments $k,q_B,q_G$ of the functions $V,U$ as variable. The resulting expression is affine in those arguments. Under $q_j=(1-x_j)L_j(k)+x_j(k+b_j)$ it is affine separately in the stock and each $x_j$. Thus interpolation of the eight corners, using the same household data at every corner, recovers (1) exactly. These artificial corners need not themselves be equilibria. At every corner the current stock cell's uniform price and saving enclosures still apply to the fixed data, and the mean inherited asset lies somewhere in the cell. This argument avoids differentiating through household choices. It also explains why the two endpoints of the current stock are tested even though the stored table only retains the larger bound for each pair of successor endpoints.

## Population and tail checks

At each corner, strict.cpp uses the saving polygons from Appendix 2 and the inherited conditional CDFs from Appendix 3. The local inputs.py extends the integer saving knots through 200 with the same directed formulas. The given lower cash table covers these arguments, as checked by the segment search. The following details specify the changes to their directed integer computations.

* At successive integer assets round the future $V_w$ up and current $V_v$ down. Round $U(k,a)$ up before multiplying by the larger return endpoint for positive rounded values, the smaller for negative ones, then round that product up. Round $U(q_j,s)$ down. Affine interpolation preserves these bounds between knots. Use the upper price endpoint for $\eta c_w$ when $\eta\ge0$, the lower otherwise. Both endpoints are tested for the denominator of the remaining fraction.
* In the polygon for $0\le a\le200$, cut each unit asset strip at integral savings. For an affine part $D$ and affine numerator and denominator $N,c$, the expression $D+N/c$ is affine on fixed-cash lines. Each edge is verified by the same quadratic test as in Appendix 2, first for upper bounds on the verticals and then for excess over their chord. At a shared vertical the larger of the two adjacent excesses is used. The zero-cash origin has zero numerator. In the final asset strip and in the tail, the saving lower bound at 200 is at least 191. On the tail, both Euler numerator terms vanish and the future function $V_w(q_j,s)-\eta s$ is nondecreasing with slope at most $1-\eta$. At asset 200 use the upper checking vertex $g_{200}$, then extend by the upper slope $(1-\eta).99R^++\eta R^*$ with $R^*$ determined by the sign of $\eta$ as in Appendix 2. Subtract the unit slope of the current function.
* Mix over the joint shock at a common inherited asset. The asset adjustment is capped by the negative of the last mixed tail slope. Add the adjustment times assets before taking suffix maxima, average using the inherited CDF coupling, then subtract the smaller adjustment times stock over both endpoints of the stock cell. Only the final tested adjustment matters. This proves the stored integer upper at each corner. The checker takes the larger over the two current-stock endpoints. Its resulting four numbers, divided by $10^{10}$, bound the full conditional quantity by bilinear interpolation in the $x_j$ variables.

For passage to the simpler coordinates $u_j$, use $|x_j-u_j|\le1.85\cdot10^{-7}/.16$. post.py checks that the range of the four uncorrected corner values is below .1, so each partial derivative of their bilinear interpolant is at most .1 in absolute value. The total correction is at most $2(.1)(1.85\cdot10^{-7})/.16=2.3125\cdot10^{-7}$. Each entry of upper.txt already includes the slightly larger correction $2.5\cdot10^{-7}$. This leaves $1.875\cdot10^{-8}$ of slack. Taking the constant maximum of the four uncorrected values directly also proves the plain.txt bound.

Finally the population changes telescope, and their deviations from the conditional means are bounded martingale differences. This proves the stationary and sample assertions without requiring an ergodic population law.

## Conditioning the drift on future excess saving

For the table zupper.txt also assume the household saving corollary in “A lower consumption bound from future excess saving” and use its cashbound.txt. Let $Z_j$ denote the continuation variable there evaluated at today's realized branch $j$. Thus
$$
Z_j=d_j+.84(Z_j)'_j+.10(Z_{1-j})'_j, \qquad d_j=q_j-p_j(k), \qquad 0\le Z_j\le6.1,
$$
where the subscripts on a prime indicate the history after branch $j$. Define $m_B(h)=4$ below index 2050 and $5$ otherwise, and $m_G(h)=8$ below index 2025 and $4$ otherwise. Write $B^Z_{it}$ for the same bilinear interpolation using zupper.txt. The same bounded potential satisfies
$$
\mathbb E[\Pi_{t_0+1}-\Pi_{t_0}\mid \mathcal F_{t_0^-}]
\le B^Z_{it}(u_B,u_G)-\eta\sum_jQ_{ij}C_j-\tfrac78\,10^{-4}m_i(h)Z_i.
$$
All inequalities from both tables hold simultaneously at the same history. In particular, only the branch in which today's regime repeats yesterday's carries the extra term here.

To check this assertion, ztest.cpp covers $Z_i$ by seven closed subintervals with consecutive endpoints
$$
 0,\ .1,\ .4,\ 1,\ 2,\ 3.6,\ 5,\ 6.1.
$$
In a subinterval $[l,r]$, apply cashbound.txt to the two job outcomes in branch $i$ using $Z_i\ge l$. In the other branch use $Z_{1-i}\ge0$. With the coefficients $a_n,b_n$ in that file, the upper vertex at integer asset $0\le n\le100$ can be lowered to the smaller of its ordinary value and
$$
 (a_n-\lfloor b_n l\rfloor)/10^8
$$
for the repeated regime, with zero in place of $l$ for the switch. Convexity of household saving in inherited assets justifies connecting these vertices by chords, including the chord between the new vertex at 100 and the ordinary vertex at 101. All vertices above 100 remain unchanged. The checker recomputes verticals through 100 and strips through $[100,101]$ in each subsequent subinterval, reusing the unchanged calculations at larger assets. In the excess test, zero bounds the excess on each vertical by its first test. All other polygon, mixing, capital adjustment and tail arguments apply unchanged.

For each corner and subinterval add $\tfrac78\,10^{-4}m_i(h)r$ before taking the maximum over subintervals and current-stock endpoints. The addition in $10^{-10}$ units is exactly $87500 m_i(h)(10r)$. For rows with $t>50$, with $t>5$ and $h<2050$, or with $t=-150$ and $h\ge2150$, use the ordinary table with the same addition for $r=6.1$ directly. These rows require no new household tests. The range check and change of coordinates in zpost.py give the same $2.5\cdot10^{-7}$ allowance on the other rows. This proves the stated bound, including histories that fall at any common endpoint.

## Reproduction

Run `sh run.sh /path/to/KS_Ceiling /path/to/cash.dat /path/to/cashbound.txt` using the stock and policy data from the previous package. The cash table is generated by its lower/run.sh with an output path. The final argument is the household saving table produced by the future-excess proof. The script regenerates both intermediate tables, checks them against their recorded hashes, compiles with signed integer overflow checks through the undefined-behavior sanitizer, and compares all three outputs. The certificate has 18,304 rows and 73,216 corner values after maximizing over current-stock endpoints. The observed maximum range of the four values is .0432654524 against .1. All asset comparisons, including shared knots, use weak inequalities.
