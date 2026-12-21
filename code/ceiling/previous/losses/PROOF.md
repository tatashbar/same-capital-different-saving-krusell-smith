# A lower bound on the Euler loss conditional on aggregate saving

## Statement

Use any strictly stationary sequential equilibrium of the quarterly log benchmark with positive finite stock, finite-value optimizing households, exact conditional job flows, the population and continuation tree in the public state, and no aggregate innovations except the specified regime chain. All assertions hold almost surely at every date and finite continuation. Use the stock ceiling 50.30, the improved increment table and lower cash curves of the accompanying lower-policy proof. The earlier input $p_j=F_j-H_j$ is the predictor based on the polynomials of wh_paired/transferred.md.

At a pre-shock node let $i$ be the previous regime, $k$ the predetermined capital, $j$ today's realized regime, $q_j$ today's aggregate saving and $C_j=F_j(k)-q_j$. Employment flows preserve the asset composition of every prior type $v=(i,e)$. Let $a$ be the asset inherited from yesterday, $p$ the joblessness probability given $v,j$, and $c_0,c_1$ the respective consumptions today at assets $a$ conditional on job status. Write $\bar c=p c_0+(1-p)c_1$ and let $\mathcal H_p$ be the harmonic mean with these weights, extended continuously at zero. Define the population loss
$$
 L_{ij}=\int\big(\bar c-\mathcal H_p(c_0,c_1)\big)\,d\mu(v,a).
$$
The measure $\mu$ is the actual population before today's shocks. For every row $(h,i,j,t,b)$ in loss.txt with $h/50\le k\le(h+1)/50$,
$$
 L_{ij}\ \ge\ b/10^{10}+(t/1000)(H_j(k)-C_j).
$$
Take the maximum over applicable rows and any independently valid one-period lower bound. The table uses recession and expansion indices 0 and 1, all 704 stock cells from 1811 to 2514, and ten slopes from .001 through .160. In particular at $k=40$ using $h=2000$, a hypothetical lift $H_B-C_B=.25$ in transition BB implies $L_{BB}\ge .005138724$. This is a conditional inequality, with no claim that such a lift occurs.

## Why this enters the aggregate Euler test

For yesterday's actual households at their chosen savings, Euler inversion first takes the harmonic mean over today's jobs and then over today's regimes, with the former divided by today's discounted return $\rho_j(k)$. Bound the latter harmonic mean by its arithmetic mean. Integrating, yesterday's consumption is at most $\sum_j Q_{ij}(C_j-L_{ij})/\rho_j(k)$. If an earlier test already subtracts a loss floor $\ell_{ij}$ from $H_j(k)$ on the right, its random deficit to be averaged can therefore be replaced by
$$
 \frac{H_j(k)-C_j+\max\{0,\mathcal L_{ij}-(\ell_{ij})\}}{\rho_j(k)},
$$
where $\mathcal L_{ij}$ is the maximum of the affine lower bounds and $\ell_{ij}$ is independently valid. Conditional Jensen for any increasing concave test still applies. The lift term is evaluated at the realized successor. No derivative through changes of maximizing slope is required for this inequality.

## Inherited-asset mass calculation

Label assets by $n=\min(4000,\lfloor200a\rfloor)$. The finite inductions of the lower-policy proof give an upper CDF of labels and a lower saving-label map at a stock ceiling. In setup.py use the improved increment table, stock ceiling 50.30, descending ceiling step .05, 750 global and 220 local upper-policy updates, 500 global CDF iterations and 220 conditional iterations. Every iterate is conservative, so these choices require no convergence estimate.

For prior type $v$ choose the smallest stored predecessor ceiling $K$ with the downward evaluation of $F_i(K)-V_i(K)$ at least $(h+1)/50$, or 50.30 if no such ceiling exists. Here $F_i-V_i$ is the increasing lower predictor of ks_path/forecast. Yesterday's stock was at most this ceiling. Write $T_v$ for the nondecreasing lower saving-label map valid up through that ceiling and $A_v$ for the corresponding upper CDF of yesterday's assets. Today's conditional upper CDF at label $n$ is then
$$
 A_v(\max\{r:T_v(r)\le n\}),
$$
with empty-set value zero. This follows from $a=s_{\rm yesterday}$ and exact history-specific flows. Round these cumulative bounds upward at scale $10^8$. Taking differences gives the probability masses used by loss.cpp. Via quantile coupling the true inherited labels are at least the labels drawn from these masses. No ordering of employment groups is required.

## Cash bounds and conditional harmonic comparison

Let $l=h/50$, $u=(h+1)/50$. At asset class $n$ take lower cash $R_j(u)n/200+e' y_j(l)$ for today's status $e'=0,1$. Round the price inputs down, evaluate the lower curves at the two stock knots bracketing $l$ and interpolate down in $k^8$ at $l$. This gives lower consumptions for all assets in the class by monotonicity in cash and capital of the comparison. The lower curves need only enclose the comparison iterates. The allocation need not be smooth in capital.

For $n<4000$ upper-bound $c_0$ by the upper unemployment curve at assets $(n+1)/200$. Use the least ceiling covering $u$. Its stored cash upper uses the return at the lower end of the .05 stock slice. A .02 cell extending below that slice protrudes by at most .01, including the first clipped slice. Since $|R'|<.0008$ and consumption is 1-Lipschitz in cash, adding $.00001(n+1)/200$ covers that possibility. Round this correction up.

For $p=r/v$, $\eta=t/1000$ and $1\le z\le 1/p$, put $\alpha=(1-pz)/(1-p)$. Cauchy–Schwarz gives
$$
 \mathcal H_p(c_0,c_1)\le pz^2c_0+(1-p)\alpha^2 c_1.
$$
Thus the loss plus $\eta\bar c$ is bounded below by
$$
 p(1+\eta-z^2)c_0+(1-p)(1+\eta-\alpha^2)c_1.
$$
The coefficient of $c_1$ is nonnegative. Use its lower bound and select the lower or upper bound on $c_0$ according to the sign of its coefficient. Given the lower values $l_0,l_1$ and upper value $u_0$, the program chooses $z$ by clipping $\sqrt{1+\eta}$ to the interval between $\max(1,l_1/(p l_1+(1-p)u_0))$ and $l_1/(p l_1+(1-p)l_0)$. The square root and interval endpoints are rounded down at $10^8$. Only feasibility is needed. Exact integer checks enforce the range and signs even if rounding occurs at a tie. Subtract an upper bound on $\eta(.01 R_j a)$ using $(n+1)/200$ and the upward return at $l$.

For the unbounded last label choose $z=1$ and evaluate at assets 20. The loss is nonnegative and $\bar c-.01 R_j a$ is nondecreasing by the cash slope floor. This proves coverage of arbitrarily large individual assets.

## Integration and arithmetic

Take suffix minima across the lower bounds by asset label. The quantile coupling therefore gives a lower population integral using the rounded mass table. Mix prior groups with weights $(.10,.90)$ or $(.04,.96)$. This gives a lower bound on $L_{ij}+\eta(C_j-.01 R_j k)$. Subtract $\eta H_j(u)$ and add $\eta(.01 R_j(u)l)$ with directed price bounds, using that $H_j$ increases, and round downward to $10^{-10}$. This proves the claim.

All lower curve and upper curve arithmetic, prices and CDFs use the routines of the lower-policy proof. In particular the 25th roots are bracketed by integer powers. The loss expression uses signed 128-bit products and integer floor division. On each mass table the sum is exactly $10^8$ and each retained lower residual lies in $[0,1)$, so their scaled dot product is below $10^{16}$. The job denominators are at most 96. With $z\le96$, the square, probability and cash products stay below $10^{35}$ in scaled units. The compiled kernels enable undefined-behavior trapping.

The .00001 return allowance clears the slice discrepancy by at least .000002 per unit asset. Slope selection, coefficient signs, CDF comparisons, tail monotonicity, minima and maxima all allow equality. Imported cash and support inputs retain their original margins.

## Forecast-dependent loss

Let $d=H_j(k)-C_j$ and define $Z$ as in the future-excess proof. In particular $Z=d+.84Z'_j+.10Z'_{1-j}$ for the two children of the realized node. Use $Z$ here before applying any repeat or switch coefficient to it. Each line $(h,i,j,t,b,g)$ of gain_loss.txt supplies an additional lower bound
$$
 L_{ij}\ge (b+gZ)/10^{10}+(t/1000)d.
$$
At $k=40$ in transition BB, for instance, the row with $h=2000$ and $t=160$ gives $L_{BB}\ge .0030391108$ at hypothetical $(d,Z)=(.20,2)$. Every static row remains valid independently of these refinements.

Write $\omega=Z_{120}/6.1\in[0,1]$. At each label for each job, interpolate the gain.dat lower cash comparison at lower cash and lower stock as before to give $l_e+g_e\omega$ with $g_e\ge0$. Use the same fixed excess tree throughout this interpolation. The true finite comparison is monotone and concave in cash and transformed stock for each fixed tree as shown in the future-excess proof. Thus rounding the interpolation weight toward the left stock knot before separately rounding both terms down remains valid. The cash interpolation products have size at most $6S^2$, $S=10^8$, by the checked gap and ordinate limits. The transformed stock interpolation obeys the same bound.

Choose the job tangent from $l_0,l_1,u_0$ as in the static table. Retain each nonnegative coefficient times its consumption lower bound including its forecast component. Use $u_0$ when the unemployment coefficient is negative. At the last label, take the tangent at $z=1$ and the cash slope argument above. The resulting bound on the loss plus $\eta(\bar c-.01R_j a)$ is $A_n+B_n\omega$ with $B_n\ge0$. Round both intercept and slope down. For each label set
$$
 m_n=\min_{r\ge n} A_r,\qquad M_n=\min_{r\ge n}(A_r+B_r).
$$
The expression $(1-\omega)m_n+\omega M_n$ is nondecreasing in the label and still a lower bound on every higher label, as is seen by comparing both endpoints with any of those affine functions. Also $M_n\ge m_n$. Average with the same rounded CDF masses and type weights. If $\Delta$ is the resulting average of $M_n-m_n$, we can replace $\Delta\omega$ by $\Delta Z/6.1-.0006\Delta$ since $.94^{120}<.0006$. The program stores $\Delta$ scaled by $100S^2$, charges the last deduction upward and rounds the coefficient of $Z$ downward. As in the static computation both retained endpoints are checked to lie in $[0,1)$.

## Reproduction

First run the future-excess verifier with its optional third argument specifying the path for gain.dat. Give this directory's run.sh four arguments in order, the earlier lower directory, its cash.dat, the future-excess directory containing tilt.py, and the exported gain.dat. The script compares all 28,160 static rows and 28,160 forecast-dependent rows.

## Optional continuation bound for the tilted forecast table

When tilt.csv applies, set $V_B=4.643$, $V_G=4.397$ and $T_j=.84 V_j+.10 V_{1-j}$. Thus $T_B=4.33982$, $T_G=4.15778$. For every tilted bound $d+\gamma Z\le B$, the rowwise margin $(1+\gamma)V_j-B-T_j$ is at least $590319500/10^{13}$ for recession and $215324300/10^{13}$ for expansion. Running zcap.py on tilt.csv checks this claim using integers.

Let $E$ be the supremum of $(Z-V_j)_+$ over the continuation tree, which is finite as $Z\le6.1$. Then $(1+\gamma) Z\le B+Z-d\le B+T_j+.94 E\le (1+\gamma)V_j+.94E$ for each node. This implies $E\le .94 E$, hence $Z\le V_j$ and $Y=Z-d\le T_j$. This refinement uses the additional truncated-asset premise of tilt.csv only here.
