# Pricing employment risk and wealth change on one population

## Statement

Use the notation and all hypotheses of the accompanying KS_Dynamics note. In particular the equilibrium is strictly stationary and sequential, assets are nonnegative, utility is logarithmic with finite household values, there are no benefits and no extra public shocks, markets clear, stock is positive and finite, and exact conditional employment flows hold at every personal history. Public information can include the entire population and continuation tree. Work at histories with all finite continuations as in that note.

Let $\Pi$ be the bounded household potential below, $\ell_{ij}$ the earlier one-period loss floors, and $L_{ij}$ the actual arithmetic minus harmonic gaps over jobs as defined in KS_Dynamics/losses. For stock $k$ in $[h,h+1]/50$ and previous regime $i$, put
$$
 J_i=\sum_j Q_{ij}\frac{L_{ij}-\ell_{ij}}{\rho_j(k)}\ge0.
$$
A line of upper.txt gives $h,i,1000\eta,\lambda$ and four integers. Take their bilinear interpolation in the normalized saving coordinates $u_B,u_G$ at corners $00,01,10,11$, dividing by $10^{10}$, and denote the result by $B_{hi\eta\lambda}$. Then
$$
 {\mathbb E}_{-}(\Pi'-\Pi)-\lambda J_i
 \le B_{hi\eta\lambda}(u_B,u_G)-\eta\sum_j Q_{ij} C_j . \tag{1}
$$
The rows cover $1811\le h\le2099$, $1000\eta\in\{-10,-5,0,5,10,25\}$ and integer $\lambda$ between 1 and 8. They apply simultaneously, including endpoints. In particular this is an upper bound on a **penalized** change. Applying it to the unpenalized change alone would be invalid.

## Simultaneous job prices

Fix a previous type $v$ and current regime $j$. Write $p=a/(a+b)$ for the probability of unemployment conditional on $v,j$, where $a,b$ are the integers in the joint transition matrix in units $1/11520$. At the inherited asset, denote consumption in the two new jobs by $c_0,c_1$. If $d\ge0$ and $ad\le b$, the nonnegative numbers $z=1+d$, $w=1-ad/b$ have average one. Cauchy–Schwarz therefore gives
$$
 {\cal H}_p(c_0,c_1)\le p z^2 c_0+(1-p)w^2 c_1 .
$$
This holds at zero by continuity. Since $1/\rho\ge 1/1.004>.996$, the conditional mean consumption times $\eta$ less the job loss times $\lambda/\rho_j$ is bounded above by
$$
 p[\eta+.996\lambda(z^2-1)]c_0+
 (1-p)[\eta+.996\lambda(w^2-1)]c_1 .
$$
The two prices are chosen together. This retains the actual loss paid by the same households whose choices enter the wealth change.

To verify the simultaneous bound, let $m=1000\eta$ and $\mu=996\lambda$. In joint.cpp the fee menu consists of integers from $-150$ to $750$ as listed in the source, in thousandths. For each menu entry $q\ge m$, choose a nonnegative $d$ on the $10^{-8}$ grid with $\mu d(2+d)\le q-m$ by integer bisection. Discard choices with $ad>b$. The first price can be rounded up to $q/1000$ because consumption is nonnegative. Round the second price up, in units of $10^{-9}$, from
$$
 [m+\mu(ad/b)(ad/b-2)]/1000 .
$$
If below the smallest menu entry, raise it to that entry. Otherwise use the two neighboring menu entries with exact interpolation weights at the rounded price. Upper bounds interpolate in the price because each fixed household choice contributes affinely. The menu contains $q=m$, giving the original pair of prices. Keeping only the latter above assets 60 is safe.

## Asset and stock interpolation

See Grid.md for the saving polygons, conditional labels and household upper tests. For a fixed previous type and regime, each price pair supplies an affine upper bound on the conditional household contribution on each asset strip. Here the contribution is the one in KS_Dynamics/final/PROOF.md equation (1), with the two consumption prices just obtained and before subtracting current $V$. The current stock and both successor stocks are held at the same artificial corners as in that proof. The checker takes price mixtures with upward rounding. On assets through 60 let $v_{nq}$ denote the resulting upper vertex value for price pair $q$ at index $n$, retaining the integer weights $a,b$ on the two jobs. Put
$$
 m_n=\min_q v_{nq},\qquad
 g_n=\min_q\max(v_{nq}-m_n,v_{n+1,q}-m_{n+1}).
$$
At each vertex use $m_n$ plus the maximum of the neighboring strip allowances. This dominates a single valid affine upper bound over the whole strip by choosing the pair attaining $g_n$. At 60 take the larger of both adjacent upper bounds. Above 60 the two original prices are used. Mix the two regimes and divide by the joint probability denominator, round up and subtract the current lower $V$. The inherited-asset and tail tests apply unchanged because $\eta$ is the original common price throughout the tail.

To recover the baseline, add the upper bound $\lambda\sum_j Q_{ij}\ell_{ij}/.99$. This uses $\rho>.99$ and is the variable credit rounded up in units $10^{-10}$. The charge is needed because the job-price calculation penalizes the entire gap.

## Interpolation in current and successor capital

The population quantity is defined as in KS_Dynamics/final/PROOF.md using the **local** potential.txt. Its first ten columns give the constant and linear coefficients as before. The last five give the four quadratic coefficients of $V$ followed by that of $U$, with the same asset interpolation and scale $10^{-8}$. Thus a typical function is $A(k,a)=A_0(a)+(k-40)A_1(a)+(k-40)^2 A_2(a)$. The verifier checks $V_2\ge0$, $U_2\le0$, with both vanishing above 191 and $U$ zero through asset 1. The boundedness and Euler identity of the earlier population proof still hold. Tail slopes are checked at both stock endpoints as the quadratic terms vanish there.

At stock $k$ and fixed saving choices use the same chord coordinates $x_j$ as in the earlier proof. Each successor argument is $q_j=(1-x_j)L_j(k)+x_j(k+b_j)$. For fixed current stock, the individual contribution is convex in each $x_j$ separately, since its dependence on $q_j$ is through $V(q_j,s)-U(q_j,s)/(.99 c)$. Thus its bilinear interpolation from the four corners is an upper bound. First interpolate keeping the actual penalty fixed. At each successor corner separately the penalty may then be reduced to $.996\lambda$ times the exact gap on the paired jobs for assets below the cutoff, with zero penalty above. Either convention at the common cutoff works. This relaxation is valid at actual prices for every cutoff through 200 covered by curve.py. Thus different successor corners may use different cutoffs or asset meshes, with a common potential and identical uniform interpolation charges. The cutoff for any single successor corner is held fixed between the two current-stock endpoints.

For a fixed successor corner, vary current stock through its cell while keeping all inherited assets and saving choices fixed. In this step prices vary, so $c=R(k)a+e w(k)-s$ varies as well. Here $w$ is the employed income. At the lower endpoint use the upper return and lower income from the shared cell data and their opposite enclosures within two units of $10^{-8}$. At the upper endpoint reverse the directions. These bounds follow from the directed formula in conditioned.py. The output enclosure has width $10^{-8}$, and its coefficients in the return and income are below one, so two units cover the directed rounding. At both endpoints joint.cpp replaces $(k-40)^2$ for the **current** functions by $(k-40)^2-.0001$. The replacement raises the contribution because of the signs of $V_2,U_2$. For the term $-V(k,a)$ alone it covers the entire interpolation error, as $.02^2/4=.0001$. In the $U$ term we discard the benefit of this extra correction and use the curvature estimates below. Future quadratic terms are evaluated at the actual checking corner, with directed rounding.

The following are rational upper checks on each closed quarter-asset strip. The script curve.py verifies $1.003\le R\le1.015$, $0\le w\le3$, $|q_j-40|\le4$, $|q_j-k|\le1$ and $|q_j'-1|\le.06$ at either choice of the successor chord. The powers in $R-.975$ and $w$ are $-.64$ and $.36$. Consequently
$$
 -.0008\le R'\le0,\quad 0\le R''\le.000037,
 \qquad 0\le w'\le.03,\quad -.00055\le w''\le0 .
$$
For each job the uniform interval $[m_e,M_e]$ for consumption comes from the lower cash minus upper saving and the upper cash minus lower saving at both strip ends, taking the outer bounds over the entire stock range of this table. These hold at all checking stocks by the affine polygon bounds. Let $b$ here denote the right asset endpoint and put $v_1=.0008b,v_2=.000037b$, $w_1=\max(.03,v_1)$, $w_2=\max(.00055,v_2)$. Then $|c'|\le w_1,|c''|\le w_2$, using the opposite signs of the return and income derivatives.

Write $N=R(k)U(k,a)-U(q_j,s)/.99$. For $d=0,1,2$, let $a_d,b_d$ bound the absolute values of $U_d(a),U_d(s)$ and $d_d$ bound their absolute difference. Take maxima over the enclosing integer knots and their pairs, including knots at the boundaries of the possible saving interval. The zero extension beyond 200 is covered by the last zero knot. Put $A=a_0+4a_1+16a_2$ and $A'=a_1+8a_2$. By adding and subtracting $U(k,a)/.99$, the following bound $|N|,|N'|,-N''$ respectively.
$$
\begin{aligned}
 N_0&=.008 A+1.011(d_0+4d_1+16d_2+b_1+8b_2),\\
 N_1&=.0008 A+.008 A'+1.011(d_1+8d_2+.06(b_1+8b_2)+2b_2),\\
 N_2&=.000037 A+.0016 A'+2(1.015)a_2 .
\end{aligned}
$$
In the last line the future quadratic contributes nonnegatively to $N''$. Thus $-(N/c+\eta c)''$ is bounded by
$$
 N_2/m_e+(2N_1 w_1+N_0 w_2)/m_e^2+2N_0 w_1^2/m_e^3+.025 w_2\le.046 .
$$
The unemployed strip starting at zero has $N=N'=N''=0$ identically, so the ratio vanishes and its value at zero is taken by continuity. All other minima in the denominator are strictly positive.

For a conditional pair put $p=\Pr(e=0)$, $r=1-p$, $z=r c_0+p c_1$, and $Z=r m_0+p m_1>0$. The arithmetic minus harmonic gap $G=p c_0+r c_1-c_0c_1/z$ has
$$
 G''=p(1-c_1^2/z^2)c_0''+r(1-c_0^2/z^2)c_1''
      +2pr(c_0'c_1-c_1'c_0)^2/z^3 .
$$
The first terms are at most $p v_2+\max(r v_2,(1/r-r).00055)$. Two bounds for the absolute determinant are
$$
 v_1\max(M_1-m_0,M_0-m_1)+.03 M_0,
 \qquad z\max(v_1/p,w_1/r).
$$
The first uses $c_1'-c_0'=w'$ and the second uses $|c_0'|\le v_1$, $|c_1'|\le w_1$. After cancellation of $z^2$ in the second estimate, bound remaining denominators below by $Z$. The lesser result gives $G''\le.009$ on every strip for all eight conditional probabilities. This argument is applied **before** the endpoint Cauchy prices are chosen. Those prices may differ at opposite endpoints because each bounds the actual joint quantity at its own endpoint.

For inherited assets $a>200$ use the original upper saving extension from the upper vertex $g_{200}$ with slope $.99R(k)$. Since $V(q,s)-\eta s$ is nondecreasing with slope at most $1-\eta$ on this range, the contribution is bounded above by its value at $(200,g_{200})$ plus
$$
 [(.99+.01\eta)R(k)-1](a-200).
$$
The coefficient of $a-200$ is convex in $k$. The endpoint slope checks therefore suffice, with the same interpolation allowance as on the final strip and with no penalty beyond the cutoff.

Combining the job estimates and averaging over the population gives a lower second derivative bound $-(.046+.009\lambda)$ for the terms requiring the curvature correction. The maximum excess over the chord on a cell of length $.02$ is therefore $(.046+.009\lambda)\cdot.02^2/8$. The postprocessor charges exactly $23000+4500\lambda$ in units of $10^{-10}$. The geometric interpolation over successor coordinates needs its own charge. The lower predictor differs from its checking chord by at most $1.85\cdot10^{-7}$ and the chord width exceeds $.16$. Each four-corner row has range below $.01$, so conversion to $u_j$ costs at most $2(.01)(1.85\cdot10^{-7})/.16=2.3125\cdot10^{-8}$. The postprocessor adds $2.5\cdot10^{-8}$ per corner for this conversion. These bounds are uniform in the population, with no regularity assumption on the saving choices as functions of stock.

## Verification

Run the local run.sh with the paths to the preceding KS_Dynamics package and the cash.dat exported by its prior/lower/run.sh, in that order. The script regenerates the quarter-asset inputs, verifies the recorded hashes, compiles joint.cpp with trapping of undefined signed arithmetic and checks the output and transcript byte for byte. The record covers 27,744 rows and 110,976 corner values. The checks permit equality on all envelope and tangent comparisons. No optimizer is used.
