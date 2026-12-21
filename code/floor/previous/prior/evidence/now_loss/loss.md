# A 3.879 ppm ceiling on the aggregate method

For the fixed rule of mid_lead/lead.md, case a, use $X=\log K$ and the exact reference points $z_0=\log36.61$, $z_1=\log42.46$. Regime zero is recession. The prediction is $f_i(x)=x+d_i(z_i-x)$, $d=(.035,.037)$.

**Result.** There exists a stationary allocation meeting the restrictions listed in mid_audit/fitted.md with log RMSE strictly below **3.879 ppm**. It also satisfies the household-group loss bounds *after* they have been reduced to aggregate harmonic inequalities in the fitted-rule proof. The full household Euler restrictions fail. Thus this example gives no upper bound on the forecast error of an actual equilibrium.

In particular, for the relaxation consisting of these aggregate constraints, the occupation of states through time, and the accounting and shape restrictions checked below, the best possible uniform log RMSE floor lies between 3.480 and 3.879 ppm. The lower endpoint uses now_lead/floor.md. Its proof after the loss matrix is established needs only the aggregate inequality, the stock box, and the regime process. The stronger deductions in the present example imply that inequality. This comparison limits how much one can gain from more elaborate history weights while retaining only those restrictions. It leaves open how much more information individual optimality could provide.

## 1. Stationary capital

Use $I=[3.598,3.752]$ and the same two-sided stationary regime process as mid_audit. Augment the current regime by the length of its run including today, capped at six. For length $m$ and regime $i$, index the state by $r=2(m-1)+i$. The child index $r_j$ is $j$ on a switch and $2\min(m,5)+j$ on a stay. The index only describes the constructed allocation. The forecast does not use the duration.

Row $r$ of witness.txt gives $u_r$ in units $10^{-9}$ at points $3.598+.002k$, $0\le k\le77$. Interpolate linearly. Use
$$
 X_{t+1}=f_{i_t}(X_t)+u_{r_t}(X_t)+b_t.
$$
Use the rare-run indicator $v_t$ of mid_audit/fitted.md and $b_t=(86\cdot10^{-6}/M)\sum_{j=0}^{M-1}v_{t-j}$, with $M=131072$. The same union bound gives $\Pr(v_t=1)<10^{-18}$. Hence $0\le b_t\le86\cdot10^{-6}$, $E b_t\le86\cdot10^{-24}$ and $|b_{t+1}-b_t|\le7\cdot10^{-10}=\delta$. The interval and slope checks give $-40\le10^6 u_r\le60$, $|u_r'|\le.004$, and all maps preserve $I$ and have slopes between .959 and .969. Composition from the infinite past gives a stationary solution adapted to the shocks.

The two-successor property in mid_audit continues to hold despite the duration dependence. Put $J_0=[3.64,3.70]$, $J_1=[3.65,3.71]$. For each constant $b=0,86\cdot10^{-6}$, the program checks that applying runs of regime $i$ of lengths 1 through 60 to $J_{1-i}$, starting with duration one, produces intervals covering $J_i$. This uses the upper enclosure for each left endpoint and lower for each right endpoint. By backward selection each target in $J_i$ therefore has arbitrarily long alternating sequences of complete runs ending in regime $i$, each with some initial stock leading to the target. The first run can be required to start after the opposite regime.

For a selected word of length $L$ ending at date $-1$, end a block of $n$ recessions at date $-L-M$ with $n\ge400$ and $2n\ge L+M$. Precede this block by G, B, and then one or two G shocks to select parity. At the first prescribed G require no earlier qualifying endpoint, an event of positive probability by the union bound and positive transition probabilities. No such earlier endpoint can qualify later. Fill the gap before the word with B, changing the last gap shock if necessary so the word starts with a switch. At all dates from $-L-M+1$ through zero the earliest qualifying endpoint is in the selected block. Thus $b_t$ is the selected constant throughout the word and at zero. Every finite word has positive conditional probability. Contraction limits the difference from the target to $.154(.969)^L$. At zero prescribe a switch to $1-i$, so the current duration is one under either perturbation. In the support the same input and regime therefore permit two successor logs separated by 86 ppm.

## 2. Harmonic inequality on the full continuum

Use $S_j(y)=A_j e^{-.64y}$ with $A_0=.99$, $A_1=1.01(16/15)^{.64}$, $R_j(y)=.99(.975+.36 S_j(y))$ and $U_r(x,b)=d_i(z_i-x)+u_r(x)+b$. Write $y=x+U_r(x,b)$. Take the deductions
$$
 L=10^{-9}\begin{pmatrix}61643&20461\\71877&21275\end{pmatrix}.
$$
For $j=0,1$ let
$$
 c_j=.975+S_j(y)-e^{U_{r_j}(y,b+\delta)}-L_{ij}e^{-y},\qquad T_j=c_j/R_j(y).
$$

These child consumptions per unit of successor stock, net of the deductions, are conservative because $b_{t+1}\le b_t+\delta$. It suffices to prove
$$
 H(x,b)=1-(.975+S_i(x))e^{-U_r(x,b)}+G(T_0,T_1)>0,
 \qquad G(T)=\left(\sum_j Q_{ij}/T_j\right)^{-1}.
$$
All subsequent scalar bounds are checked in exact.py. The stock interval gives $.0895<S_j<.106$, $.997<R_j<1.004$, $.994<e^U<1.006$, $.057<c_j<.087$, $0<T_j<.088$. At a common child log stock the output ratio difference is between .0055 and .0064 and the log growth difference is between .0050 and .0057. Therefore $|c_1-c_0|<.0015$ and $\max T_j/\min T_j<1.04$. Since the $Q$-weighted mean of $G/T_j$ is one and their range is at most .04,
$$
 \sum_j G_j\le1+.04^2/4,\qquad G_j=\partial_{T_j}G=Q_{ij}(G/T_j)^2.
$$

Where differentiable, with primes in $y$ at fixed perturbation,
$$
 T_j'=\frac{-.64 S_j-e^{U_{r_j}} U_{r_j}'+L_{ij}e^{-y}-R_j'T_j}{R_j}.
$$
Using $-.041\le U_{r_j}'\le-.031$ and $|R_j'|<.025$ gives $-.039<T_j'<0$. The same derivative with respect to $b$, allowing $y$ to move, is $T_j'-e^{U_{r_j}}/R_j$. Consequently
$$
 H_b\ge( .975+.0895)/1.006-(1+.04^2/4)(.039+1.006/.997)>.008.
$$
Continuity extends monotonicity across knots.

At $b=0$ split $I$ into pieces of length at most .0005, cutting at all parent knots and preimages of child knots. On a smooth piece,
$$
 T_j''=(c_j''-2R_j'T_j'-R_j''T_j)/R_j\le
 (.64^2(.106)+2(.025)(.039))/.997<.046.
$$
The current resource term in $H$ has nonpositive second derivative, being a negative sum of exponentials of affine functions. The weighted harmonic mean is increasing and concave since it is the infimum of $\sum Q_{ij}t_j^2 T_j$ subject to $\sum Q_{ij}t_j=1$, by Cauchy with equality. Thus $H_{xx}\le(1+.04^2/4)(.046)<.06$, using the affine successor slope below one. The minimum lower enclosure at all endpoints is $285358/10^{14}$. Subtracting $.06(.0005)^2/8$ for interpolation still leaves a strictly positive margin. To enumerate preimages on each original .002 cell, the successor rises by less than .002. The verifier checks the neighboring grid knots around its left endpoint, inverts the positive slope with interval division and retains every possible intersection.

The remaining checks use the argument and population construction in mid_audit/fitted.md. On each .0001 log-stock cell take the range over all six durations in each regime and the full range of the perturbation. This verifies the old and transferred saving floors, the cell ceilings, the wage and price bounds and the consumption slope restrictions used there. Hence that construction supplies a stationary population with exact budgets, conditional employment flows and market clearing. Its failure of the Euler test on $0<s<.01$ in expansions persists by the same strict margin above .10.


## 3. Mean squared error

Use a piecewise linear function $V_r$ on a grid of spacing $1/25000$ in $I$. Write $y_0=f_i(x)+u_r(x)$ and $W_r=\sum_jQ_{ij}V_{r_j}$. The integer calculation in bound.py proves
$$
 (10^6u_r(x))^2+W_r(y_0)-V_r(x)\le15.0413.
$$
Here are details of the finite test. Potential values and squared costs use units $10^{-4}$ squared ppm. The offset at each grid point is an exact integer in units of $10^{-12}$ log, since each original segment has 50 subintervals. Thus the square in the cost units is rounded up by dividing the squared integer by $10^8$. At these nodes use successor indices rounded on a scale $U=100000$ units per grid step. Using the midpoint of the bracket on $z_i$ changes the successor by less than one such unit, verified directly. Truncating the nonintegral part to an integer costs less than one further unit. Interpolate the rounded indices linearly over each cell, so the two-unit error bound holds throughout.

Consecutive rounded indices increase by less than one grid step. The cost on the current cell is convex, so its chord is an upper bound. If the rounded successor crosses a knot $k$, add
$$
 (2W_r[k]-W_r[k-1]-W_r[k+1])_+/4
$$
to the bound at both ends, in the same units. Indeed the excess of the broken line over its chord at the knot is the positive slope drop times $ab/(a+b)$ where $a,b$ are the two lengths in grid steps. This factor is at most $1/4$. Each endpoint uses the larger neighboring allowance. In the code the array $w$ is eight times the integer potential mixture, so the allowance uses denominator 32.

Starting from zero, repeat the rounded-up node calculation of cost plus expected continuation plus allowances 350 times, each time subtracting the first node value from all entries. This produces a candidate only. Independently apply the same calculation to the final table and take the maximum excess over its entries. Add the ceiling of twice the largest neighboring difference divided by $U$ for successor rounding. The resulting upper excess is 150413 integer units. Every input table is checked bounded by $10^{11}$ in magnitude, so weighted interpolation products and sums, including the factor eight, stay below $10^{17}$. The absolute offset integers are at most $8\cdot10^7$ before squaring. The NumPy operations on these arrays use signed 64-bit integers. Exact fractions and Python integers are used for the reference brackets.

The largest neighboring potential difference is at most 625000 units. The extra expected continuation from the perturbation is therefore at most $25000(625000)10^{-4}E b_t$ in squared ppm. The additional squared cost has expectation at most $(2\cdot60\cdot86+86^2)10^{-18}$. Their sum is below $10^{-7}$ squared ppm. The potential increment cancels under stationarity, proving
$$
 \operatorname{RMSE}_{\mathrm{ppm}}\le\sqrt{15.0413+10^{-7}}<3.879.
$$
The constructed process is a measurable function of the stationary ergodic shock sequence, so the same bound holds for limiting sample RMSE.

## Replay and scope

Run python3 exact.py from this folder with NumPy and ks_path as a sibling. Compare to checked.txt. The witness offsets were selected by numerical linear programming. The acceptance checks use directed integer arithmetic and fractions, including a 25th-power check for the productivity bracket and a degree-40 exponential sum with tail bound $5^{41}(42/37)/41!<10^{-14}$. No simulated frequencies are used in the proof. The allocation is a witness for the aggregate restrictions, and cannot serve as an equilibrium counterexample.

