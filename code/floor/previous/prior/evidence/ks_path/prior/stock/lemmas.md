# Three slope-free estimates

Use the model in *When capital forecasts reverse order*, denoted by R below. The stationary stock range $[36.23,120]$ follows from the dynamics appendix of the preceding report. Write $p_i(k)=.95475F_i(k)-u_i$, $u=(.9375,.9485)$, for the certified capital floors. These arguments use the full infinite-horizon economy. The finite recursions bound its policies. Only the last estimate requires exact forecasts. The first two hold more generally under the stated stock and transition bounds.

## Future labor income

At every node with capital $k$ the expected discounted sum $H_i$ of future per-capita wages in R, equation (5), satisfies

$$H_i\ge U_i(\min(k,45)).$$

For $x=k-36.23$ and $i=0,1$ in bad, good order, set
$$
 U_i(k)=230.287+1.855i+(3.5527-.0037i)x
 -(.02679-.00008i)x^2+(.000266-.000001i)x^3.
$$

In particular $H_B\ge230.287$ and $H_G\ge232.142$, even if a discounted sum diverges. These estimates do not require the support to be an interval.

**Proof.** The functions $p_i$ map $[36.23,45]$ into itself by monotonicity and the endpoint tests of lower.py. For each future regime word starting from $k$, form a comparison stock path starting at $\min(k,45)$ and advancing by $p_i$. It never exceeds the actual path by induction. Both payroll $W_i=.64Y_i$ and inverse gross return increase with capital. Hence every discounted future payroll term dominates its comparison term.

On this smaller interval $U_i$ is positive, increasing and below 270. The residual to be verified there is
$$
 \Delta_i(k)=\sum_jQ_{ij}
 \frac{W_j(p_i(k))+U_j(p_i(k))}{R_j(p_i(k))}-U_i(k)>0.
$$
The program lower.py verifies the residual at each hundredth by exact rational comparisons with 25th powers. It rounds down $p_i$ and payroll, rounds the denominator up and evaluates the polynomial exactly at the lower stock. Minimum nodal margins are at least .00023858 and .00026390 respectively.

For completeness $Y<4.3$, $0<Y'<.05$, $|Y''|<.001$, $R>1.005$, $|R'|<.001$, $|R''|<.00004$ by the power rule. Therefore $0<p_i'<1$ and $|p_i''|<.001$. Further $0<U_i'<4$, $|U_i''|<.1$. The first and second derivatives of $1/R$ have magnitudes below .001 and .000042 by the reciprocal rule. The quotient in the sum, viewed as a function of its input before composition with $p_i$, has first derivative below $4.05+275(.001)<5$ in magnitude and second derivative below $.101+2(4.05)(.001)+275(.000042)<.13$. Thus $|\Delta_i''|<1$ by the chain rule. Linear interpolation loses at most $.01^2/8$, preserving strict positivity.

Iterating this inequality on the comparison tree leaves a terminal term at most $270/(1.005)^n$ at depth $n$. Letting $n$ increase and using the path comparison proves the claim.

## A bound at the largest asset

This refines the ratio argument in the companion near.md to smaller assets. Suppose current productivity is bad, $36.23\le k\le37.398$, $A\ge80$ and the employed saving policy satisfies $s_E(A)\le A$. Then
$$s_U(A)\le A-2.20.$$
The stronger bound in near.md already applies for $A\ge200$. We cover $80\le A\le200$.

Use $d_i(a)=(c_E(Ra+y)/c_U(Ra)-1)_+$ and the bounds $d_i(a)\le1100/a$, $K'\le K+3$ from Sections 1–3 of near.md. Write $P_{ij}$ and $\Pi_{ij}$ for unemployment chances from joblessness and employment given the aggregate transition. Keep the denominator in that proof's Euler ratio estimate. With $h=y/(Ra)$ the result is
$$
 1+d_i(a)\le (1+h)\max_j
 \frac{1+P_{ij}d'_j(s_U(a))}{1+\Pi_{ij}d'_j(s_U(a))}.
$$
Each fraction increases in its nonnegative argument since $P_{ij}\ge\Pi_{ij}$.

Put $k_t=\min(37.4+3t,120)$ and use lower return $r_t=.975+.3564 k_t^{-.64}$ and upper wage $w_t=.704 k_t^{.36}$. The good wage coefficient is smaller by comparison of 25th powers. For $n\ge2$ write $B_{t,n}=(w_{t+1}+B_{t+1,n-1})/r_{t+1}$, with $B_{t,1}=0$. The finite budget inequality R (4) bounds next saving from current unemployment below by
$$
 s_U(a)\ge(1-\kappa_n)r_t a-\kappa_n B_{t,n},
 \qquad \kappa_n=.01/(1-.99^n).
$$
On each asset interval $[l,l+10]$, take $a_0=l$ and recursively set $a_{t+1}$ to the largest of these lower bounds evaluated at $a_t$ with $n=20,25,\ldots,95$. This gives positive lower assets along the successive unemployment comparisons, with $a_{13}>6$ in the first interval and higher in the rest.

Initialize $D_{13,j}=1100/a_{13}$. Propagate the ratio inequality backwards with $h=w_t/(r_ta_t)$ and $D_{t+1,j}$ in place of successor ratios. File gap3t.py rounds the price factors, asset bounds, payroll sums and ratios outward in units of $10^{-8}$. Every interval satisfies
$$
 D_{0,B}(.011(l+10)+2.20)<.36
$$
with margin above .039. If $s_U(A)>A-2.20$, then $c_U(RA)<.011A+2.20$ since $R<1.011$. But the employed saving bound and $y>2.56$ give $c_E(RA+y)-c_U(RA)>.36$, contradicting the checked inequality.

## Good fixed stocks

Suppose a stationary law admits a continuous exact pair on its stock support and $f_G(g)=g$ at a support stock. Then $42.2<g<43.25$. There is no slope condition. There need not be an interval of stocks, though interval support guarantees a fixed point. The conclusion concerns a fixed stock. A nonmonotone rule could send another stock higher.

The lower limit follows from $p_G(k)>k$ throughout $[36.23,42.2]$. For $g\ge43.25$, the discounted good return is below one. A full-mean lift in the public-state support exists by the constant backward good word as in critical.md. Its future good path has constant stock $g$. The drift inequality R p. 4 therefore gives an upper bound on $g$ once the household saving envelopes are certified. Equivalently one may iterate good shocks from histories arbitrarily close to $g$ for any fixed number of steps. Taking the initial states close enough separately for each finite run replaces the use of nonexpansion on R p. 5.

The crucial change to R p. 7 is an extra, separate stock index for a good fixed point in each tested band $[l,h]$. At ordinary indices representing stock lower bounds $k$, use the floor $\max(36.23,p_i(k))$ rounded down to the nearest ordinary index. At the extra index today's stock equals the actual fixed point $g\in[l,h]$. After a good-regime saving decision, next stock again equals $g$, regardless of next productivity. The next index is the same extra index. If the current regime instead is bad, use $p_B(l)$ rounded down to an ordinary index and thereafter only ordinary indices. The extra index thus uses price bounds at $l$ while retaining the self-transition only when it is logically forced. This induction uses no claim about good transitions from any stock other than $g$.

The program high/bands.py appends those extra indices to the ordinary ones. It uses the R p. 4 cash induction for 1,150 iterations. File high/savings.py evaluates the good fixed-stock cash bounds at assets spaced $1/8$ from 0 to 200, using return at the lower endpoint and wage at the upper endpoint. These inputs bound saving from above by monotonicity of saving in cash. The program high/verify.py checks the quadratic potentials $V_e(a)=B a^2+l_e a+w e$ with nonnegative coefficients from coefs.txt in millionths. The coefficients were selected numerically, and the comparisons use integer or rational arithmetic.

At each knot calculate $a+\sum_j T^{GG}_{ej}V_j(s_e(a))-V_e(a)$ using the saving upper bound. Increasing convex forward potentials composed with increasing convex saving lie below the chords through their endpoints. Subtracting today's potential costs at most $B/256$ on each interval. Beyond 200 use $s_e(a)\le a+s_e(200)-200$ by the cash slope and discounted return. For an upper offset $\delta_e$ the resulting affine drift has slope $1+2B\delta_e+\sum_jT^{GG}_{ej}l_j-l_e$, verified nonpositive. Thus the all-asset bound is rigorous. Each row in high/checked.txt reports its rounded-up bound in units of .0001. Each is strictly below its band's lower stock. Telescoping as in R p. 4 contradicts a constant good run in every band.

For $43.25\le g\le43.5$, the directory refined uses the same proof with 1,100 updates, ordinary floors $36.23+.004i$ for $0\le i<1820$ and fixed-stock cells of width $.01$. It is safe to round a larger successor down to the last ordinary floor. The extra indices 11 through 35 cover the stated interval, with lower endpoints $43.15+.01(n-1)$ in row $n$. The first ten extra indices have no effect on the tested rows and are excluded from the proof. The first upper bound is 43.2258 against the floor 43.25. All 25 rows pass.

Run python3 lower.py and python3 gap3t.py, then sh high/run.sh and sh refined/run.sh. Each shell script requires Python with NumPy and a C++17 compiler supporting OpenMP, signed 128-bit integers and the undefined-behavior sanitizer.
