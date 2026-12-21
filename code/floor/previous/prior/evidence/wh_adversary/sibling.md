# Matching both branches of every household distribution

**An obstruction to using only the population average of household Euler equations.** There is a stationary allocation with the calibrated transition laws, exact employment flows, household budget identities, nonnegative saving, market clearing, and increasing concave consumption in cash. Its two successors at each history inherit exactly the same assets household by household. It obeys at every history
$$
 \int c_e(Ra+ey)\,d\mu(a,e)=\int
 \left[\sum_{j,f}Q_{ij}T^{ij}_{ef}\,
 \frac{\rho_j}{c'_{jf}(R'_j s_e(a)+fy'_j)}\right]^{-1}d\mu(a,e).
$$
Here the harmonic mean is taken **inside** the population integral, $s_e$ denotes actual savings and $\rho_j=.99R'_j$. Nonetheless log RMSE is at most $4.7\cdot10^{-14}$ for slopes .966 and .963 and expansion fixed log stock 3.768. **This allocation fails individual Euler equality. It is not a Krusell–Smith equilibrium.** The result explains why matching sibling distributions and retaining even this exact average can be insufficient.

The same household construction works with $\epsilon_t$ identically zero, giving an exact log-affine aggregate law under the retained restrictions. The rare perturbation is useful because it preserves a positive stationary error event for every continuous pair despite the small RMSE.

## Public process and scalar enclosures

Use the exogenous chain, prices, $Q,T$ and regime order $B,G$ in ks_path/pool/pool.md. Unemployment fractions $m_i$ are .10 and .04. Use the rare perturbation $e_t$ of ix_limits/limits.md unchanged, writing it as $\epsilon_t$ to distinguish it from employment. Put
$$
 X'=X+d_i(z-X)-p_i+\epsilon_t,\qquad
 z=3.768,\quad d=(.034,.037),\quad p=(.005058,0).
$$
Both $\epsilon_t$ and $\epsilon_{t+1}$ are known given shocks through $t$. The bounds are $|\epsilon_t|\le r=.000047$ and $|\epsilon_{t+1}-\epsilon_t|\le .00000074$. Use the stationary solution from past shocks, with the invariant interval from $z-(p_B+r)/d_B$ to $z+r/d_G$. The arguments of ix_limits apply with diameter bound .153, contraction .966, expansion deficit .037 and otherwise unchanged constants, verified again in check.py. In particular the RMSE comes from $\|\epsilon_t\|_2\le r\,10^{-9}$. Every continuous rule still has essential supremum error at least 47 ppm.

Write $K=\exp X$, $C=F_i(K)-\exp X'$, $A=C-.04F_i(K)$ and $R,y$ for gross return and employed income. Write $C'_j$ for each branch's consumption. The verifier gives
$$
 37.2\le K\le43.4,\quad 1.00625\le R\le1.013,\quad 2.58\le y\le2.74,
$$
$$
 (.00079,.00061)_i<\sum_j Q_{ij}C'_j/\rho_j-C<.0039.
$$
For the lower bound it actually uses the smaller harmonic mean of $(C'_j-.000100)/\rho_j$. See the final section for details.

## Cash choices and the distribution

At a date take any distribution $\mu$ on $[0,110]\times\{0,1\}$ with employment masses as prescribed, mean assets $K$, employed assets stochastically dominating unemployed assets, and the small-asset probability bounds below. Write $x=Ra+ey$, $\phi(x)=\min(x/y,1)$ and $T=\int\phi(x)d\mu$. This scalar is distinct from the transition matrices. We have $.9998\le T\le1$, since only unemployed assets below 2.75 can lower it and at most .002 of the unemployed are there. For a parameter $v\in[0,.55]$ set
$$
 B_0=(A-(1-m_i)v)/T,\quad B_1=B_0+v,\qquad
 c_e(x)=.04x+B_e\phi(x),\quad s_e(a)=x-c_e(x).
$$
The verifier gives $1.10\le A/T\le1.16$. Thus $.55\le B_0\le1.16$ and $B_0\le B_1\le1.16+.055$. Consumption is increasing and concave with slopes between .04 and .52. The integral of $c$ equals $C$ exactly since all employed households have $\phi=1$. Mean savings therefore equal next capital. At the same wealth employed consumption is higher by at least $.04y$ and saving by at least $.96y-1.215>1.26$. Savings satisfy
$$
 .966a+2.42e-1.16\le s_e(a)\le .96(1.013a+2.74)<110.
$$
Use these very same savings in both branches, drawing next employment with the prescribed probabilities separately for each current type and wealth. Both branch distributions maintain stochastic order. Indeed the parent savings distributions are ordered by monotonicity and the saving gap. The proportions of unemployed parents conditional on next unemployment and next employment are respectively
$$
 (3/5,2/45),\ (5/8,5/64),\ (3/10,1/90),\ (1/3,1/36)
$$
in transition order $BB,BG,GB,GG$, by Bayes' rule. The first proportion exceeds the second.

**Small-asset probabilities.** For $h=1,\ldots,700$ bound $P(a<h/20\mid e)$ by $V_{ie}(h)$, extending by zero below index one and by one above 700. Set
$$
 I_e(h)=\left\lceil(1000h-48400e+23200)/966\right\rceil .
$$
The savings lower bound implies $P(s_e<h/20\mid e)\le V_{ie}(I_e(h))$. For every transition $ij$ and next type $f$ let $b$ be the corresponding proportion above. Require
$$
 V_{jf}(h)\ge b V_{i0}(I_0(h))+(1-b)V_{i1}(I_1(h)).
$$
These inequalities preserve the bounds at both successors. The verifier starts with zero interior entries, takes the maximum over predecessor regimes for each entry, rounds up to units $10^{-13}$, and repeats to stabilization. It checks these inequalities directly, monotonicity, and $V_{i0}(55)\le.002$. All array arithmetic uses signed 64-bit integers with weighted numerators bounded by $90\cdot10^{13}+90$. A population with everyone at $K$ satisfies the bounds.

## Choosing both child policies

Given current $\mu,v$, both child distributions are now determined. At both child nodes use the same trial parameter $u\in[0,.55]$ in the cash formula, each with its own $T,A,m$. For a parent saving $s$ let $Z_{jf}=c'_{jf}(R'_j s+fy'_j)/\rho_j$. Write $H$ for the harmonic mean of these four numbers with the parent's conditional probabilities, extended by zero when any input is zero. The arithmetic mean averaged over all parents is $\sum_j Q_{ij}C'_j/\rho_j$, independently of $u$. We show the population mean of $H$ is above $C$ at zero and below $C$ at .55.

**Small loss at zero.** For $s\ge2.75$ the four inputs have the form
$$
 Z_{jf}=.04s/.99+t_j+f w_j,\quad
 t_j=A'_j/(T'_j\rho_j),\quad w_j=.04y'_j/\rho_j .
$$
The common next stock and common next perturbation give $t_j\ge1.10$, $w_j\le.111$, $|t_G-t_B|\le.022$, $|w_G-w_B|\le.001$. With $p_j=T^{ij}_{e0}$ the conditional variance is bounded by
$$
 V^*_{ie}=.111^2\sum_jQ_{ij}p_j(1-p_j)
       +Q_{iB}Q_{iG}(.111|p_B-p_G|+.023)^2
$$
by conditioning on regime. The arithmetic minus harmonic difference is at most variance divided by the minimum input. Indeed $E[(Z-h)^2/Z]$ is minimized at $h=H$ with minimum $EZ-H$ and can be evaluated instead at $h=EZ$. The loss is therefore bounded by $V^*_{ie}/(1.10+.04s)$. Below 2.75 even the largest input is at most 1.40.

For each parent type put mass $V_{ie}(I_e(h))-V_{ie}(I_e(h-1))$ at $(h-1)/20$ for $h=1,\ldots,700$, **taking the subtracted term zero for the first bin**. Put the remainder at 35. This law is stochastically below the true savings law, since each accumulated mass bounds the probability strictly below the next bin edge. Integrating the decreasing loss bound and weighting by employment fractions gives upper bounds .000738272 and .000535395 respectively. These are below the two arithmetic margins.

**Large loss at .55.** For each $j$ the employment spread $Z_{j1}-Z_{j0}$ is at least $(.04y'_j+.55)/\rho_j>.65$, even at zero saving. Both inputs are bounded above by $1.34+.041s$. For a two-point distribution with unemployment probability $p_j$ its arithmetic minus harmonic gap equals $p_j(1-p_j)$ times the squared spread divided by $p_j Z_{j1}+(1-p_j)Z_{j0}$. Mixing the conditional harmonic means harmonically rather than arithmetically can only increase the total loss.

For each transition let $b_e=p_j(1-p_j)$. We have $b_0>b_1$ and population mean $\bar b>.033$. By the ordered saving distributions $E[b_es]\le\bar b E[s]$. Jensen's inequality under weights proportional to $b_e$ now gives a loss at least
$$
 \frac{.033(.65)^2}{1.34+.041(43.4)}>.0039.
$$
This proves the second endpoint sign.

For fixed savings the child consumption inputs are affine in $u$. The population average harmonic mean is continuous and concave, by the harmonic mean's concavity. The two strict endpoint signs therefore give a unique root of $\int H=C$. Use this root for both child policies. It varies continuously with the current distribution in the weak topology and with all scalar inputs, since the integrands are continuous on compact domains, $T$ stays positive and the root is unique. Selection requires no knowledge of which child will occur.

## Stationarity and the missing restriction

Begin at date zero with the stationary exogenous path and its stationary capital process. Give everyone wealth $K_0$, split employment as required and use $v_0=0$. Propagate using the deterministic rule above. To get a stationary law, keep the entire doubly infinite path of $(i_t,X_t,\epsilon_t,\mu_t,v_t)$, filling negative dates for the last two coordinates by the same initialization. Average its shifted laws with origins at dates $0,\ldots,n-1$. The path space is compact metrizable, using weak convergence for probability measures on the compact household state space. A subsequence converges weakly and its limit is shift invariant by telescoping against bounded continuous tests. The marginal path law of $(i,X,\epsilon)$ stays exactly unchanged.

The admissibility conditions are closed. In particular each strict-interval probability is lower semicontinuous, so imposing an upper bound is closed. Stochastic order is closed by testing against continuous increasing functions. All updates and root equations pass to the limit, as each holds on a closed set using only finitely many coordinates including $\epsilon_{t+1}$, with the proportion of dates straddling initialization tending to zero. The next regime's conditional probabilities remain $Q$ given the whole public past. Test the centered next-regime indicators against bounded continuous functions of any finite past segment and pass these zero expectations to the limit. Such tests determine the conditional law. Since $\epsilon_{t+1}$ is determined by past and current regimes under the unchanged exogenous law, the only new shock after observing the current state is the next regime. This construction allows a stationary initial distribution of household states. It does not require uniqueness of the stationary solution given past regimes alone.

**Why individual Euler fails.** At any date there is positive mass of unemployed households with arbitrarily small positive assets. Indeed repeated unemployment decreases assets by a factor below .973 per decision and every finite employment word has positive conditional mass. Zero assets have no atom since saving vanishes only at zero cash, requiring uninterrupted unemployment into the infinite past, whose mass is zero. For current unemployed assets sufficiently close to zero, both current consumption and saving are strictly positive multiples of $a$. Child unemployed consumption is also a multiple of $a$, while employed consumption is affine in $a$ with a strictly positive intercept. In the reciprocal individual Euler equation, multiply both sides by $a$. The current side is constant but the conditional future side is strictly increasing in this small region. Equality is possible at only one positive point there, so a positive mass of households violates the individual equation.

## Exact reproduction

Run `python3 wh_adversary/check.py` with NumPy and sibling ks_path. For the aggregate inequalities the interval engine follows ix_adversary/obstruction.md with the new constants, stock log range $[3.6177,3.7694]$ and cells of width .0004. To upper-bound the arithmetic margin, replace the next perturbation by $\epsilon_t-.00000074$ and use $\sum Q_{ij}c_j/R_j$ instead of the harmonic term of that note, omitting its .000100 deduction. The derivative with respect to the next log stock of each quotient is $(c'_j-c_jR'_j/R_j)/R_j$ in that note's notation, with the extra direct derivative $-f_j/R_j$ for the perturbation. The same enclosure of cell displacements therefore applies. The program also verifies the polynomial bounds and forecast.csv inequalities, then the distribution, loss and shock checks above. All acceptance comparisons use integers or exact fractions.
