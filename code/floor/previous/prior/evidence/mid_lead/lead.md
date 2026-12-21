# A household test for two fixed rules

Assume the stationary equilibrium conditions of the enclosed quarterly zero-benefit log benchmark. Use its stock interval, prices, consumption shape and employment transition probabilities. The indices $i,j=0,1$ denote recession and expansion, $e=0,1$ unemployment and employment. Policies may depend on the full public history.

## 1. Conditioning on jobs and wealth rank

The household Euler equation expresses current consumption as the harmonic mean of child consumptions divided by $\rho_j=.99R_j$. Saving is positive at positive cash since next unemployment has positive probability. Multiply the reciprocal equation by saving times a group indicator and integrate. The right side is discounted return times inherited assets divided by child consumption, integrated over that parent group and averaged over children. This is integrable since $c\ge.01 R_i a$ and $s\le99c$. The separate diagnostic in mid_audit uses this equality directly.

For the floor apply the harmonic equation to each household before aggregation. Fix the next regime $j$, common inherited stock $q$ and a parent job $e$. Write $p=p_e^{ij}$, $v_e=p(1-p)$, $t_e=2p-1$. At the parent's saving the two child consumptions have arithmetic mean $Z$ under these probabilities and spread $D$ (employed less unemployed). By wh_paired/sharper.md, $D\ge d$ where $d$ is the certified lower spread at the left stock endpoint. Their arithmetic minus harmonic mean equals
$$
 v_e D^2/(Z+t_e D)\ge v_e d^2/(Z+t_e d).
$$
This follows by differentiating in $D$ at fixed $Z$, with positive denominator. Apply Jensen within each group to the right side.

Define $\sigma_{ie}=.99P/(1+.99P)$ with $P=\sum_j Q_{ij}p_e^{ij}$. At saving $s$ a jobless child consumes at most $R_j s$. Keeping only those outcomes in reciprocal Euler gives $c\le s/(.99P)$. Saving is convex through the origin as a function of cash. Hence its slope everywhere is at least $\sigma_{ie}$, and so is its slope in inherited assets, since $R_i>1$. Consequently $Z$ rises by at least $.01\sigma_{ie}$ per unit of inherited assets.

Split each $e$ by previous job $h$ and then split each pair at the median of inherited assets, dividing ties proportionally. Let $k,l$ denote the public regimes one and two dates ago. Write $f=\Pr(h=0\mid e,k,i)$ and $a_h$ for the probability of unemployment two dates ago given $h,l,k$. The function pi in groups.py uses Bayes' rule and the benchmark employment shares. The additional job conditioning leaves each earlier type's asset distribution unchanged because flows are exact conditional on type.

By ix_households/households.md the ordered coupling of previous savings separates the two job groups by at least .17. Thus their conditional means of $Z$ differ by at least $b=.0017\sigma_{ie}$. Repeating one step earlier within job $h$ gives a difference of at least $b\sigma_{kh}$ between the means by job two dates ago. For any median $m$ of $Z$, the difference between means in the two rank halves is $2E|Z-m|$. By conditioning on that earlier job and using the triangle inequality this is at least $2\min(a_h,1-a_h)b\sigma_{kh}$. The law of total variance now bounds the variance of the four group means within $e$ below by
$$
 b^2\left[f(1-f)+\sum_h\Pr(h\mid e)\sigma_{kh}^2\min(a_h,1-a_h)^2\right].
$$
Minimize over $k,l$. Every group mean plus $t_e d$ is at most $M_e=1+8/(\Pr(e)\min_k\min(f,1-f))$ because total child consumption is below 4 and $d<1$. Since $(1/x)''\ge2/M_e^3$ on this interval, add this variance bound divided by $M_e^3$ to the inverse of the overall denominator within $e$. This is the strictly positive bonus in groups.py.

The remaining job means satisfy $Z_1-Z_0\ge g=.0017+(p_0^{ij}-p_1^{ij})d$ by the same ordered coupling. Increase both by a common amount to make the weighted average equal the old polynomial consumption upper bound $C$ at the cell's right endpoint. This lowers the loss estimate. Write $m_i$ for unemployment share. At difference $g$ the denominators are $x=C-(1-m_i)g+t_0d$, $y=C+m_i g+t_1d$. The test $v_0y^2>v_1x^2$ makes the derivative of the weighted inverse sum with respect to the difference positive there. Convexity gives its minimum at $g$. Multiplying each corrected inverse by population share times $v_ed^2$ and summing gives, by 1,467 cells per transition, these child-unit bounds
$$
 L=10^{-12}\begin{pmatrix}57225986&19073033\\66715979&19830539\end{pmatrix}.
$$
The additional variance term is tiny. The main improvement over pooling is retaining the two separate job denominators. This test uses consequences of individual Euler equations. It does not characterize all distributions satisfying them.

## 2. The inequality at actual capital

Set $X=\log K$, $f_i(x)=x+d_i(z-x)-\Delta 1_{i=0}$, $d=(.035,.037)$, $z=\log42.46$. Use spread $.035\log(42.46/36.61)$ in a.txt and $.00519$ in b.txt. Let $\epsilon=X'-f_i(X)$ and
$$
 N_i(x)=.975+A_i e^{-.64x},\quad u_i(x)=e^{f_i(x)-x},\quad w_i(x)=u_i(x)/\rho_i(e^x).
$$
Set $t_{ij}=1+.006(Q_{i1}-j)$ and $\theta_{ij}=Q_{ij}t_{ij}^2$. As $\sum_j Q_{ij}t_{ij}=1$, Cauchy bounds the harmonic mean over next regimes above by the sum with weights $\theta_{ij}$. Integrate over the groups above and divide by next capital. With
$$
 T_{ij}(y)=\frac{N_j(y)-u_j(y)-L_{ij}e^{-y}}{\rho_j(e^y)},\qquad
 A_i^*(x,y)=1-N_i(x)e^{x-y}+\sum_j\theta_{ij} T_{ij}(y),
$$
use $e^{\epsilon'}\ge1+\epsilon'$ in child consumption to get
$$
 0\le A_i^*(X,X')-E_t[t_{ij}^2 w_j(X')\epsilon'].
$$
Here $X'$ is known before the regime move. Put $r_i(x)=-A_i^*(x,f_i(x))$ and $a_i(x)=\partial_y A_i^*(x,f_i(x))$.

The interval test on $[3.58,3.94]$ proves $\partial_{yy}A_i^*<0$, $r_i''>0$, $1.046\le a_i\le1.052$, $.994\le w_i\le1.004$. In particular, differentiating $\rho T=n$ gives $T'=(n'-\rho'T)/\rho$, $T''=(n''-2\rho'T'-\rho''T)/\rho$. The check bounds the negative first term of $\partial_{yy}A_i^*$ by $-.975e^{-.36}$, valid independently of $x,y$. On the line $y=f_i(x)$ it uses the chain rule with factors $1-d_i$ and $(1-d_i)^2$. It uses 360 closed intervals, rational interval arithmetic with scale $10^{16}$, and a degree 40 exponential sum with remainder at most $5^{41}(42/37)/41!$. The two tangents therefore give, for any auxiliary $Y$ in the interval,
$$
 r_i(Y)+r_i'(Y)(X-Y)\le a_i(X)\epsilon-E_t[t_{ij}^2w_j(X')\epsilon'].
$$

## 3. Tracking common shocks

Use an auxiliary finite chain $S$ consisting of regime, run length capped at 9, and an index $k=0,\ldots,4000$. Set $Y=z-k\Delta/(4000d_0)$. Take the actual next regime. Increase duration by one up to 9 on a stay and reset it to one on a switch. Randomly round
$$
 \frac{(965-2i)k+35(1-i)4000}{1000}
$$
to either neighboring integer with probabilities preserving its mean. The additional coin is independent of the economy, conditional on the current state. This changes only the proof weights. The economy remains continuous. Let $P$ be the transition operator of this chain, $\delta=Y'-f_i(Y)$, $\xi=X-Y$. Then $\xi'=(1-d_i)\xi+\epsilon-\delta$.

For each auxiliary state take the four integers of the corresponding row in a.txt or b.txt divided by $10^3,10^6,10^6,10^{12}$ respectively. Call these $\lambda,U,V,\eta$. The rows are ordered by duration, then regime, then index, starting with duration one. The checker requires $\lambda\ge0$. The role of $\eta$ is to cancel most of the term involving $X-Y$. Put
$$
 D=\eta-(1-d_i)P\eta-\lambda r_i'(Y).
$$
Multiply the tangent inequality by $\lambda$ and average. The increment of $\eta\xi$ has zero limiting mean. Substituting the recursion for $\xi'$ shows that the mean of $\lambda r_i'(Y)\xi$ equals the mean of
$$
 (P\eta)\epsilon-E_t[\eta'\delta]-D\xi.
$$
The second term need not vanish because the new index and the rounding error are correlated. Also, shifting the next error in the original inequality back one date combines the coefficients of $\epsilon$. For an edge from state $s$ to state $v$ with regimes $i,j$, define
$$
 B(s,v)=a_j(X')\lambda(v)-t_{ij}^2w_j(X')\lambda(s)-(P\eta)(v).
$$
Use $\bar B$ equal to the larger absolute endpoint from the bounds on $a,w$ above. The checks over all states give
$$
 \begin{aligned}
 10^6[\lambda r_i(Y)-E_t(\eta'\delta)]+PU-U
     -360000\|D\|_\infty&\ge G,\\
 P_s[\bar B(s,\cdot)^2]+PV-V&\le C,\qquad\bar B\le F .
 \end{aligned}
$$
Here $P_s$ averages over the destinations given $s$. The factor 360000 uses $|\xi|\le.36$. Thus log RMSE in ppm is at least $G/\sqrt C$ by Cauchy and log MAE in ppm is at least $G/F$.

One may initialize the auxiliary chain at any index with the observed regime and duration one. In the time averages replace conditional expectations by realizations using the strong law for bounded martingale differences. All functions on the auxiliary chain are bounded and actual stocks are bounded. The single endpoint terms from shifting dates or telescoping vanish. These arguments work along every subsequence and prove the sample liminf statements. Removing the auxiliary coins preserves probability one for a statement concerning actual errors only. Stationarity and boundedness or Fatou's lemma applied to absolute and squared errors give the corresponding population statements. No ergodicity of wealth is assumed.

## 4. Exact check

The transition numerators in edges sum to 8000. The integer array P gives $P\eta$ scaled by $8\cdot10^{15}$. For edge remainder $t$ before rounding minus the chosen new index times 1000, $\delta=t\Delta/140000$. The noise sum uses the adverse endpoint of the spread interval. The endpoint coefficient is put on the same scale as P before squaring. Both drift tests are on scale $8\cdot10^9$ before the final division. The maximum residual $D$ is bounded using both endpoints of the derivative interval.

| File | Lower $G$ | Upper $C$ | RMSE floor, ppm | MAE floor, ppm |
|---|---:|---:|---:|---:|
| a.txt | $5843502528297/500000000000$ | $48210086769/4000000000$ | 3.366388 | .128410 |
| b.txt | $85315609619/7812500000$ | $90057362701/8000000000$ | 3.254796 | .124742 |

Run python3 groups.py then python3 proof.py. The tables were chosen with floating point arithmetic. Every acceptance test uses integer or rational bounds. The tables are witnesses for these inequalities, not sample paths.

