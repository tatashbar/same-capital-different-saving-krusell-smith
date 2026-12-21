# An exclusion allowing arbitrary downward jumps

Use the quarterly stationary zero-benefit log model and the stock bounds of ks_path/runs.md and ks_path/forecast. Denote the compact support of capital by $S$. No connectedness premise is needed. For each regime a positive measurable forecast may have downward jumps of any size. Require only the following comparisons on $S$ when $x<37.40$ and $x<y<45.30$:
$$
 f_i(y)\le\max\{f_i(x)+.966(y-x),\ f_i(x)(y/x)^{.966}\}.\tag{1}
$$
Thus any increase may satisfy either the level or log slope test, separately for each comparison. No comparisons between stocks both above 37.40 are needed. Above 45.30 the forecasts are unrestricted. For a stationary law it suffices to pass the tests for almost all independent pairs of current stocks in the same regime.

**Result.** A common $\epsilon>0$ exists such that every such pair in every stationary equilibrium has $E|\log K'-\log f_i(K)|\ge\epsilon$, hence log RMSE at least $\epsilon$. For rules satisfying (1) on the whole capital box the same bound holds for the almost sure liminf of best sample errors from every admissible start. No numerical value of $\epsilon$ is supplied. In fact, two independent draws of $(i,K,K')$ from any such stationary equilibrium have positive probability of having the same regime and violating (1) strictly with their realized successors in place of the forecasts. The violation can be required to exceed **.0004 units of capital**. Consequently for rules passing (1) there is a common positive probability of absolute log error exceeding **3.9 ppm**. The probability is not evaluated. The uniform positive mean and RMSE assertions still hold with .0004 added to the right side of (1).

## Testing the joint support

Suppose the probability of a violation exceeding .0004 in the realized comparisons were zero. Every pair of triples in the support of the joint law would obey (1) with .0004 added on the right and their own successors substituted. A strict violation would give an open set of violations of positive product probability. At exactly the same stock there may be several successors and we impose no comparison between them.

Let $m=\min S$. The wide test gives $36.23\le m<37.385$. Write $F_i$ for resources, $R_i=F'_i$ gross return, $\rho_i=.99R_i$, $N_i(k)=F_i(k)-k$. The unconditional floor $p_G(k)=.95475F_G(k)-.9485$ increases and $p_G(m)>m$. Thus choose a sequence of recession histories whose successors tend to $m$. By compactness of stock labels along a subsequence their stocks tend to $\ell=m+d$ with $d\ge0$ and the next two decisions conditional on B and G tend to successors $m+v_B,m+v_G$, respectively. All three triples belong to the joint support by stationarity and positivity of both transitions. Choose histories from the common full-measure set with all finite continuations valid.

At each parent the household Euler equality and arithmetic domination of the harmonic mean imply $C\le\sum_j Q_{Bj} C_j'/\rho_j(K')$ after integrating over exact population flows. Take limits and use $F_B(\ell)-F_B(m)\ge d$ since the derivative exceeds one up to 50.9. This gives
$$
 N_B(m)+d\le\frac{7[N_B(m)-v_B]}{8\rho_B(m)}
              +\frac{N_G(m)-v_G}{8\rho_G(m)}.
$$
The argument also holds at every actual parent ending at $m$ outside a null set. Since $m+v_G\ge p_G(m)$ and $d,v_B\ge0$, suppressing argument $m$ gives
$$
 d+\frac{7v_B}{8\rho_B}\le A=
 \left(\frac7{8\rho_B}-1\right)N_B+\frac{.04525F_G+.9485}{8\rho_G},
 \qquad
 v_G\le B=N_G-\rho_G(8-7/\rho_B)N_B .
$$
In particular
$$
 d+v_B<.008,\qquad v_G<.2244,\qquad v_G/m<.2244/37.385.\tag{2}
$$
Indeed on $[36.23,37.385]$ endpoint tests give $1<\rho_B<1.001$, $1<\rho_G<1.003$, $N_B>2.6$, $-\rho'_B>.00058$, $R_B-1<.011$, $R_G-1>.012$. Differentiation gives
$$
 A'\ge(7/(8\cdot1.001)-1).011+.04525/(8\cdot1.003)>0,
$$
$$
 B'\ge.012-1.003(8-7/1.001).011+7(.00058)2.6/(1.001)^2>.010.
$$
The term involving $-\rho'_G$ in both derivatives is nonnegative. At the upper endpoint $(8\cdot1.001/7) A<.007973611$, $B<.224389891$. Thus $B/m$ increases because $.010m>.2244$. All scalar checks use integer powers and fractions in check.py.

## A region preserved in recession

Set $u=K-m$. For $0\le u\le7.912$ almost every actual history satisfies the bound for its current regime
$$
 K'_B-m\le\max\{.012,.966u+.0004\},\qquad
 K'_G-m\le.2248+.9718u-.00034u^2.\tag{3}
$$
At $u=0$ apply (2) to the actual preceding transition. Formally apply this at date 1 then transfer to date 0 by stationarity. This handles even an atom. If $K>\ell$ compare in B against $(\ell,m)$. Before adding .0004 the log expression is at most $m+.966(K-\ell)$ by concavity. For $m<K\le\ell$ compare against $(m,m+v_B)$ instead. Both expressions before adding .0004 grow at slope at most one from this point since $.966(1+.008/36.23)<1$, so before adding .0004 the excess is at most $d+v_B<.008$.

In G compare against $(m,m+v_G)$. The level expression satisfies (3) since $.9718-.00034\cdot8>.966$. The power expression has initial slope below $.9718$ by (2) and negative second derivative of magnitude through $u=8$ at least
$$
 \frac{.966\cdot.034}{37.385(1+8/36.23)(1+.034\cdot8/36.23)}>.00068.
$$
Here $(1+t)^{.034}\le1+.034t$. This proves (3). All comparisons use lower stocks below 37.40 and upper stocks below 45.30.

There is positive probability of $K\le m+.012$ in recession since capital is inherited before the current shock. From such a history every finite recession continuation stays in this smaller region since $.966(.012)+.0004<.012$. Equation (3) holds throughout all its arbitrary finite continuations as long as the stated range is maintained. The next calculation verifies that range is preserved.

## Future earnings and a growing cohort

Use labels $u_h=.012+h/1000$, $0\le h\le7900$, meaning $K\le m+u_h$. For current regime $i$ let $t_i(h)$ be the first label covering the right side of (3) at $u_h$. Both bounds increase and every required label exists. For joint states $a=(i,e)$ and $b=(j,e')$ use the matrix $P$ of ks_path/endpoint/common.py. Write $y_j(k)$ for employed earnings. At label $u_h$ normalized pay and gross return satisfy
$$
 y_j(K)/y_B(m)\le y_j(36.23+u_h)/y_B(36.23)=Y_j(h),\quad
 R_j(K)\ge R_j(37.385+u_h)=r_j(h).
$$
The first inequality follows from the common power $.36$ and $1+u_h/m\le1+u_h/36.23$.

The verifier checks a nonnegative array satisfying, at $t=t_i(h)$,
$$
 U_a(h)\ge\sum_{b=(j,e')}P_{ab}\frac{e'Y_j(t)+U_b(t)}{r_j(t)}.
$$
Finite induction from zero and passage to the limit bound the expected value of all future earnings discounted by realized gross returns by $J_a\le y_B(m)U_a(h)$. The array uses units of $10^{-7}$. Prices use integer 25th roots in units of $10^{-8}$. Pay is rounded up and rates down. Quotients and averages are rounded up. The 1,600 iterations only select a candidate, to which .0005 is added before the test. Array values are below $200\cdot10^7$, pay below $2\cdot10^7$, rates between $10^8$ and $2\cdot10^8$, and integer transition row sums are 11520. Thus products before dividing by rates are below $202\cdot10^{15}$ and transition sums below $202\cdot10^7\cdot11520$, safely within signed 64-bit integers. The verified employed B entry at zero is $98.9243305$, the maximum is $111.6595360$, and the smallest slack after rounding is $30\cdot10^{-7}$.

The budget estimate from ks_path/endpoint/endpoint.md gives $c\le.01(Ra+ey+J)$ for wealth $a$. It also follows by iterating the Euler equality, using reciprocal Jensen to bound expected discounted consumption at horizon $t$ below by $.99^t c$, then summing the discounted budget. In the smaller recession region $\rho_B>1+\eta$ for $\eta=.0000001$, and $2<y_B(m)<3$. Thus employed saving exceeds $(1+\eta)a+.001$ and every saving exceeds $(1+\eta)a-4$. A positive cohort can remain employed for any prescribed finite number of recession decisions since employment persistence is $43/45$. Choose enough decisions to reach $8/\eta$ in assets. Each member then grows by at least a factor $1+\eta/2$ per further recession decision regardless of employment. A sufficiently long finite recession contradicts bounded aggregate capital. Exact conditional flows justify following this cohort. This proves the realized-pair assertion.

## Uniformity and what remains open

Use the compact relaxed equilibrium space in now_review/existence.md. Every invariant limit on that space is a stationary equilibrium. If errors could tend to zero, take the joint laws of the public state and forecast output clipped to the common stock box. Clipping preserves (1) since both comparison expressions increase in the lower output and exceed that output. It cannot increase log errors. A subsequential weak limit exists and its public marginal is invariant. Vanishing errors and continuity of the clipped-domain log loss imply the forecast coordinate equals realized next stock almost surely in the limit. The product of two independent joint laws converges weakly to the corresponding product by approximation of continuous functions by sums of products. The strict violation event is open, so the limiting product would assign it probability zero. This contradicts the realized-pair assertion. The same argument applies to almost sure weak limits of empirical laws augmented by forecasts selected separately for each sample, since their public marginals are invariant by the martingale argument of that note. Equivalently, minimize the continuous mean absolute log loss over the compact set of joint laws with invariant public marginals and zero product probability of a strict violation. Its minimum is positive and works for both conclusions.

For clarity, there is a common $\delta>0$ such that a pair with $y-x>\delta$ violating (1) by more than $.0004+\delta$ in capital units occurs with product probability greater than $\delta$. Indeed the invariant laws giving probability greater than $1/n$ to a strict violation by more than $.0004+1/n$ with separation greater than $1/n$ form an open set by lower semicontinuity on open events. These sets increase with $n$ and cover the compact family of invariant laws, so one such set covers it. Take $\delta=1/n$. This also proves the preceding compactness argument for forecasts allowing tolerance .0004.

Suppose (1) holds without tolerance. Write $q_x,q_y$ for the realized successors and $H(q_x)$ for the right side of (1) with lower output $q_x$. If both absolute log errors are at most $\gamma=.0000039$, then
$$
 q_y\le e^\gamma f_i(y)\le e^\gamma H(f_i(x))\le e^{2\gamma}H(q_x)
$$
because $H$ is nondecreasing and $H(cz)\le cH(z)$ for $c\ge1$. Thus $q_y-H(q_x)\le (1-e^{-2\gamma})q_y\le 2\gamma(50.9)<.0004$. By the union bound the stationary probability of error exceeding $\gamma$ is at least $\delta/2$. This gives another proof of a nonquantified positive RMSE floor. The same frequency conclusion applies to the sample liminf with full-box comparisons. For any empirical subsequence converging to an invariant law, the product probability of strict realized violation by more than .0004 has liminf at least $\delta$ by openness. Use the same pair argument on the sample. From arbitrary starts one further restricts the open event to $q_y<51$, which holds almost surely in the limiting law and still gives $2\gamma q_y<.0004$.

For all measurable rules without (1) minimum squared log loss is $E\operatorname{Var}(\log K'\mid i,K)$ by orthogonal projection. Its infimum over continuous log forecasts is the same, since continuous functions are dense in squared mean for finite Borel measures on compact intervals. For example approximate an indicator by choosing a compact subset and an open superset whose difference has arbitrarily small mass, then use a continuous function equal to one on the compact subset and zero off the open superset. This works for each regime separately. Hence excluding every exact continuous rule by itself would still leave open the infimum without a common regularity restriction. The proof here forces a large increase somewhere, even for discontinuous rules. It does not show positive conditional variance for unrestricted measurable rules.
