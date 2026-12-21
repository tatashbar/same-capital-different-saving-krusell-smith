# A lower bound for the pooled-income forecast

**Claim.** Consider the log Krusell–Smith economy in the existence appendix, with zero benefits, exact employment flows and no other aggregate shocks. Take any stationary sequential equilibrium with positive finite capital and finite-value household optimization. Forecast next capital from current capital and regime using the optimal growth economy in which the same aggregate resources can be pooled. Then almost surely
$$
 K'-f_i^{\mathrm{pool}}(K)\ge h_i,\qquad (h_B,h_G)=(.000525,.000460).
$$
No restrictions on the support, smoothness of actual aggregate dynamics or concentration of wealth are imposed. Because each regime has stationary probability one half, the mean bias is at least .0004925 and the root mean square error is at least $\sqrt{(525^2+460^2)/2}\,10^{-6}>.0004935$. These lower bounds also hold for the corresponding long-run sample liminf statistics almost surely, by the regime chain's ergodic theorem. The pointwise inequalities below have strict slack.

The percentage lower bounds relative to current capital are $100h_i/K$. At $K=40$ these are .0013125% and .00115%. This example does not presume that 40 occurs. Relative to realized next capital the bounds are $100h_i/K'$, hence at least $100h_i/120$ under the stationary ceiling. These are errors of one economically specified rule. A fitted rule that allows precautionary saving could improve on it. No lower bound on the best mean-capital forecast follows.

## 1. Model inputs

Let $Y_i=z_i k^{9/25} L_i^{16/25}$, $F_i=.975k+Y_i$, $R_i=.975+.36 Y_i/k$, $y_i=(32/45)Y_i/L_i$, $\beta=.99$ and $\rho_i=\beta R_i$. In regime order $B,G$ use $z=(.99,1.01)$, $L=(1,16/15)$, jobless fractions $.10,.04$ and transition matrix $Q$ with diagonal $7/8$. Let $m_{ie}$ be the fraction of employment type $e=0,1$ today. For a transition $ij$ let $p_e$ denote conditional unemployment probability given type $e$ today, with pairs
$$
 BB:(3/5,2/45),\quad BG:(1/4,1/60),\quad GB:(3/4,7/96),\quad GG:(1/3,1/36).
$$

We use the following established bounds from R (the reversals note) pages 2–4, the existence appendix Sections 1–2, and the Stationary scope proof of the dynamics appendix. At almost every history including its finite descendants, $36\le k\le120$. With mean consumption $C$ and $q=F_i(k)-C$, we have
$$
 C\le U_i(k)=bF_i(k)+u_i,\quad b=.04525,\quad u=(.9375,.9485),\quad
 q\ge P_i(k)=F_i(k)-U_i(k).
$$
On a fixed continuation tree household cash consumption policies $c_e$ increase with all slopes at least .01, and $c_1(x)\ge c_0(x)$. Write $H_p(a,b)=[p/a+(1-p)/b]^{-1}$, continuously extended at zero, and $H_i$ for the harmonic mean weighted by $Q_{ij}$ over child regimes. Harmonic means are concave and homogeneous, hence superadditive. Individual Euler says that consumption is the harmonic mean of the child consumptions divided by their corresponding $\rho_j(q)$. The identity extends by continuity at zero.

## 2. Policy of the pooled economy

The benchmark maximizes expected discounted log aggregate consumption with the same $\beta,F_i,Q$, choosing $q$ before observing the next regime. It faces only the aggregate budget. We construct its policy on $[36,400]$ without imposing a lower asset constraint on the optimizer.

Set $g^0_i=U_i$. Define $g_i^{n+1}(k)=F_i(k)-v$ by the equation
$$
 F_i(k)-v=J_i(v),\qquad
 J_i(v)=H_i\big((g_j^n(v)/\rho_j(v))_j\big).
$$
All iterates are increasing and differentiable on the interior. In fact $J_i$ increases, and at $v=P_i(k)$ the right side is at most $U_i(k)$ by R's polynomial inequality
$$
 \sum_j Q_{ij}U_j(v)/\rho_j(v)\le (u_i+bv)/(1-b).
$$
At $v=F_i(k)$ the right side is positive. Both endpoints are in $[36,400]$ by monotonicity and the endpoint checks. Thus the unique solution gives $g_i^{n+1}\le U_i$. The operation preserves order, hence the sequence decreases. Since $.01F_i$ lies below $U_i$ and $F_j(v)\ge vR_j(v)$, induction gives $J_i(v)\ge .01v/\beta$ and $g_i^{n+1}(k)\ge .01F_i(k)$. Consequently $v\le\beta F_i(k)$. Implicit differentiation gives $0\le(g_i^{n+1})'\le R_i$. Uniform Lipschitz continuity permits passing to the limit at moving arguments, so $g_i=\lim g_i^n$ solves Euler and $f_i^{\mathrm{pool}}(k)=F_i(k)-g_i(k)$.

This candidate is optimal even against paths leaving the box. By concavity of the logarithm and $F_i$, expected discounted gains of any alternative through date $T$ starting at the same capital are bounded above, after Euler cancellation, by $\beta^T E[(K_{T+1}^{\mathrm{pool}}-\widetilde K_{T+1})/g_{i_T}(K_T^{\mathrm{pool}})]\le99\beta^T$. The positive log terms are summable since $F_G(400)<400$. The policy gives finite utility and strict concavity yields uniqueness.

We need the following uniform bounds for $36\le k\le120$:
$$
 0\le g_j(t)/\rho_j(t)-g_j(k)/\rho_j(k)
 \le .057(t-k)/\rho_j(t)\quad(k\le t\le120).
$$
Here are details to verify them. For positive increasing differentiable functions write elasticity as $xg'(x)/g(x)$. Each iterate has elasticity at most $a+dk$ with $a=.67,d=.0014$ (here $d$ is a slope coefficient). This holds at iteration zero by direct evaluation. The log derivative of a harmonic mean is a weighted average of the input log derivatives, with weights proportional to the original weights divided by the input. Hence the elasticity $r$ of $J_i$ at $v$ is at most $a+dv+\max_j\lambda_j(v)$, where
$$
 \lambda_j(v)=-vR'_j(v)/R_j(v)=.64\cdot .36Y_j(v)/(v R_j(v)).
$$
The new elasticity is exactly
$$
 \frac{kR_i(k)}{F_i(k)}\frac{r}{1+(r-1)g_i^{n+1}(k)/F_i(k)}.
$$
The last fraction increases in $r$. To check the induction, in each cell $[l,t]$ of width .1 from 36 through 400 take
$$
 E=1-.64Y_B(t)/F_B(t),\quad
 \Lambda=\lambda_G(\min(l,P_B(l),P_G(l))),\quad
 r_*=a+d\beta F_G(t)+\Lambda .
$$
Use $E$ as an upper bound on $kR_i/F_i$ since $Y_i/k$ decreases and the bad regime has smaller output. The test at iteration zero is $E b F_G(t)/(b F_G(t)+\min u)\le a+dl$. For the update the test is
$$
 E r_*/[1+\min(0,r_*-1) U_G(t)/F_B(l)]\le a+dl
$$
with positive denominator. The program uses outward bounds also for $\Lambda$ and $E$. On cells through 120 it checks $(a+dt)U_G(t)/l\le.055$ and $\Lambda U_G(t)/l\le.002$. Therefore $(g_j^n/\rho_j)'\le .057/\rho_j$ there. Integrating, using monotonicity of $1/\rho_j$, and passing to the limit proves the stated bound.

## 3. An employment spread that propagates through Euler

At every fixed current asset $A$ write $\Delta_i(A)=c_1(R_iA+y_i)-c_0(R_iA)$. Define $w(k)=(k/36)^{9/25}$ and $D=(.0488,.0387)$. We claim
$$
 \Delta_i(A)\ge D_i w(k).
$$
This improves on the one-step cash slope bound $.01y_i$. The following two-outcome observation is useful. Suppose $p_0>p_1$, $p_0(1-p_0)\ge p_1(1-p_1)$, $u\ge0$, $d\ge d_0>0$ and $x\ge p_1(p_0-p_1)d_0/(1-p_0)$. Then
$$
 H_{p_1}(u+x,u+d+x)-H_{p_0}(u,u+d)\ge x+(p_0-p_1)d_0.
$$
The left side increases with $d$, as its derivative is
$$
 (1-p_1)\left(\frac{u+x}{u+x+p_1d}\right)^2-
 (1-p_0)\left(\frac{u}{u+p_0d}\right)^2\ge0.
$$
At $d=d_0$ expand $H_p(u,u+d)=u+(1-p)d-p(1-p)d^2/(u+pd)$. The correction terms have the required sign since
$$
 p_0(1-p_0)(u+x+p_1d_0)\ge p_1(1-p_1)(u+p_0d_0)
$$
by the two assumptions on $p$ and $x$.

Let $\theta$ be the infimum of $\Delta_i(A)/(D_iw(k))$ over all assets and all nodes of an actual price tree meeting the bounds, with $0\le\theta$ by policy order. Suppose $\theta<1$. At a node where $\Delta_i(A)\le D_i w(k)$ the employed parent saves at least $(w_i-D_i)w(k)$ more than the unemployed parent, where $(w_B,w_G)=(2.557,2.549)$ round employed incomes at 36 down. For each aggregate child $j$ consider the two child consumptions at the unemployed parent's saving divided by $\rho_j(q)$. Their spread $d$ is at least $d_0=\theta D_j w(q)/\rho_j(q)$. At the employed parent's saving, both inputs rise by at least $x=(w_i-D_i)w(k)/99$. For this application of the observation one must take account of the ratio $w(q)/w(k)$, which may exceed one. We therefore use the smaller $d_0=\theta D_j\cdot .987 w(k)/1.004$. Indeed $q\ge P_i(k)$, $P_i(k)/k$ takes its minimum at an endpoint by concavity of $P_i$, and $(P_i(k)/k)^{9/25}\ge.987$ on the interval. Also $.981\le\rho_j(q)\le1.004$. The checks cover the required condition on $x$ for this smaller $d_0$. At $\theta=0$ use superadditivity and monotonicity directly.

For each child $j$ the conditional harmonic mean rises by at least $x+(p_0-p_1)d_0$. Applying superadditivity across aggregate regimes gives
$$
 \Delta_i(A)/w(k)\ge
 H_i\left(\left(\frac{w_i-D_i}{99}+\theta(p_0-p_1)D_j\frac{.987}{1.004}\right)_j\right).
$$
At $\theta=1$ the right side exceeds $D_i$ by the job spread checks. At $\theta=0$ it is positive. By concavity it exceeds $\theta D_i$ by a fixed positive margin for the putative $\theta$. Nodes with larger spreads already have ratio at least one. This contradicts the infimum and proves the claim.

## 4. Conditional harmonic losses

Condition on the population at a node and the next regime $j$. Let $a_0,a_1$ be the child consumptions at a given parent's saving under the two child employment outcomes. The expected child consumption exceeds the corresponding conditional harmonic mean by
$$
 \frac{p_e(1-p_e)(a_1-a_0)^2}{p_e a_1+(1-p_e)a_0}.
$$
Write $z=p_e a_0+(1-p_e)a_1$. The denominator is at most $z+.5(a_1-a_0)$ because $p_e\le.75$. The resulting lower expression increases in the spread at fixed $z$. Replace the spread by $D_jw(q)$, then integrate using Cauchy–Schwarz. Since the mean of $z$ equals actual child consumption $C'_j$, this yields average conditional loss at least
$$
 \frac{(D_jw(q))^2}{C'_j+.5D_jw(q)}
 \left(\sum_e m_{ie}\sqrt{p_e(1-p_e)}\right)^2
 \ge L_{ij}:=.362D_j^2\left(\sum_e m_{ie}\sqrt{p_e(1-p_e)}\right)^2 .
$$
Here $w(q)^2/(U_G(q)+.025w(q))\ge.362$ by the cell tests using $w(l)$ and $U_G(t)$. This step needs no independence assumption between assets and employment. Applying Jensen to the remaining harmonic mean across aggregate regimes gives
$$
 C\le H_i\big(((C'_j-L_{ij})/\rho_j(q))_j\big).
$$
The lower bounds for $L_{ij}$ rounded down in billionths are 47390, 13623, 61420 and 16912 in order $BB,BG,GB,GG$.

## 5. From conditional losses to forecast errors

First $C\le g_i(k)$ at every node. It is bounded by $g^0_i=U_i$. If all children satisfy the bound with $g^n$, then $C\le J_i(q)$ by Section 4. Since $F_i(k)-q=C$ and $J_i$ increases, $q$ is at least the root defining $g_i^{n+1}$. Pass to the limit.

Let $\eta$ be the infimum over all nodes of $(g_i(k)-C)/h_i$. If $\eta\le1$, consider a sequence on which the defining ratio tends to the infimum. Write $v=f_i^{\mathrm{pool}}(k)$ and $b_0=q-v=g_i(k)-C$. Then $36\le v\le q\le120$. At such a node,
$$
 \frac{g_j(v)}{\rho_j(v)}-\frac{C'_j-L_{ij}}{\rho_j(q)}
 \ge \frac{\eta h_j+L_{ij}-.057 b_0}{\rho_j(q)} .
$$
For a sequence on which $b_0/h_i\to\eta$, the numerators are eventually strictly positive since $h_j>.057h_i$ and $L_{ij}>0$. Superadditivity, the pooled Euler equation and Section 4 therefore imply, taking a subsequence with fixed current regime and passing to the limit,
$$
 \eta h_i\ge H_i\left(\left(\frac{\eta h_j+L_{ij}-.057\eta h_i}{1.004}\right)_j\right).
$$
At $\eta=1$ the right side exceeds $h_i$ by the bias tests, and at zero it is positive. Concavity contradicts the inequality throughout $[0,1]$. This even excludes equality for the infimum. Finally $q-v=K'-f_i^{\mathrm{pool}}(K)$, proving the statement.

## Reproduction

Run **python3 pool.py** in this directory and compare output with verified.txt. Only the Python standard library is needed. The common.py file is the version used for the sharp stationary stock appendix. All decisions use exact fractions, integer root bracketing or directed integer rounding. No simulation enters this calculation.
