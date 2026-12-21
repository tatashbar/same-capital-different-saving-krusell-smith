# Testing a forecast with a finite sequence of shocks

Take the infinite-horizon quarterly economy in prior/ks_continuous.pdf, page 2. R refers to prior/archive/reversals/ks_reversals.pdf. Use R pages 2–4, prior/dynamics/classes.md under Stationary scope, and prior/existence/existence.md for policy limits. Assume stationary equilibrium, exact employment flows after each personal history, no additional aggregate shocks, positive finite capital and finite-value household optimization. No wealth cap is imposed.

## Three contradictions from one argument

Write $m,M$ for the endpoints of stationary capital support. Each row gives mutually inconsistent hypotheses, with counts of good and bad saving decisions.

| Directory | Assumptions to be contradicted | Good | Bad | Final mean upper bound |
|---|---|---:|---:|---:|
| run | $37.304\le K\le43.55$ and two additional floors below | 6,501 | 3,000 | 36.49424025 |
| gap | $37.385\le K\le43.8$ | 8,001 | 15,000 | 36.489096 |
| wide | $37.385\le K\le120$ | 11,001 | 15,000 | 36.334133 |

Precede each sequence with a finite expansion. The capital floor $p_i(k)=.95475F_i(k)-u_i$, $u=(.9375,.9485)$, is increasing and concave. The good displacement is strictly positive at both ends of $[36.23,42.2]$, so its minimum there is positive. Finitely many good decisions force $K\ge42.2$ and further good decisions preserve it. All prescribed finite words have positive probability. Conditions holding almost surely hold on every finite continuation outside a null set by positivity of regime transitions. The proof never assigns positive probability to an infinite word.

## Household bounds

Use the proof in endpoint/endpoint.md under The expansion test for how to obtain lower cash curves. It applies with any justified successor floors, from the initial lower curve $.01x$. At a stock floor, use the destination index rounded down. High returns and low wages at the destination lower the harmonic Euler ordinate by concavity of true consumption through zero. A lower ordinate $w$ at trial saving $s$ certifies consumption at least $w$ at cash $s+w$. Chords and continuation at slope $.01$ preserve the bound.

In run use stock knots from 37.304 by .004 through 43.548 with the last cell ending at 43.55. The additional floors from endpoint/endpoint.md, weakened slightly in good times, are
$$
 37.22^{.039}k^{.961},\qquad 42.08^{.034}\min(k,42.08)^{.966}.
$$
Maximize with 37.304, rounding the result down to a stock knot by integer powers. Use 1,400 updates. Trial savings begin at $i/1000$ for $1\le i\le29$, then $.030(1.027)^i$ for $0\le i\le504$, rounded to the closest $10^{-8}$.

In gap and wide impose only the stock box. At knots $x_t=37.385+.000025t$ through 43.8 initialize $A_{it}=\max(37.385,p_i(x_t))$ rounded down. For current capital at least $x_t$, any successor $q\in[x_j,x_{j+1}]$ must satisfy
$$
 F_i(x_t)\le x_{j+1}+\sum_r Q_{ir}\frac{F_r(x_{j+1})-A_{rj}}{\beta R_r(x_{j+1})}.
$$
This follows by bounding each child consumption above and using integrated Euler. Raise the bound to the first passing left endpoint, or 43.8 if no cell passes. Repeat 100 times. Successors above 43.8 automatically meet this threshold. A prefix maximum permits binary search without assuming monotonicity of the right sides. For current floors above 43.8 use $p_i$ directly.

The first three stock meshes have steps .001 through 38.185, .002 through 39.385 and .004 through 42.185. The gap test ends with a single cell to 43.8. The wide test adds the stock cells specified in audit/audit.md. Both use 1,200 updates and the same initial trial savings, then $.030(1.032)^i$ for $0\le i\le439$ with the same rounding.

## The terminal mean

For a fixed equilibrium tree along this word let $V_{t,e}(a)$ be the expected asset at the end, starting at assets $a$ and employment $e$. The expectation integrates only the remaining personal shocks conditional on the specified aggregate word. The household continues to use its true optimal policy, which was chosen before those future shocks were known. At termination $V_{T,e}(a)=a$. At earlier dates
$$
 V_{t,e}(a)=\sum_{e'} T_{ee'}^{i_t i_{t+1}} V_{t+1,e'}(s_{t,e}(a)).
$$
For the terminal transition choose bad as the next regime. Both child functions are identical there. The probabilities do not depend on assets. Saving is increasing and convex with asset slope at most $\rho_i=.99R_i$. Composition and mixing make the true terminal functions increasing and convex with common slope bound $D_t=D_{t+1}\sup\rho_i$, starting at one. Supremum here can be replaced by any upper bound on the applicable stock cells.

At each quarter-unit asset knot round the cash from the cell's largest return and wage upward and subtract the lower cash curve there, rounded down. This bounds saving by monotonicity in cash. Maximize over all current cells for a recession or only those starting at 42.076 or higher for run in expansion and 42.185 or higher otherwise. The preparatory expansion justifies the latter restrictions. For this upper saving, use a chord between tomorrow's two adjacent knot bounds after mixing the employment outcomes. Beyond 400 in run or 1,000 otherwise extend the last upper value at slope $D_{t+1}$. Convexity and the slope test concern true policies and expectations. The computed arrays need not be convex. The cash scale is $10^8$. The primary code rounds mixtures, interpolation bounds and slopes up at scale $10^6$. The adjacent interpolation products for cash are explicitly tested below $2^{62}$. For terminal interpolation values are below $2500\cdot10^6$, weights sum to $25\cdot10^6$ and slope numerators are below $8\cdot10^6$. The largest tail product is below $1100\cdot10^8\cdot8\cdot10^6<2^{63}$. Employment weights have denominators at most 96.

Integrate $V_{0,e}(a)\le V_{0,e}(0)+D_0 a$. The mean at the beginning of the block is at most the stock ceiling, and conditioning on the future regime word leaves this population unchanged. Exact employment flows therefore give the following upper bounds on terminal capital.

* Run gives $34.290828+.050595(43.55)=36.49424025<37.304$.
* Gap gives $35.818080+.015320(43.8)=36.489096<37.385$.
* Wide gives $35.892653+.003679(120)=36.334133<37.385$.

All three contradict the respective lower support bound. A second implementation with different price rounding, employment mixing and precision is in audit. Run sh run.sh in each directory. The transcripts are verified.txt for the primary calculations and checked.txt for the alternative. No assumption of a bounded wealth distribution is used.

## Conclusions

The unconditional stationary box gives $M\le120$. The wide contradiction therefore gives $m<37.385$ for every stationary equilibrium. In particular the event $K<37.385$ has positive probability. The gap calculation is a shorter alternative under its extra ceiling.

For any pair of positive forecasts on stationary support with secant slopes between .961 and .966 in levels or in log-log coordinates, let $h=1.00004$. If $f_i(K)/h\le K'\le hf_i(K)$ almost surely, order/order.md first gives endpoint ordering. Then endpoint/endpoint.md gives the box and floors of run. This proves
$$
 \Pr\left\{|\log(K'/f_i(K))|>\log(1.00004)\right\}>0.
$$
Consequently $|f_i(K)/K'-1|>1/25001$ with positive probability. This is strictly above .0039998 percent. No intercept, ordering or interval-support premise is needed. Secants against the two endpoints alone suffice for measurable rules because they give the same extrema and limiting endpoint values. The proof does not specify a useful frequency for these violations.

For a fixed rule satisfying the full pairwise secant tests, the event occurs with positive limiting frequency almost surely. Time averages of its indicator converge by the stationary ergodic theorem. If the frequency vanished on a set of positive probability, on a path there use the empirical-law argument of audit/uniform.md to obtain an invariant equilibrium supported on a subset of the original capital support. Its law assigns mass zero to the open set of strict violations by weak convergence. The pairwise secant bounds persist on this smaller support. This contradicts the preceding result. This last argument does not use the weaker endpoint-only extension.
