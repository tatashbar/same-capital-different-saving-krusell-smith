# Household tests allowing arbitrary reversals

Assume an exact continuous forecasting pair on stationary stock support contained in $[36.23,43.65]$. A good fixed stock $g\in[42.2,43.5]$ is needed for the good tests only. Allow either sign and arbitrarily large slopes. Use the log benchmark of *When capital forecasts reverse order* (R). Let $H_i$ be the discounted future per capita wage sum of R, equation (5). Assume $H_B\ge230$ and $H_G\ge232$ at every node. The separate comparison along the stock floors proves these two lower bounds. The upper bounds in the tests below are hypotheses.

## How to obtain an invariant population at a fixed stock

At a fixed stock $k$ in regime $i$, take genuine histories in that regime with stocks tending to $k$. Pass to a limit public state with pricing tree and weak population as in Sections 4–5 of the existence appendix. Every finite continuation has the limiting stock and prices specified by the forecast pair, by continuity. Repeated occurrences of regime $i$ keep capital fixed. Denote $\rho=\beta R_i(k)$. If $\rho>1$, the first-moment deficit after $n$ such repetitions is $\rho^nD$ with $0\le\rho^nD\le k$, so $D=0$. If $\rho<1$, the deficits tend to zero. In either case one obtains an invariant population of mean $k$, as follows.

For $\rho>1$ the budget estimate of R p. 9 and the convergent wage series give $s_e(a)\ge\rho a-D_0$ for some finite constant $D_0$ independent of current employment and of date along the fixed path. This holds also at zero cash by the limiting policy. Above $2D_0/(\rho-1)$ the household's assets grow by a factor of at least $(1+\rho)/2$ at each step for every employment sequence. A positive mass there would eventually contradict the mean $k$. Every iterate is therefore supported on that bounded interval. For $\rho<1$ the upper bound $a_n\le\rho^n a_0+\beta y_i(k)/(1-\rho)$ gives uniform integrability by domination by the integrable $a_0+\beta y_i(k)/(1-\rho)$. Any weak limit of averages of the iterates preserves mean $k$ by these bounds. The node's price tree repeats, so the transition operator on assets and employment is the same at each date. It is continuous on probability laws by continuity of household policies. Telescoping shows the averaged limit is invariant. No assertion for $\rho=1$ is made here.

## A stronger necessary wage value in bad times

Let $b$ be any bad fixed stock with $\rho_B(b)>1$. In the invariant bounded population the largest asset $A$ satisfies $A\ge b$, and both employment states occur at $A$ in the support because the transition probabilities are strictly positive. Continuity and invariance imply $s_E(A)\le A$. The earnings correction $h_{BE}\le H_B(b)+.30$ follows from R p. 10 on this same stock range. Thus
$$
 A\ge s_E(A)\ge\rho_B(b) A+\beta y_B(b)-.01(H_B(b)+.30).
$$
Rearranging and using the mean gives
$$
 H_B(b)\ge99y_B(b)-.30+100(\rho_B(b)-1)b>256.06783.
$$
For the last inequality, split $[36.23,37.398]$ into intervals of length $.001$. Use the wage at the left endpoint $l$, stock $l$, and the positive part of $\rho_B(r)-1$ at the right endpoint $r$. The positive part is justified by the hypothesis on $b$. These operations all lower the bound. The file proof.py checks the minimum.

## New policy certificates

For each common ceiling $u$ assume $H_i\le u$ at every node. The files t330, t310, t300 and t290 supply new household surfaces for the corresponding ceilings. They use the cash grid of 520 knots, 11 equally spaced wage-value levels in $[230,u]$ for the bad regime and $[232,u]$ for the good regime, and eight successor stock values from 36.23 to 43.65. Each test uses the argument of R pp. 13–14 with 968 triples instead of 288. In particular it uses the upper correction $.012(43.65-36.23)^2/(8\cdot49)$ and the two endpoint-slope inequalities of R equation (6). The C++ checker verifies every triple using integer bounds, including the interpolation loss. These are new fitted witnesses. Numerical fitting is used only to choose candidates.

| Global ceiling | Infeasible $H_G(g)$ at or above | Good drift upper | Tail slope at most | Surface slack in units of $10^{-12}$ |
|---:|---:|---:|---:|---:|
|330|295|40.327949|−.229216|1904|
|310|285|40.104567|−.144327|1331|
|300|280|40.239856|−.097578|4631|
|290|275|40.837941|−.062056|2223|

At a good fixed point take the smallest floor at the stated cutoff or any higher level. Perform the stock-cell and asset-grid tests of R p. 15 using $V_e(a)=Ba^2+d(1-e)a+e(la+w)$. Here $d$ is the coefficient of the unemployed linear term. The four quadruples $(B,d,l,w)$ scaled by one million are
$$
\begin{pmatrix}
1964367&2094790&17061365&26600484\\
2166494&859645&17372808&24169010\\
2334059&0&17795560&22702848\\
2593592&0&19797205&25098220
\end{pmatrix}.
$$
The tail slope is
$$
1+2B\delta_e+(l-d)(T_{e1}-e).
$$
Every tested slope is strictly negative. The code verifies $B,d,l\ge0$ and adds $B/256$ for the chord error on each interval. Integration against the invariant good population is legitimate since its support is bounded, by invariance and the geometric upper estimate above. The resulting mean is strictly below 42, contradicting $g\ge42.2$. This proves each stated cutoff is impossible under its corresponding global ceiling. Additional reasoning is needed to turn these local cutoffs into a lower global ceiling.

## A contradiction under common ceiling 290

At a bad fixed stock below critical, use the minimum floor over $[256,290]$ and the recession test of R p. 16. The saving increments at 80 for the unemployed and employed are at most $-2.35326629$ and $.15518129$. The unemployed consumption residual at cash 80 is at least $2.409685$. If $A\ge80$, the slope floor and budget estimate give
$$
s_E(A)-s_U(A)\ge\beta y_B(b)+2.409685-.01(290+.30)>2.
$$
The code uses the unrounded integer residual. Since $s_E(A)\le A$, convexity on $[80,A]$ gives the same bounds with offsets $-2,.177$ as in R. If $A<80$ this extension is unnecessary. The original Vbad witness then yields $b\le31.015066$, contradicting $b>36.23$.

Run **sh run.sh** from this directory. The transcript verified.txt records the exact arithmetic decisions. The conditional result alone does not imply that all continuous forecasting pairs are excluded.

## Stronger conclusion under common ceiling 300

Under the same stock assumptions the bad fixed point is impossible even with $H_i\le300$. The supplemental test in cap300.py uses t300 and a separate witness V300. At $H_B(b)\ge256$ it gives
$$
s_U(80)\le80-2.33003401,\qquad s_E(80)\le80+.17808062 .
$$
A direct use of ceiling 300 on employed consumption loses too much. Instead use each interval $[k,k+1]$ for integer $256\le k\le299$. Write $v_k$ for the minimum consumption floor at cash 80 over $H_B\in[k,300]$ less $.8$. The code uses chords between the knotwise minima for this lower bound. For any $A\ge80$ and $H_B(b)$ in this interval,
$$
s_E(A)-s_U(A)\ge\beta y_B(36.23)+v_k-.01(k+1+.30)\ge2.317240.
$$
Every possible value is covered. In particular at the top asset $s_E(A)\le A$ implies $s_U(A)\le A-2.2$. Thus on $[80,A]$ the offsets $(-2.2,.179)$ bound saving above by convexity. The V300 test uses the same convention as Vbad with these new offsets, checking the interval from 80 to 82.25 in eighths with the chord correction. Above 82.25 both successor bounds use only the quadratic part of the potentials. The tail slope is at most $-.000999$. Integrated drift yields $b\le35.608253$, again a contradiction. Consequently it suffices to prove the ceiling 300 when applying this argument.
