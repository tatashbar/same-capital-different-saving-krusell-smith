# A slope-free upper endpoint by controlling the Euler gap

**Claim.** An exact continuous pair on interval support $[m,M]$ in the stationary log benchmark requires $M\le43.47$. We use $m>36.23$, the bad fixed-stock exclusion above 42.2 and the good fixed-stock exclusion at and above 43.25. No slopes are restricted.

## Identifying the last step into the upper endpoint

Suppose $M>43.47$. Take actual histories with next stock approaching $M$ and pass to a subsequence with common regime $i$ and current stock approaching $z$. Continuity gives $f_i(z)=M$. Use histories satisfying the equilibrium conditions on all finite descendants. Household inequalities are applied before taking limits. This avoids any assumption that a limiting population retains the correct mean.

Let $L_{ie}$ be a lower cash consumption curve from R p. 4 using only the global floor 36. For $K\ge k\ge36$, average consumption is bounded below by
$$
 c_i^-(k)=.01R_i(k)k+m_{i1}L_{i1}(y_i(k)),
$$
where $m_{i1}$ is the employed mass. Indeed the true cash-policy slope is at least $.01$ and $R_i(K)K$ and $y_i(K)$ increase with $K$. Both $F_i(42.2)-c_i^-(36)$ are below 43.47. Thus $z>42.2$. A bad predecessor is impossible since $f_B(k)<k$ for $k\ge42.2$. In good times $f_G(k)<k$ above the greatest good fixed stock. Hence $i=G$ and $z<43.25$. We obtain
$$
 M\le F_G(43.25)-c_G^-(42.2)<44.3 .
$$

## Controlling the one-step household gap

Now compute upper cash consumption curves $U_{ie}$ using 44.3 as global stock ceiling. The calculations use the two integer kernels from the dynamics appendix with new stock inputs. At each trial saving $s$, the upper induction uses the lower gross return and upper employed income at 44.3. This bounds the Euler ordinate above by the monotonicity of $c(rs+y)/r$ in prices and consumption. Given such a bound $w$ on the ordinate, consumption at cash $x$ is at most $\max(x-s,w)$ by separating the cases of saving at least $s$ or less than $s$. Minimize over trial savings and the budget. The initial upper ordinates 100000 exceed all queried cash values and so supply the budget bound for the first iteration. Every finite iteration is valid. The upper test at cash $y_G(42.2)$ gives employed saving above $.9$ even at zero assets. This holds for the approaching histories since their stocks eventually exceed 42.2 and saving increases in cash.

For next stock $q$ and current saving $s$ put
$$
 v_{je'}=\frac{c'_{je'}(R_j(q)s+e'y_j(q))}{\beta R_j(q)},\qquad
 D_e(v)=\sum_u P_{Ge,u}v_u-\left(\sum_u P_{Ge,u}/v_u\right)^{-1},
$$
where $c'$ denotes tomorrow's cash policy and $u$ indexes the four child states. The inverse term is today's true consumption. Extend the harmonic mean by zero at a zero input. The function $D_e$ is convex because the harmonic mean is concave. Its upper bound on any box is therefore the maximum over the sixteen corners.

We may take $43.47\le q\le44.3$ along all sufficiently late members of the approaching sequence. For each saving cell $[l,h]$ use these lower and upper bounds, rounded outwards in the program.
$$
 \frac{L_{je'}(R_j(44.3)l+e'y_j(43.47))}{\beta R_j(43.47)}
 \le v_{je'}\le
 \frac{U_{je'}(R_j(43.47)h+e'y_j(44.3))}{\beta R_j(44.3)}.
$$
This uses monotonicity of true consumption and the price formulas. Use spacings $.05,.10,.25,.50$ on $[0,2],[2,5],[5,20],[20,80]$ respectively. For employed parents omit cells ending at or below $.9$.

## The unbounded tail

For $s\ge80$, the lower bound at 80 and the lower slope of consumption give $v_u\ge s/99+1.9$. For the upper bound, gross returns exceed one throughout and wages are below 2.76. In the payroll recursion on R p. 10 the vector $(350,348.7)$ is an upper bound by substitution at 44.3 and monotonicity, starting the finite sums at zero. For the difference of the two individual future wage values, the same recursion as on R p. 10 has upper vector $(3,1.8)$, verified using wages 2.76 and returns 1. Thus every individual value is at most $350+3$. The infinite budget inequality of R yields $v_u\le s/99+(2.76+350+3)/99<s/99+3.6$.

Adding the same nonnegative quantity to each harmonic input cannot increase $D_e$. The derivative of the harmonic mean under such a shift equals the weighted second moment of inverse inputs divided by their squared weighted mean, which is at least one. We therefore test just one additional box with all four intervals $[80/99+1.9,80/99+3.6]$.

## Aggregate contradiction

The upper bounds rounded up are $1.114719$ for unemployed parents and $.149956$ for employed parents. Their weighted sum with weights $.04,.96$ is below $.19$. Integrating the arithmetic term uses exact conditional flows, so
$$
 C_G(K)\ge\sum_j Q_{Gj}\frac{C_j(q)}{\beta R_j(q)}-.19
 \ge\sum_j Q_{Gj}\frac{F_j(q)-M}{\beta R_j(q)}-.19.
$$
Take the limit with $q\to M$. Net outputs $F_j(k)-k$ increase on this range since $R_j>1$, and inverse returns increase. Consequently
$$
 F_G(43.25)-43.47
 \ge F_G(z)-M
 \ge\sum_j Q_{Gj}\frac{F_j(43.47)-43.47}{\beta R_j(43.47)}-.19.
$$
The right side exceeds the left by at least $.005800$, a contradiction.

Run python3 proof.py in this directory with Python 3.10+ and g++ supporting C++17, OpenMP and the undefined-behavior sanitizer. Its standard output is cert.txt. All interval and vertex checks are rational or integer comparisons, including the 25th-power brackets for prices.
