# A necessary upward change in the aggregate Euler loss

Assume the log benchmark has exact continuous stationary forecasts on interval support. Write $S=[m,M]$, $q=f_i(k)$, $C_i(k)=F_i(k)-q$ and $\rho_i(k)=\beta R_i(k)$. The gap from replacing the harmonic by the arithmetic mean in household Euler, aggregated across households, is
$$
 D_i(k)=\sum_j Q_{ij}\frac{C_j(f_i(k))}{\rho_j(f_i(k))}-C_i(k)\ge0.
$$
This $D$ is a consumption gap, distinct from the missing first moment of a weak limit. At actual histories averaging over the exact conditional population flows gives this expression. On the support use continuity. If $x<y$ satisfy $f_i(x)=f_i(y)$, the successor price trees coincide and
$$
 D_i(x)-D_i(y)=F_i(y)-F_i(x)>0.
$$
Thus two stocks merging into one successor require a precisely specified loss difference. The opposite direction of change is the obstruction proved below.

**Conclusion.** For some $i$ and some $x<y$ in $S$,
$$
 D_i(y)-D_i(x)>.0005.
$$
In particular, every pair for which these losses are nonincreasing is excluded, regardless of forecast slope. Whether such an increase is possible in an equilibrium admitting exact forecasts remains open. This section relies on the slope-free exclusions of bad fixed points at or above critical for the *least* bad fixed point and good fixed points above 43.5 for the *greatest* good fixed point. It proves directly the stock and path bounds needed for the short-reversal argument. Auxiliary rational comparisons are in check.py and results.txt.

## Starting bounds

Suppose to the contrary that $D_i(y)-D_i(x)\le\eta=.0005$ for all $i$ and $x<y$. The preceding results give
$$
 36.23<m\le b<37.398<42.2<g\le43.5,\qquad g\le M\le120,
$$
where $b$ and $g$ are the least bad and greatest good fixed stocks and $b<k_*$ by the critical-stock exclusion. The initial bound 120 is from the stationary comparison in the dynamics appendix. Put $w=.95475$, $u=(.9375,.9485)$, $A_i(k)=(1-w)F_i(k)+u_i$, $p_i=F_i-A_i$.

Throughout the initial range $C_j(k)\ge 1.39+.00975 k$. To check the extension beyond 45, use the direct bands calculation at the single floor 36 with no restrictions. The reported point lower bounds there are 1.75034834 and 1.92071819. Its lower curves are valid at every stock at least 36 by the second floor implication in the direct proof. For the unrestricted class the only positive argument other than the mean term needed for the bound is employed income at zero assets. Indeed with zero normalized wealth floor the offset method gives at most the employed contribution evaluated at the lower income, and subtracts its rounding allowances. At a stock $k\ge36$ the income is at least as high. The cash-policy lower slope .01 gives an additional $.01R_j(k)k$ on averaging. This term increases in $k$, since $R_j(k)k=.975k+.36Y_j(k)$. The extra gain over the floor at 36 is at least $.00975(k-36)$ since $Y_j$ increases. The two point bounds at 36 both exceed $1.39+.00975(36)$.

Write $v_i=f_i(m)-m$. The predecessor estimate of R p. 6, before using nonexpansion, gives $v_G\le.226$ and
$$
 \ell-m+7v_B/(8\rho_B(m))\le .009,
$$
where $f_B(\ell)=m$. The latter follows by keeping the $v_B$ term when subtracting the good floor. Thus $v_B<.0104$.

The aggregate upper inequality for $A$ gives, with $q=f_i(k)$,
$$
 D_i(k)\le (u_i+(1-w)q)/w-C_i(k)
         =(f_i(k)-p_i(k))/w .
$$
At $k=m$ bound $v_i$ as above. The function $k-p_i(k)$ is convex, so the two endpoints 36.23 and 37.398 suffice. Thus $D_i(m)<.061$ and $D_i(k)<.061+\eta$ everywhere. At the same time $C_i(m)=F_i(m)-m-v_i>2.68$ since $F_i(k)-k$ is increasing on this short interval and we have the preceding upper bounds for $v_i$.

## A secant estimate from a bound on upward changes

Assume $M\le H$, let $c_*(k)=v+\lambda k$ be a common affine consumption floor with $\lambda>0$ and $.75 c_*(36.23)/H\ge \lambda$, and choose $0<r<1$. Let
$$
 Z=\sup_{i,\ x\le y}\{f_i(y)-f_i(x)-r(F_i(y)-F_i(x))\}\ge0,
 \quad h=\frac1{\beta R_B(H)},
$$
$$
 A=\frac{1-r}{\beta}
   +c_*(H)\frac{.64(R_B(H)-.975)}{H\beta R_B(H)^2}.
$$
For $s<t$ in $S$, put $W_j(q)=1/\rho_j(q)$. Its derivative is $.64(R_j(q)-.975)/(q\beta R_j(q)^2)$. This decreases in $q$ because its logarithmic derivative multiplied by $q$ is $-1.64+1.28(R_j-.975)/R_j<-1.5$ by the return bounds in check.py. At a given stock the derivative is smallest in the bad regime since $(R-.975)/R^2$ increases for $R<1.95$. Also $W_j\le h$. It follows that for $q\le H$ in our range
$$
 W_j'(q)\ge W_B'(H)(H/q)^{3/2}
 \ge W_B'(H)(1+1.5(H-q)/H).
$$
The first inequality integrates the logarithmic derivative. The second uses the tangent at $q=H$. Averaging over $[s,t]$ and multiplying by $C_j(s)$ gives
$$
 C_j(s)\frac{W_j(t)-W_j(s)}{t-s}
 \ge W_B'(H)c_*(s)(1+.75(H-s)/H)\ge W_B'(H)c_*(H)
$$
because $.75 c_*(s)/H\ge \lambda$, which pays for the entire increment $c_*(H)-c_*(s)=\lambda(H-s)$. Therefore
$$
\begin{aligned}
 W_j(t)C_j(t)-W_j(s)C_j(s)
 &=W_j(t)(C_j(t)-C_j(s))+C_j(s)(W_j(t)-W_j(s))\\
 &\ge W_j(t)((1-r)(F_j(t)-F_j(s))-Z)+c_*(H)W_B'(H)(t-s)\\
 &\ge A(t-s)-hZ .
\end{aligned}
$$
Here $F'_j=R_j$ decreases, hence $F_j(t)-F_j(s)\ge R_j(t)(t-s)$.

If $x<y$ and $\Delta q=f_i(y)-f_i(x)>0$, average the last bound over the two children. Subtract the loss increment, which is at most $\eta$. This gives
$$
 F_i(y)-F_i(x)-\Delta q\ge A\Delta q-hZ-\eta .
$$
When $(1+A)r\ge1$, this implies $(1+A)(\Delta q-r\Delta F)\le hZ+\eta$. For $\Delta q\le0$ this last inequality holds automatically. Taking the supremum shows that whenever $1+A>h$,
$$
 Z\le\eta/(1+A-h).
$$
In the opposite ordering, with $x<y$ and $d=f_i(x)-f_i(y)>0$, apply the child bound in increasing successor order and use $D_i(x)-D_i(y)<.061+\eta$. The result is
$$
 (1+A)d+F_i(y)-F_i(x)\le .061+\eta+hZ .
$$

## Enclosing the stock range

The following values give $(1+A)r>1$ and $(1+A-h)z>\eta$. Therefore $Z\le z$ in each row whose hypothesis $M\le H$ has already been established.

| $H$ | $r$ | $z$ | Consumption floor $c_*(k)$ |
|---:|---:|---:|---:|
| 120 | .9793 | .20 | $1.39+.00975k$ |
| 80 | .9753 | .043 | $1.39+.00975k$ |
| 43.65 | .96 | .0134 | $1.88+.02k$ |

For the first row take a predecessor of $M$. Comparing its forecast with the same rule at $m$ gives
$$
 M\le m+.226+r(F_G(M)-F_G(m))+z.
$$
The increments of $F_G$ dominate those of $F_B$ because $R_G>R_B$. Since $rR_G<1$ by $R_G(36.23)<1.0131$, the function $k-rF_G(k)$ is increasing. Putting 80 in the left stock and 37.398 in place of $m$ gives a strict contradiction if $M\ge80$.

In the second row a reversal has size less than .11 by the opposite-order inequality. Also $z<4(1-1.0131r)$. A bad predecessor $x\le b$ cannot send the stock above $b+.11$. For $x>b$ the upper secant gives $f_B(x)\le b+1.0131r(M-b)+z<M$, since $M-b>4$. Therefore a predecessor of $M$ must be good. It cannot exceed $g$, because $f_G(x)<x$ for $x>g$ by continuity, the endpoint sign and maximality of $g$. The reversal bound then gives $M\le g+.11\le43.61$.

To justify the improved consumption floor in the last row, apply the second row to $m\le k$. Since every return exceeds .99, we get
$$
 C_i(k)\ge C_i(m)+(1-r)(F_i(k)-F_i(m))-z
 > 2.68+(1-.9753)(.99)(k-m)-.043>1.88+.02 k.
$$
The last inequality holds at $k=m$ using $m<37.398$, and its left side has the larger slope.

## Keeping the reversal bound along every word

In the last row immediate reversals again have size below .11 and $z<.5(1-1.0131r)$. For $x-y\le .5$, if $x\le y$ use the immediate reversal bound. If $x>y$, use the secant bound. In either case $f_i(x)-f_i(y)\le.5$. Induction works for every finite regime word with no dependence on its length.

In particular $k-g\le.11$ for every $k\in S$. This one-sided gap stays below .5 forever on every common continuation. We can compare wage values by adapting the derivative estimate of R p. 11. In the rest of the argument write $P_i=.64Y_i$ for aggregate payroll. Consider the comparison at ordered successor stocks $s\le t$ with $t-s\le.5$. Insert the common child value at the higher stock in the price difference and transport the child difference at the lower stock's return. Then, omitting a common regime subscript,
$$
 \frac{P(t)+h_t}{R(t)}-\frac{P(s)+h_s}{R(s)}
 \le 26(t-s)(1-1/R(s))+\frac{h_t-h_s}{R(s)}\le 13
$$
whenever $h_t-h_s\le13$. Indeed $1-1/R$ decreases with stock, and continuation wage values $h_t,h_s$ lie in $[0,330]$ by R p. 10. If the first stock is lower, the price term is nonpositive. Start finite sums at zero, average the inequalities and pass to the uniformly convergent series. This gives $H_i(k)\le H_i(g)+13$.

## Contradiction using the new household tests

The slope-free estimates give $H_B\ge230$ and $H_G\ge232$. Under common ceiling 330 the new household test gives $H_G(g)<295$. At the good fixed stock we have
$$
 H_B(g)=R_B(g)\left[8H_G(g)-7\frac{H_G(g)+P_G(g)}{R_G(g)}\right]-P_B(g).
$$
The coefficient of $H_G(g)$ is positive. Insert 295 and, since the bracket is positive, use both returns and both payrolls at 42.2 to obtain an upper bound. Adding 13 gives a common ceiling below 310. Under ceiling 310 the household test gives $H_G(g)<285$. Repeat the same argument with 285 to obtain a common ceiling below 300. This contradicts the new household test at the below-critical bad fixed stock $b$. No conclusion that the loss increment condition holds universally has been used.
