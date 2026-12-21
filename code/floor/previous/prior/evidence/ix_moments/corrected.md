# Stronger mean bound with the corrected cash curves

Assume the model and slopes of moments.md, $z\ge3.800$ and $\Delta\le.006080$. The following implication uses the cash-curve result in ix_upper. If log RMSE is at most .000050, then
$$
 E X_t \le 3.71741.
$$
The same bound applies to any limiting sample averages for which the cash-curve hypothesis below is met.

## Inputs

Use the lower cash table $L$ in ix_upper/cash_800.dat, generated and checked by that appendix. At stock floor $l$ and joint state $v$ use the following hypothesis for all cash inputs $x$:
$$
 c_v(x)\ge L_v(l,x)/(1+\alpha_t),\qquad
 0\le \alpha_t\le .41,\quad E\alpha_t^2\le.00950^2.
$$
For the sample version use the corresponding upper bound on the limiting sample second moment of $\alpha_t$. Only its second moment is needed.

## Derivation

Repeat the proof in Section 1 of moments.md with the same potentials and $\theta=1-.99r$. At each asset knot let $x$ be rounded-up cash and $L^-$ the lower curve rounded down in hundred-millionths. True saving is at most
$$
 g(\alpha_t)=x-(1-\alpha_t)L^-
$$
because $(1+\alpha_t)^{-1}\ge1-\alpha_t$. At the nodes $t_j=0,.005,.01,.02,.04,.08,.16,.41$ evaluate the formula with $t_j$ in place of $\alpha_t$, rounding $g$ upward to hundred-millionths. For each node take exactly the same cell and employment maxima and weighted drift $D_i(h,t_j)$ as in moments.md. 

For $\alpha_t$ between two nodes, the mixed future potential at each knot is bounded by its interpolated upper bounds because $g$ is affine and $V$ is increasing and convex. A maximum of knot values stays below the same interpolation of maxima. At intermediate assets and above 200, apply convexity and the slope bound to **true saving** exactly as in moments.md. This retains the original unit tail slope of the potential and the $.99R_i(K)$ growth bound even when $\alpha_t>0$.

Let $C_{ij}$ be the maximum of $\log u+D_i(h,t_j)/.86$ over stock cells, using the same upper log enclosure. Write $C_i(a)$ for linear interpolation in the node variable. We have proved
$$
 X_t+(E_t H_{t+1}-H_t)/.86\le C_{i_t}(\alpha_t).
$$
On each adjacent interval $[l,h]$ with line $b+r(a-l)$ in this interpolation, the maximum of $C_i(a)-36a^2$ occurs at $a=\max(l,\min(h,r/72))$. The largest upper values rounded up to millionths are $3.662664$ and $3.765651$ for recession and expansion. Thus using the drift cancellation, the regime frequencies and the second moment bound gives
$$
 E X_t\le (3.662664+3.765651)/2+36(.00950)^2=3.7174065.
$$
For sample limits the same calculation applies since the martingale difference for $H_t$ is unchanged, bounded and independent of any fitted coefficients.

After generating the verified table, run python3 corrected.py ../ix_upper/cash_800.dat here. All comparisons are exact. The program uses the unrounded cell maxima for interpolation.

