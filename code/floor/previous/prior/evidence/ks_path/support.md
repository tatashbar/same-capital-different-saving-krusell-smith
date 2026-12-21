# Where a continuous exact rule would have to reverse

This appendix combines the new minimum-capital theorem with the inherited fixed-stock inequalities. Take the stationary equilibrium of runs.md and suppose a pair of continuous forecasts on the common compact capital support $S$ is exact. As before continuity gives $S=f_B(S)\cup f_G(S)$ and each rule maps $S$ into itself. Let $m=\min S$ and $M=\max S$. The wide test gives $m<37.385$.

**Necessary reversal.** One of the following must hold, with $(u,v)$ a complementary gap of $S$ and both endpoints in $S$.

1. If $M\le43.65$, there is a recession gap with $m\le u<v\le m+.009$ and $v<37.397$.
2. If $M>43.65$, there is a recession gap with $u>42.2$ or an expansion gap with $u>43.25$.

In either alternative the corresponding forecast satisfies
$$
 f_i(u)\ge v,\qquad f_i(v)\le u .
$$
Thus the secant slope in capital units is at most $-1$. No limitation is placed on increases. This excludes all pairs whose downward secants are strictly greater than $-1$, including rules with arbitrarily steep positive slopes. On an interval support there is no possible gap.

## Why a crossing forces a gap

If the displacement $f_i(x)-x$ is positive at a support stock and negative at a larger one, with no zero on the intervening closed portion of $S$, the positive and negative sets there are compact. Choose the last positive point $u$ and the first negative point $v$ after it. There is no support point strictly between them. Since images belong to $S$, the claimed inequalities follow.

## The low crossing

Because $p_G(m)>m$ and $p_G$ increases, some $\ell\in S$ satisfies $f_B(\ell)=m$. R page 6 implies $\ell<37.397$ and $\ell-m\le.009$ since $m<37.385$. These particular implications need only the integrated Euler inequality at the predecessor and the lower bounds on the two successor stocks at $m$. See prior/critical/critical.md, Section 1. They use neither connectedness nor a forecast slope bound.

Suppose a recession fixed stock belongs to $S\cap[m,\ell]$. Take the least such $b$. Then $b<k_*$ where $.99R_B(k_*)=1$, and $b-m\le.009$. For $M\le43.65$ this is impossible by the 328 tests in prior/cap328/low/low328.md and prior/cap328/expanded.md. In detail the payroll supersolution holds on the whole stock box. The lower stock bounds for the middle and high tests follow from $m\ge b-.009$. The missing-mean recursion gives a cleared population at $b$ because $.99R_B(b)>1$. Repetition of recession gives bounded assets and an invariant law by prior/cap310/wages.md Section 1. The fixed-stock estimates then contradict the mean in each range for its largest asset. These steps require no connected support. Hence $f_B(m)>m$ and $\ell>m$ with negative displacement at $\ell$. Apply the crossing argument.

## The high crossing

Suppose $M>43.65$. Choose a predecessor $z$ of $M$ as a limit of actual histories with a common current regime. The initial lower consumption bounds in prior/top/top.md exclude $z\le42.2$ in either regime. If the regime is good and $z\le43.25$, the rest of that proof applies directly. Indeed it first gives $M<44.3$ from the consumption floor, then employed saving at least .9, aggregate harmonic loss below .19, and the contradiction at 43.47. These steps only use the indicated bounds on $z$ and $M$, with no intermediate value argument. Thus $z>42.2$ in recession or $z>43.25$ in expansion.

No recession stock at or above 42.2 is fixed by R page 5 and the constant-past lift of prior/critical/critical.md. No expansion stock at or above 43.25 is fixed by the last section of prior/stock/lemmas.md. Both are tests at a given fixed stock on arbitrary support. Consequently $z<M$, and the chosen map has positive displacement at $z$, negative displacement at $M$ and no intervening fixed point. Apply the crossing argument.

## Nonexpanding forecasts on any support

Suppose both maps are 1-Lipschitz in capital units. The forced crossing must be an exact interchange of its endpoints, since the separation of the images is at least the original gap length. Moreover, displacement is nonincreasing on the whole support, so the interchanging map has no fixed stock anywhere on $S$. This contradicts the fixed-point theorem of prior/cycles/gaps.md, Sections 1–4. That theorem uses R's household and drift tests. It does not use the minimum-capital result here.

There is also a shorter combination of inherited statements. The same fixed-point theorem ensures both fixed stocks exist. R pages 5–16 then force the least recession fixed stock to be $k_*$ and require $m\ge37.385$. Either the gap or wide calculation contradicts this. The compactness extension in audit/uniform.md gives a uniform positive error for Lipschitz constants through $1+\eta$ for some $\eta>0$, without evaluating the constants.

The tests leave open steep reversals on disconnected support. In particular an arbitrary continuous function on the convex hull can cross a gap with a large negative slope. Its values inside a gap need not obey any economic equilibrium restriction.
