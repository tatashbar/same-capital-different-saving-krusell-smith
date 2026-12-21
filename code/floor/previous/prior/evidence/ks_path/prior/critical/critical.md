# The critical and above-critical cases require no slope restriction

**Claim.** Suppose an exact continuous forecast pair exists in the stationary log benchmark with interval stock support $S=[m,M]$. Its least bad fixed point $b$ satisfies $b<k_*$, where $.99R_B(k_*)=1$. This argument imposes no slope or modulus of continuity, no upper bound on $M$ beyond the elementary stationary bound of 400, and no uniform tail restriction. It excludes the whole branch $b\ge k_*$. It leaves a separate problem when $b<k_*$.

Use notation and the previously certified rational inequalities of R, *When capital forecasts reverse order*. Denote $p_i=.95475F_i-u_i$ and $\rho_i=.99R_i$, with $(u_B,u_G)=(.9375,.9485)$. Additional scalar checks are in check.py. They use the direct, no-side-pages consumption bounds in the bands appendix only at one stock, 41, in the good regime. The fine bounds also work.

## 1. Which estimates of R survive?

Continuity and stationarity imply $S=f_B(S)\cup f_G(S)$, both regime-specific supports equal $S$, $36.23<m$, $M>42.2$ and $f_i\ge p_i$. The integrated Euler inequality extends to every point by continuity. The bad map has a fixed point by the intermediate value theorem.

Here and below use the public-state closure and missing-mean equation in Sections 4–5 of the existence appendix. The support of a stationary public law is compact. The two child updates are continuous and preserve the support by strict positivity of both regime probabilities. At each support state $X$ the missing mean $D=k-\int a\,d\mu$ is between 0 and 400 and satisfies $D'=\rho_i(k)D$. The forecast determines the entire future capital tree at every support state by continuity. For any finite backward word ending at a given stock and regime, a support-state lift exists. Choose a support state at the earliest stock in the prescribed regime and follow those transitions. Any infinite backward stock word also lifts, by taking a diagonal subsequence of longer finite lifts and using compactness and continuity of updates. A backward word with return products tending to zero therefore provides a support state with $D=0$ at its endpoint. All its descendants then have $D=0$.

In particular a bad fixed stock $q$ with $\rho_B(q)<1$ has a full-mean lift in regime $B$ from the constant backward word. Run the bad regime forever starting there. The slope-at-most-one comparison and drift argument of R p. 4 apply, since the joint wealth-employment laws follow the given updates and the current mean remains $q$. If a limiting population has an atom with zero cash, its policy is the continuous extension with zero saving. All weak inequalities remain valid there. The certificates of R p. 5 exclude $q\ge42.2$. Thus $m\le b<42.2$. No quantitative continuity assumption was used.

Since $p_G(m)>m$, some $l$ satisfies $f_B(l)=m$. We have $m\le b\le l<43$ by the intermediate value theorem and $p_B(43)>42.2$. Use the Euler inequality at $l$ as on R p. 6. The terms $v_i=f_i(m)-m$ are nonnegative and $v_G\ge p_G(m)-m$. Dropping the term in $v_B$ and using this lower bound for $v_G$ yields the certified implication $m<37.385\Rightarrow l<37.397$ from extra.py. It does not use the separate overshoot estimate based on a Lipschitz constant.

## 2. Local use of the high-minimum test

Suppose $b\ge k_*$. Then $m\ge37.385$ because $k_*>37.397$. The high-minimum saving envelope $S_e^*$ and potential of R p. 8 remain valid for every **current** bad stock in $[k_*,43.8]$. Here is the reason that larger future stocks cause no problem.

At the floor $x_t$ the Eulergrid induction bounds the next stock from below by an entry at most 43.8. Initially every entry is at most 43.8 by monotonicity of $p_i$ and $p_i(43.8)<43.8$. For the inductive update, a successor above 43.8 automatically passes the new floor. For a successor at or below 43.8 the original cell proof applies. The only information on today's stock needed is $K\ge x_t$. The lower household induction uses the resulting floors and monotonicity of the price inputs. It needs no ceiling on future stocks. Only the final conversion from cash to assets in the current state uses an upper stock endpoint. Thus the drift test with $D_{\mathrm{drift}}=35.8241$ applies on the stated current range.

A fixed point $q>k_*$ in this range would now have a full-mean lift by its constant backward word. Its perpetual bad run yields $q\le35.8241$, impossible. Larger fixed points were already excluded. Consequently $b=k_*$, with no higher bad fixed point, and $f_B(x)<x$ for every $x>b$ by continuity and the sign at $M$.

## 3. An interval admitting contracting backward histories

Put $I=[41,42.2]\subset S$. The bad rule sends 41 strictly below 41 and sends 42.2 above 41.98 by $p_B$. The good rule sends 42.2 above itself. At 41 its consumption exceeds 2.04 by either of the two incident direct stock cells, through limits from actual histories. Thus $f_G(41)<41.95$. The two images overlap and the intermediate value theorem gives
$$
 I\subset f_B(I)\cup f_G(I),\qquad 41\in f_B(I).
$$
Any terminal stock in $I$ admits an infinite backward word in $I$, choosing one predecessor at each step. There is no need for each single step to contract.

Every bad step in $I$ has $\rho_B<.9981$. Good steps at stocks below 41.2 have $\rho_G<1.0001$, while those at or above 41.2 have $\rho_G<.99998$. The good floor $p_G$ increases and satisfies $p_G(x)-x>.035$ throughout $[41,41.2]$ by concavity and the endpoints. Thus in a consecutive run of good steps within $I$, at most six steps start below 41.2. Once the stock crosses 41.2, further good steps cannot bring it below that threshold.

In any block of 64 transitions with no bad step, the product is below $1.0001^6\cdot .99998^{58}<.9996$. With $r\ge1$ bad steps, at most $6(r+1)$ low good steps occur and the product is below
$$
 .9981^r\,1.0001^{6(r+1)}\le .9981\,1.0001^{12}<.9996.
$$
The last comparison follows from $.9981\cdot1.0001^6<1$. Arbitrary backward products therefore tend to zero. Section 1 gives a full-mean bad-regime support state at each stock in $I$.

## 4. A bad path that cannot lose its mean

There exists a starting stock in $I$ whose entire bad orbit stays at or above $b$. If all iterates of $I$ stay there, this holds immediately. Otherwise take the first iterate $n$ whose image meets $(-\infty,b]$. Since $41\in f_B(I)$, this image contains $f_B^{n-1}(41)\ge b$. It is an interval, so some starting point lands exactly at $b$ and remains there.

Use its full-mean lift from Section 3. All later bad stocks lie in $[b,42.2]$, since $f_B(x)\le x$ there. All means remain intact by the missing-mean equation. Apply the single high-minimum envelope of Section 2 along the whole orbit. In the drift inequality, clip initial assets at $A$ and propagate comparison assets by the minimum of actual next assets and the envelope at current comparison assets. Their gap is at most the initial excess since the envelope is increasing with slope at most one. Therefore
$$
 b\le \frac1n\sum_{t=0}^{n-1}K_t
 \le35.8241+\frac{\max_e V_e(A)}n+\int(a-A)_+\,d\mu_0 .
$$
First let $n$ tend to infinity, then $A$ to infinity. This contradicts $b=k_*>37.397$. The claim follows.
