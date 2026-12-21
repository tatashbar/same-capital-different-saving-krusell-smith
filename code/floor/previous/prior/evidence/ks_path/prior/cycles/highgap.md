# A necessary gap in the upper part of the stock support

Suppose a nonexpansive pair of exact stationary forecasts exists on any support $S$ in the log benchmark. Then some point in $I=[41.73,42.2]$ has distance **greater than $.000005$** from $S$. In particular a complementary gap longer than $.00001$ must meet $I$. This is a local necessary condition. Larger gaps are not excluded.

Use the fixed-point reduction and R. The only bad fixed point is $b=k_*$ with $37.397<b<37.398$, the support endpoints satisfy $37.385\le m\le b$ and $42.2<M\le43.65$, and $f_G(m)-m\le.226$. Extend the forecasts over gaps by linear interpolation. These extensions map $[m,M]$ into itself and remain nonexpansive. They are used only to select finite histories.

Suppose every point of $I$ has distance at most $.000005$ from $S$. Write $\epsilon=.000006$. At the left endpoint the interpolated bad prediction is below the diagonal and the good one is at most $41.73+.226$. For the bad sign use nonincreasing displacement and negativity on $S$ above $b$; if a gap has endpoint $b$, interpolation is strictly below the diagonal to its right. At $42.2$ both predictions exceed their respective capital floors $p_i(42.2)-2\epsilon$ by nonexpansion and the unit slope bound on $p_i$, using a nearest point in $S$. The resulting lower bounds exceed $41.98$ and $42.2$. By continuity
$$
 I\subset f_B(I)\cup f_G(I),\qquad 41.73\in f_B(I).
$$

There is a starting point in $I$ whose next $N=8\cdot10^6$ bad iterates all stay at or above $b$. If a first image $f_B^n(I)$ with $1\le n\le N$ meets $(-\infty,b]$, it also contains $f_B^{n-1}(41.73)>b$, hence contains $b$ by continuity. A point landing there stays there. If no image meets this half-line, every starting point works. The upper bound of the selected bad run is $42.2$ by nonexpansion about $b$.

Prepend $10^9$ steps in $I$ by successively choosing predecessors. Choose an actual stock within $\epsilon$ of the earliest target in the prescribed initial regime, on a history valid for all finite continuations. This is possible by the assumed distance and both regimes having full support in $S$. Follow the chosen word of shocks. Since the rules are exact and nonexpansive, the mismatch stays below $\epsilon$ at every step, with no accumulation. The actual mean throughout is below 44.

In the prepended block $\beta R_i<.9997$ and $y_i<3$, hence $a'\le.9997a+3$. Integrated excess above 10000 at the end of this block is at most $44(.9997)^{10^9}<.001$ by Bernoulli's inequality. At the start of the bad run clip assets to 10000 for comparison. Let $\widehat a'$ be the lesser of the actual successor and $S_e^*(\widehat a)$, using the high-minimum saving envelope of R p. 8. The actual stocks satisfy $b-\epsilon\le K_t\le42.2+\epsilon$. Compared to the estimate in R, the only possible additional error is the capping of the current return at $1/\beta$. This costs at most $.0007\epsilon a$ by differentiation of the gross return and the unit cash slope. Therefore
$$
 0\le a'-\widehat a'\le a-\widehat a+.0007\epsilon a .
$$
The mean difference averaged over $N$ dates is bounded by $.001+.0007\epsilon\cdot44N/2$.

For R's critical potential, $V_e(a)\le100+5000a+12a^2$ by the initial values, the increasing slopes through 200 bounded by 5000, and the quadratic continuation. Thus initial mean potential after clipping is at most $100+44(5000+12\cdot10000)$. Sum the drift test over $N$ bad dates. By exact employment flows it follows that
$$
 37.397-\epsilon
 <\frac1N\sum_{t=0}^{N-1}K_t
 \le35.8241+.001+.0007\epsilon\cdot44N/2+
 \frac{100+44(5000+12\cdot10000)}N.
$$
The right side falls short by more than $.14$. This contradiction proves the claim. Run **python3 highgap.py** beside check.py to verify the additional arithmetic.

## Stronger conclusion. A periodic chain of gaps is necessary

Under the same hypotheses there must be a finite cycle of **distinct complementary gaps** meeting $I$. They all have the same length, greater than $.00001$. In each step one of the two forecast rules maps the pair of endpoints of one gap to the pair of endpoints of the next, preserving their distance exactly. Either orientation is allowed. Both rules occur in the cycle, and at most 92200 gaps are needed. This excludes, for example, any support where no two distinct gaps meeting $I$ have equal length. It also excludes every pair for which either one rule strictly reduces the distance between the endpoints of each such gap, without requiring a uniform contraction rate.

First re-establish the high predecessor property without assuming any point of $I$ close to $S$. The original interpolated rules suffice. Every good fixed point is above $42.2$. Thus $f_G$ has strictly positive displacement up to $42.2$, including on interpolated segments that meet $I$. On such a segment the sign follows because the left endpoint has positive displacement, and the right endpoint either does as well or is at the first good fixed point. That fixed point belongs to $S$. Hence each gap meeting $I$ has length at most $.226$ since its left endpoint moves strictly to the right by at most this amount and lands in $S$. In particular every such gap lies inside $[41.504,42.426]$. The interpolated bad displacement is nonincreasing. At $42.2$ take the nearest support point on the right, possibly $42.2$ itself. Its displacement is at least $p_B(42.426)-42.426>-.23$ because $p_B$ has slope below one. Thus $f_B(42.2)>41.97$, whereas $f_G(41.73)\le41.956$. The earlier covering and choice of a starting point for the bad run follow again.

Let $x_0$ be the selected bad-run starting point in $I$. Construct an infinite sequence $x_{-1},x_{-2},\ldots$ in $I$ by the high predecessor property, prescribing a regime at each step toward $x_0$. For **every** $n\ge10^9$ the distance from $x_{-n}$ to $S$ exceeds $.000005$. Indeed otherwise we could shadow this particular path with the same error as before. The longer initial block only improves the burn-in estimate.

Distance to $S$ cannot increase in the forward direction since each extension is nonexpansive and sends $S$ into itself. So these distances converge backward to some $d>.000005$. Shift the infinite sequence to successively earlier centers, extracting a diagonal subsequence of stocks and regime labels on every fixed finite window. Compactness and continuity give a bi-infinite path in $I$ with distance exactly $d$ to $S$ at each date.

All its points are interior to complementary gaps of length at least $2d$. There are finitely many such gaps meeting $I$ by disjointness and the stock interval above. For one step from a point $x$ in a gap to its image $y$, take the nearer endpoint $u$ of the first gap. The image of $u$ lies in $S$, so
$$
 d\le |f_i(u)-y|\le |u-x|=d.
$$
The rule is affine over the entire gap. Consequently its slope there is $+1$ or $-1$. The image of the closed gap has both endpoints in $S$ and covers $y$, so it covers the whole gap containing $y$. Gap lengths therefore cannot increase along this path.

Take a first repeated gap along the forward path. On the intervening cycle the lengths must agree, so each step takes the entire gap onto the next one isometrically. A bad step moves the gap strictly left because its endpoints are above $b$ and both bad displacements are negative. A good step moves the gap strictly right because its left endpoint has positive good displacement and the right endpoint has nonnegative displacement. The orientation of a mapping between endpoint pairs does not affect these strict shifts. A cycle therefore requires both regimes. The disjoint gaps each have length greater than $.00001$ and lie in an interval of length $.922$, giving the stated count.

In particular each endpoint in the cycle admits a periodic backward stock path (repeat the cycle twice if necessary). Both discounted returns are below one everywhere on $[41.504,42.426]$. The endpoints thus admit cleared support states by Section 8 of the existence appendix. By the product condition of the critical compensation result and Section 9 of that appendix, no endpoint in the cycle can be reached from $b$ by a finite word. This remains a necessary condition, rather than an exclusion of every gapped support.
