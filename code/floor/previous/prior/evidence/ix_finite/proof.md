# An explicit, very small bound for every intercept pair

This argument makes the rare-history bound quantitative. The scale is far below the requested 50 ppm. We use the stationary model of ks_path, its unconditional stock and saving bounds, and three earlier policy certificates. No forecast is imposed after the finite tests.

## Claim and probability accounting

Both slopes may lie anywhere in $[.961,.966]$ and both log intercepts may be arbitrary. Put
$$
 H=260000000,\quad p=(7/8)^H 8^{-2002},\quad \gamma=10^{-6}.
$$
The stationary probability of $|\epsilon|>\gamma$ is at least $p/H$, and log RMSE is at least $\gamma\sqrt{p/H}$. The RMSE conclusion holds for the almost-sure sample liminf uniformly over the family.

Start at almost any public history. Test all nodes at dates 1 through $H$ following it whose intervening word, including the date's regime, consists of expansions, then recessions, then at most 2,000 arbitrary letters. Either initial string may be empty. Each node has conditional probability at least $p$, since at most the initial transition, one switch and the final 2,000 transitions need the factor $1/8$. All equilibrium inequalities apply at every such node simultaneously by positivity of every finite word. Below we show that one tested node must violate the tolerance. Therefore the conditional expected number of violations is at least $p$. Take expectations and use stationarity.

For disjoint successive blocks of $H$ decisions, subtract from each count its expectation conditional on the preceding history. These bounded martingale differences average to zero almost surely for each fixed pair. Discarding an incomplete final block has vanishing effect. Apply this simultaneously on a countable dense set of pairs with intercepts in $[-10,10]$. Sample root mean squares are equicontinuous in coefficients by the triangle inequality and $|X|<5$. Finite nets give the same liminf for the infimum. Clipping either intercept to this box only weakly reduces errors since $|X'-bX|<10$.

## What small errors would imply

Suppose every tested error is at most $\gamma$ in absolute value. Write $u_i=\exp(a_i/(1-b_i))$, $w=1.00004$. At each decision,
$$
 (u_i/w)^{1-b_i}K^{b_i}\le K'\le(wu_i)^{1-b_i}K^{b_i}.
$$
Indeed $.034(w-1)/w>\gamma$. After 1,000 consecutive decisions in regime $i$ the stock is within $[u_i/w,wu_i]$. The first step bounds the initial absolute log distance to $u_i$ by 200, since $0<X,X'<5$ and $1-b_i\ge.034$. Iteration gives $200(.966)^{1000}+\gamma/.034<(w-1)/w$. This holds even when the next regime changes.

The unconditional bounds in ks_path are $36.23<K\le50.9$ and $K'\ge p_i(K)=.95475 F_i(K)-(.9375,.9485)_i$. Here $F_i$ is total resources. On $[36.23,42.2]$ the concave function $p_G(K)-K$ exceeds .00068 at both endpoints. Higher stocks stay above 42.2 under expansion by monotonicity. Thus 10,000 expansions suffice to exceed 42.2. The sustained runs imply $u_G>42.19,\ u_B>36.228$ and both centers are below $50.9w$.

## Excluding high fixed stocks in finite time

For $u_G\ge43.26$ use the expansion cells of ks_path/endpoint. For $u_B\ge42.10$ use the unrestricted recession cells of ks_path/order. Select the cell $[a,b]$ containing $u_i/1.001$. After 1,000 decisions in that regime the stock stays between $a$ and $1.0024b$ as long as the regime persists. This follows from $1.001w<1.0024$ and $w<1.001$. The unconditional bound ensures the cap of 120.

The recession test uses only unconditional successor floors. The expansion test needs at most 1,140 future decisions on arbitrary branches. At a stock at least $k$ the extra floors are
$$
 36.10^{.039}k^{.961},\qquad
 43.15^{.034}\min(k,43.15)^{.966}.
$$
For B replace the lower center by 36.10, below all actual stocks, then take the smallest slope. For G replace it by 43.15, cap the input there and take the largest slope. For the special index $a$ both the lower center $u_G/w$ and the current stock are at least $a$. These bounds hold on every needed branch. The earlier policy calculation starts at the universal fraction .01 of cash and needs no further forecast after the iterations.

In either test the earlier certificates give increasing convex potentials $V_e(x)=B x^2+l_e x+c e$ and increasing 1-Lipschitz savings bounds $S_e$ with
$$
 x+\sum_j T_{ej} V_j(S_e(x))-V_e(x)\le36.
$$
Here $x$ is individual wealth and $T$ conditions on keeping the regime. The exact maxima in the transcripts are bounded by 35.6607 and 30.221506 respectively. The coefficient lists give $0\le B<4$, $0\le l_e,c<70$.

Prepare with 110,000 G decisions. For the B test append 1,000 B decisions. Household saving is at most $\rho_i x+4$ where $\rho_i=.99R_i$. After the first 10,000 G decisions, $\rho_G<.9995$. Throughout B, $\rho_B<1.001$. Starting with wealth $x$ after the first 10,000 decisions, wealth at the end of preparation is at most
$$
 3\big(.61^{100}x+8000+4000\big).
$$
Indeed $.9995^{1000}<.61$, $4/(1-.9995)=8000$ and $1.001^{1000}<3$. Initially the mean of $x$ is below 51. Hence the mean excess above 40,000 at test entry is below .001.

Clip initial test assets at 40,000. Set each successive comparison asset to the smaller of the actual successor and $S_e$ applied to the comparison asset. The shortfall cannot increase, by the Lipschitz bound. The expected initial potential is at most $(4\cdot40000+70)51+70<10^7$. Summing the displayed drift over $10^7$ further decisions in the same regime, monotonicity and nonnegative final potential give average actual capital at most $36+1+.001<42\le a$. This contradiction proves $u_G<43.26,\ u_B<42.10$.

## A finite recession forces the lower fixed stock

Suppose $u_B\le37.31$. After 110,000 G decisions and 1,000 B decisions, continue B. For $u_B\le36.80$, the current stock stays between 36.23 and 36.85. Otherwise it stays between 36.75 and 37.312. Write $l=36.85$ in the first case and $l=37.40$ in the second.

At any upper grid bound $k\in[l,43.64]$ the two successor ceilings before rounding are
$$
 .96608 k+.03392 l,\qquad .961k+.039(43.64).
$$
In B use $wu_B<l\le k$, the largest slope .966, and weighted arithmetic-geometric mean. In G use $wu_G<43.64$, the smallest slope and the same inequality. Each ceiling rounds up within the grid. The supersolution in ks_path/endpoint/pv.py thus bounds the first 2,000 terms of expected future earnings discounted by realized gross returns. All stocks in these terms are at most 43.64, hence gross returns exceed 1.006. After that the unrestricted return is above 1.002 and earnings below 4 by $K\le50.9$. The omitted tail is at most $2000/1.006^{2000}<.02$.

The maximum discounted sum $J$ is below $278.242+.02<300$. For employed B at the lower grid index the bounds are $248.850014+.02$ and $254.530507+.02$, respectively. In each case $99y_B(K)-J>.1$ using the lower endpoint for wages. By the household budget bound, consumption is at most .01 times cash plus $.01J$. As $\rho_B(37.312)>1+\eta$ with $\eta=1/20000$, saving is at least $(1+\eta)x+.001$ if employed and at least $(1+\eta)x-3$ for all households.

Keep a cohort employed through $n=252000$ B decisions. Its mass is at least $.9(43/45)^n>.9\,2^{-16800}$ since $(43/45)^{15}>1/2$. Each member reaches more than two million units by $.001(2^{18}-1)/\eta>2000000$ and $(1+\eta)^{14000}>2$. Thereafter saving exceeds $(1+1/21000)x$ whatever the job status. Each further 15,000 decisions more than doubles wealth. After 16,800 such blocks this cohort alone violates the aggregate ceiling. Hence $u_B>37.31$.

## The remaining centers

After 110,000 G decisions, $37.304\le K\le43.55$. Both displaced centers for each regime lie in this interval, so it is preserved on every tested continuation from this node. Exactly as in the high-stock test, valid successor floors are
$$
 37.22^{.039}K^{.961},\qquad 42.08^{.034}\min(K,42.08)^{.966}.
$$
Take 6,501 more G decisions followed by 3,000 B decisions. All G stocks on the main word exceed 42.2. For each decision the next 1,400 steps of the cash lower-bound induction are valid on all branches by the tested words. Thus ks_path/run/terminal.py and the terminal-mean argument in ks_path/runs.md apply. They give final mean assets at most $34.290828+.050595(43.55)=36.49424025<37.304$, a contradiction.

The longest required test uses at most $110000+1000+\max(10^7,252000+16800\cdot15000,9501)+2000+2<H$ decisions. This proves the claim. Run python3 ix_finite/check.py for the new rational bridges. The old certificates are reproduced by the scripts in ks_path/order, ks_path/endpoint and ks_path/run, with support bounds as in ks_path/forecast. This finite word proof assumes a stationary equilibrium and does not impose a deterministic truncation on its household problems.
