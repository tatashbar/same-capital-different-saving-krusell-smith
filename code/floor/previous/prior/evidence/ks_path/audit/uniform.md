# A positive uniform error for nonexpansion and slightly larger slopes

This consequence uses the stationary exclusion of exact nonexpansive pairs in levels, including on disconnected supports. It gives an error floor without a numerical value. It does not establish a simulation-scale bound.

## Claim

For the quarterly log economy in the existence appendix, there are $\eta>0$ and $\epsilon>0$ such that in every stationary sequential equilibrium and for every pair of level forecasts satisfying
$$
 |f_i(x)-f_i(y)|\le(1+\eta)|x-y|
$$
on the capital support, the stationary mean absolute one-quarter error obeys
$$
 \mathbb E|K_{t+1}-f_{i_t}(K_t)|\ge\epsilon .
$$
The forecasts can be different across equilibria and can reverse order. The same lower bound applies to the root mean square error and the essential maximum error. For relative errors with actual next capital as denominator use $\epsilon/120$. The constants are common to all equilibria. There is also an almost sure lower bound on long-run sample error, even for rules fitted after seeing each sample.

We assume finite-value household optimization, a positive finite mean, no borrowing or unemployment benefits, exact conditional population flows and only the specified future productivity innovations. The public state can include a continuation price tree. Stationarity need not imply ergodicity.

## A compact space common to all equilibria

Use the public states $X=(i,\mu,\kappa)$ of Sections 4–6 of the existence appendix. Capital labels $\kappa_w$ at every finite continuation word are in $I=[36.23,120]$ by the stationary bounds, taking a common full-probability set over all finite descendants. Write $k$ for the current label and $q$ for the two identical immediate child labels. Use weak convergence of the population $\mu$ on nonnegative assets and employment, and coordinatewise convergence of the labels. Prescribe the employment shares for $i$ and allow $\int a\,d\mu\le k$. The resulting space is compact by the common first-moment bound and lower semicontinuity of the mean.

Take the closure $E$ of the union over **all** stationary equilibria of their full-probability sets of valid states with all finite continuations valid. It is enough to use the union of their supports, which gives the same closure if the full-probability sets are chosen inside those supports. Each update $U_j$ pushes the population by optimal saving and the conditional employment probabilities and shifts to the subtree for shock $j$. The continuity argument of the existence appendix is uniform on the common price box and applies to this union. In particular the updates stay in $E$, and $Ph(X)=\sum_jQ_{ij}h(U_jX)$ is continuous whenever $h$ is. Probability laws on $E$ are weakly compact, and the equations $\int(Ph-h)=0$ for every continuous $h$ define a closed set of invariant laws.

## Why the limit laws still clear markets

A bounded first moment alone would not justify passing to market clearing. Write $D(X)=k-\int a\,d\mu$ and $\rho(X)=.99R_i(k)$. For clarity, the argument in the existence appendix works on the common closure as follows.

1. Uniformly over the bounded price trees, $s_e(a)-\rho(X)a=o(a)$ as $a\to\infty$. Indeed at initial cash $x$ the finite budget and iterated Euler estimate of Section 5 bounds $c(x)$ below by $.01x$ and above by
$$
 \frac{.01}{1-.99^T}\left(x+y_{\max}\sum_{r=1}^{T-1}.975^{-r}\right).
$$
First send cash to infinity for fixed $T$, then send $T$ to infinity. Thus the integrated saving residual is continuous, by using a continuous cutoff and bounding the tail integral by an arbitrarily small constant times 120. At actual states this integral equals $q-\rho(X)k$. The continuous identity extends to $E$, so for either child
$$
 D(U_jX)=\rho(X)D(X).
$$

2. Under **any** invariant law on $E$, sampling a household conditionally from $\mu$ yields a stationary joint household law by the update formulas. Unemployment persists with conditional probability at most $3/4$. Employment supplies strictly positive cash bounded below by $y_{\min}$. Saving is at least $.02$ times cash by unemployment risk, and consumption at least $.01$ times cash. Thus the mass consuming below $.01y_{\min}(.02\cdot.975)^n$ is at most $(3/4)^{n-1}$ in the joint law. This implies positive cash almost surely and integrability of the negative part of log consumption. The positive part is integrable by the cash bound and the first-moment bound. The same reasoning applies to any invariant law obtained by conditioning on an invariant public event.

3. At positive cash Euler gives $1/c=\mathbb E[\rho(X')/c'\mid X,a,e]$. Within either aggregate child both employment outcomes have positive probability at the same inherited assets. Employed consumption strictly exceeds unemployed consumption by at least $.01 y_j(q)$ by the ordering and cash-slope results of the existence appendix. Strict Jensen for the logarithm, followed by integration and stationarity of the joint household law, gives $\int\log\rho<0$.

4. The event $D>0$ is preserved exactly by each update, so positive probability of that event would give another invariant law by conditioning. Under this law $\log D$ is finite. Clip it to $[-n,n]$. Expected change in the clipped value is zero, and its absolute change is bounded by $|\log\rho|$ by step 1. Dominated convergence gives zero expected $\log\rho$, contrary to step 3. Therefore $D=0$ almost surely for every invariant law.

All finite descendants satisfy clearing and positive household cash almost surely by countability and positive shock probabilities. Optimal policy continuity and the finite-value results from the existence appendix apply on these trees. Thus every invariant law used here is an admissible stationary equilibrium. This resolves the missing-mean issue before invoking the exact exclusion.

## Using the exclusion

One must still handle possible deficits at individual support points of probability zero. The gap argument in the prior cycles appendix uses the deficit recursion explicitly for its two-cycle comparisons. At a fixed stock with $\rho<1$ lift the constant past by compactness. The current deficit is bounded by $120\rho^n$ for every $n$. At a fixed stock with $\rho>1$ use the same bound in the forward direction, $D\le120\rho^{-n}$. The invariant fixed-stock populations needed by R are then justified by the household appendix's averaging argument. At $\rho=1$ neither bound applies. The wide test rules out $m\ge37.385$ by a finite word from actual histories, where markets clear at every finite descendant. It does not require the fixed-stock population at the critical point.

Equivalently, even at a support point with deficit $D$, the missing terminal wealth over a finite word is $D$ times the product of the successive $\rho$ values, at most $sD$ for the backwards slope bound $s$. Adding this to the terminal mean bound from the population yields the same estimate using $s(\int a\,d\mu+D)=sk$. The word must satisfy the stock bounds of that test. The conditioning and compactness argument does not posit uniform integrability across all public histories.

## Uniformity over the forecasts

Suppose the claim fails. For each $n$ take an equilibrium law $\nu_n$ and a pair with Lipschitz constant at most $1+1/n$ and mean absolute error below $1/n$. Extend each rule to $I$ by linear interpolation over gaps and constant continuation at the ends. This preserves the Lipschitz constant. Clip outputs to $I$, which cannot increase errors because $q\in I$.

Pass to a subsequence with weakly converging invariant laws and uniformly converging rules by compactness and Arzelà–Ascoli. The limit rules are nonexpansive. The loss $|q-f_i(k)|$ is continuous in $X$ on $E$, and replacing a rule by its uniform limit changes that loss uniformly by at most the sup-norm difference. Hence the limit law has zero mean absolute error for the limit pair. The law is an equilibrium by the preceding argument. This contradicts the exact nonexpansive exclusion. The asserted $\eta,\epsilon$ follow. This is an existence statement and does not identify how large either can be.

## Long-run sample version

Fix any stationary equilibrium. Almost surely every subsequential weak limit of the empirical public-state laws is invariant, by Section 7 of the existence appendix. Indeed for each continuous test function on $E$, the bounded differences $h(X_{t+1})-Ph(X_t)$ have conditional mean zero. Their averages vanish almost surely by the square-subsequence variance argument there. Intersect probability-one events for a countable uniformly dense family and telescope the first and last terms. This event is independent of which forecasts are fitted.

For each sample length $N$ allow a newly chosen pair $f^{(N)}$ with the same Lipschitz bound $1+\eta$ on the observed stock set, applied to the whole sample. Extend and clip as above. If the liminf of the sample mean absolute errors were below $\epsilon$, take a subsequence with errors bounded below $\epsilon$ by a fixed positive margin. Extract further subsequences of the empirical laws and the clipped pairs by compactness. Their limit would have mean absolute error below $\epsilon$ under an invariant law, which is impossible. Thus
$$
 \liminf_{N\to\infty}\frac1N\sum_{t=0}^{N-1}
   |K_{t+1}-f^{(N)}_{i_t}(K_t)|\ \ge\ \epsilon
 \qquad\text{almost surely}.
$$
The same argument covers a separate observed stock set in each regime, extending an empty set by a constant. The rules may be re-estimated between sample sizes. A different pair at every date within one sample is outside this assertion. The sample root mean square bound follows by Cauchy–Schwarz.
