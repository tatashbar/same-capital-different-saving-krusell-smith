# Stationarity in the zero-benefit log model

## Scope and audit

The benchmark in ks_path/prior/existence/existence.md has a stationary sequential competitive equilibrium. The household population is a distribution and personal transitions are interpreted as exact conditional flows. Current productivity, the population and a tree of contingent capital levels are public. Tomorrow one of two subtrees is selected by the calibrated aggregate transition. The tree specifies both contingencies, so an agent does not learn which shock will occur. The result allows an inherited public state. It establishes neither a unique continuation chosen by the population alone nor a representation of that state as a function only of past productivity.

I checked Sections 1–6 of that appendix. The finite-utility restriction is essential. A positive mass with no job and zero assets has zero cash and cannot attain finite log utility. Initial admissibility requires prescribed employment fractions, nonnegative assets, a strictly positive finite mean and positive cash almost everywhere. Admissibility concerns individual utility, with no initial integrability assumption on population-average log cash. Starting at such a law gives an equilibrium path, which need not itself be stationary. The stationary claim concerns a suitable invariant initial law.

I found no gap in the earlier argument within this scope. In particular, weak convergence alone does not carry equality of first moments. Its Section 5 passes to the limit using the sublinear remainder in saving. The iterated Euler identity there uses inverse discounted consumption, and the expectation of the reciprocal is bounded below by the reciprocal of the expectation. This gives the stated upper bound on first consumption. In Section 6 the probability of $n$ consecutive unemployment dates conditional on any aggregate history is at most $(3/4)^{n-1}$. The resulting log-integrability estimate justifies strict Jensen. Conditioning on positive missing wealth preserves both transition probabilities by the exact deficit equation. Clipping the log of the deficit avoids assuming that logarithm integrable. These checks apply to the existence appendix. Any older review wording limiting a particular forecast exclusion to assumed stationarity does not negate this separate result.

Here is another proof. It needs only an upper bound on the growth of missing wealth and a bounded strictly concave function. It also supplies a common compact state space for all admissible starts after entry into a fixed capital interval.

## 1. Households without a terminal-value assumption

Use the prices and probabilities in Section 1 of the earlier appendix. Let $i$ index productivity, $e$ employment, $k$ capital, $R$ gross return, $y$ employed income, $x=Ra+ey$ cash, $s=x-c$ savings, $F_i(k)$ total resources and $\beta=.99$. For now all capital labels lie in a fixed positive compact interval $[l,H]$. The prices are bounded and continuous, $R\ge.975$, and employed pay has a positive lower bound.

Given a collection of next-period consumption functions $f_j$ over joint outcomes $j$ with probabilities $p_j$, update today's consumption by solving
$$
 J(s)=\left(\beta\sum_j p_j R_j/f_j(R_js+e_jy_j)\right)^{-1},
 \qquad s+J(s)=x,\qquad c(x)=J(s).
$$
Set $J(0)=0$, justified by positive unemployment risk. Apply this update simultaneously at every node and to both current types. Start one iteration sequence at $f(x)=.01x$ and another at $f(x)=x$. The update preserves order in the input functions, since a larger $J$ reduces the root $s$. It stays between these bounds. In fact $f_j\ge.01x$ implies $J(s)\ge.01s/\beta$, hence $c(x)\ge.01x$. The upper bound follows from the budget. On unemployment $f_j(R_js)\le R_js$, giving $J(s)\le s/(.03\beta)$ since the next unemployment probability exceeds .03 in every joint state. Thus $s\ge .02x$ for both sequences after one step.

The harmonic mean is increasing and concave, as its representation by the infimum of linear forms in the earlier appendix shows. Consequently $J$ is increasing and concave. Inverting $s+J(s)$ gives increasing convex savings and increasing concave consumption. Both have Lipschitz constant at most one because they sum to cash. At common cash employed consumption dominates unemployed consumption by induction, since conditional employment probabilities are higher in each next regime. This property is inherited at the limit. Also any concave consumption function bounded below by $.01x$ on the whole ray has every secant slope at least .01, by extending the right comparison secant to infinity.

The two sequences converge monotonically from below and above. At each node convergence is uniform on compact cash intervals by the common Lipschitz bound. Thus the limits satisfy the displayed recursion at each positive cash. Along either resulting plan $x_t\ge x_0(.02\cdot.975)^t$, while the cash upper recursion $x_{t+1}\le R_{\max}x_t+y_{\max}$ gives at most exponential growth for every feasible plan. The limits have finite expected discounted absolute log consumption at each positive starting cash. The positive parts are summable for all comparison plans.

For any comparison with positive consumption write $\Delta s=s-\widetilde s$. Log concavity and the recursion give
$$
 E\sum_{t=0}^n\beta^t(\log\widetilde c_t-\log c_t)
 \le E\sum_{t=0}^n\beta^t(\Delta s_t-R_t\Delta s_{t-1})/c_t
 =\beta^n E[\Delta s_n/c_n]\le99\beta^n.
$$
Here $\Delta s_{-1}=0$ and the preceding saving is known before the new shocks. Sending $n$ to infinity proves optimality. Strict concavity and positive probabilities of finite histories imply uniqueness, so the upper and lower limits coincide. Finite iterates are continuous in cash and capital-tree labels by continuity of the increasing-root problem. The two monotone sequences bracket the common limit, so that limit is jointly continuous by a finite-iterate sandwich at each point. In particular policies converge uniformly on compact cash domains as capital labels converge coordinatewise.

## 2. Clearing an infinite tree

Given initial mean $k_0$ take $l=\min(k_0,10^{-4})$, $H=\max(k_0,400)$. The maps $.02F_B$ and $F_G$ increase with declining ratio to capital. At $10^{-4}$ bad output exceeds .0099. At 400 good output is below 10 since $400^9<9^{25}$. Thus $.02F_B(l)>l$ and $F_G(H)<H$.

Use one free label in $[l,H]$ per node for the common stock both children inherit. Keep root capital fixed. Compute the infinite-horizon policies just constructed at the guessed prices. Starting from the given population use the savings and employment flows recursively, and send each label to mean saving at its node clipped to $[l,H]$. Every output coordinate is continuous. For a fixed finite history this follows by dominated convergence over initial assets and a finite sum over employment histories. The dominating bound is $C_t(1+a_0)$ from the uniform cash upper recursion.

Freeze all but the first $n$ labels in any enumeration at a fixed default level and solve the first $n$ fixed-point equations by Brouwer. A diagonally convergent subsequence solves every coordinate by continuity. From the root onward, if the mean equals the capital label then mean saving lies between $.02F_B(l)$ and $F_G(H)$, making clipping inactive. Induction clears the entire tree. This proves sequential existence with the stated initial scope.

Conversely any finite-value sequential equilibrium has interior one-step Euler equalities by perturbing saving and adjusting next consumption in all finitely many children. Zero saving would force zero consumption after unemployment. The same $.02x$ saving floor and the budget yield the aggregate comparisons above, so all labels lie in $[l,H]$. Moreover the box $[10^{-4},400]$ is absorbing and entered uniformly over shocks in finite time, since below or above it the corresponding lower or upper map has ratio bounded respectively above one or below one by a fixed margin. Under any stationary law the box therefore has full probability. On a bounded tree uniqueness from Section 1 applies to every finite-value optimum.

## 3. A compact space with a one-sided restriction

Fix the box $[10^{-4},400]$. Use states $X=(i,\mu,\kappa)$ with the prescribed employment shares, weak convergence of the population law, and coordinatewise convergence of the infinite capital tree. Impose equality of sibling stock labels, denote the root label by $k$ and write
$$
 D(X)=k-\int a\,d\mu,\qquad \rho(X)=\beta R_i(k).
$$
The formal update $U_j X$ moves to regime $j$, shifts the tree, and transports the population using optimal saving and the conditional employment law. It is defined without requiring market clearing. It is weakly continuous, since convergent population sequences are tight and saving functions converge uniformly on compact asset intervals. Apply bounded continuous tests and bound the omitted tail by their supremum times its probability. Both child populations have the same mean saving.

At every finite descendant, including the root, require
$$
 D(X)\ge0,\qquad D(U_jX)\le\rho(X)D(X).
$$
The first requirement is closed by truncating assets. It also gives uniform tightness by the mean bound 400. For the second, rearrange it as
$$
 k'-\rho(X) k\le\int [s_e(a)-\rho(X)a]\,d\mu .
$$
The integrand is continuous and uniformly bounded **above** by $\beta y_{\max}$ because $s\le\beta x$. Its integral is upper semicontinuous, being the decreasing limit of the continuous integrals obtained by truncating from below at $-n$. This proves closedness without a uniform bound on wealth tails. The countably many descendant conditions are closed by continuity of finite updates. The resulting set $E$ is compact metrizable by weak compactness of tight closed families of laws and compactness of the tree box. It is nonempty by Section 2 and preserved by each update.

The transition operator $Ph(X)=\sum_j Q_{ij}h(U_jX)$ preserves continuity. Time averages of the public-state laws therefore have subsequential weak limits, all invariant. Indeed the expectation of $Ph-h$ under a length-$n$ average is a telescoping boundary difference divided by $n$. This argument works in particular for any admissible equilibrium path after it enters the fixed box.

## 4. The missing-wealth test

Take any invariant measure on $E$ and conditionally draw a household from $\mu$. The joint state and household law is stationary because both child populations are exactly the transported laws. Cash is positive almost surely. Zero cash requires zero assets and no job, which in turn requires unemployment at every preceding date because positive cash gives strictly positive saving. The probability of $n$ consecutive jobless dates is at most $(3/4)^{n-1}$.

Along this household define the nonnegative finite random variable
$$
 Z=R_i(k)D(X)/c .
$$
The two deficit inequalities and individual Euler give
$$
 E[Z'\mid X,a,e]\le \beta R_i(k)D(X)\,E[R'/c'\mid X,a,e]
 =R_i(k)D(X)/c=Z .
$$
The conditional calculation is a finite sum at positive cash. No unconditional first moment of $Z$ is required. For $h(z)=z/(1+z)$ we have $E[h(Z')\mid X,a,e]\le h(Z)$. This inequality is strict if $D(X)>0$. Indeed, either the mean inequality is strict, or both child deficits equal $\rho(X)D(X)>0$. In the latter case the two employment outcomes at each child have the same assets and yield distinct consumption, differing by at least $.01y'$. Strict concavity of $h$ gives the claim.

Since $h$ is bounded, stationarity excludes strict decrease on a set of positive probability. Therefore $D=0$ almost surely. Almost every public state has exact market clearing and positive cash almost everywhere. By positive transition probabilities, stationarity and countability these conclusions hold throughout its finite descendants. Thus **every** invariant measure on this relaxed compact space defines a stationary sequential equilibrium. This is the independent step that prevents loss of mean assets when taking weak limits.

## 5. Why uniform stationary error bounds also apply from admissible starts

For any such equilibrium path in $E$, empirical measures have only invariant weak limit points almost surely. For continuous $h$, bounded martingale differences $h(X_{t+1})-Ph(X_t)$ have vanishing averages. For instance the variance of their partial sums is at most $4n\|h\|_\infty^2$. Chebyshev and summability along squares give convergence there, and boundedness fills the gaps. Apply this simultaneously to a countable uniformly dense family in $C(E)$, extend by uniform approximation, and telescope the endpoints. Compactness proves the assertion.

The next log capital is a continuous label on $E$. Therefore the squared log forecasting loss is jointly continuous on $E$ times any compact parameter box. In particular both slopes can range over $[.961,.966]$ independently and intercepts can first be clipped to $[-20,20]$ without increasing any error on the absorbing box, since $|\log K|<10$ there. If every stationary equilibrium satisfies a common lower RMSE bound for these rules, the almost sure liminf of the best empirical RMSE satisfies the same bound. Otherwise take a violating subsequence, then a convergent subsequence of coefficients and empirical measures. The limiting stationary law would violate the bound by joint continuity. The identical argument applies to averages of expected squared errors. A finite initial segment before entry into the box can be discarded for a lower bound by nonnegativity and the vanishing change of denominator. The argument also transfers upper bounds for a fixed continuous loss. It does not give an equilibrium selected uniquely from the initial population.
