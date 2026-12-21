# Existence and wealth tails in the log economy

This appendix addresses A10, B14 and B15 analytically. No floating-point calculation enters the proofs. The stationary conclusion is a strictly stationary sequential equilibrium. Its inherited public state includes the population and the continuation capital tree. Future innovations consist solely of the prescribed productivity shock. The proof does not establish uniqueness given the population alone or measurability solely from the infinite past of productivity.

## 1. Model and admissibility

Use $i=B,G$ and $e=0,1$ for aggregate productivity and employment. Set $\beta=99/100$, $d=39/40$, $\alpha=9/25$, $z=(99/100,101/100)$ and $L=(1,16/15)$. Employed fractions are $9/10,24/25$. For capital $k>0$,
$$
Y_i=z_i k^\alpha L_i^{1-\alpha},\quad F_i=dk+Y_i,\quad R_i=d+\alpha Y_i/k,\quad y_i=(32/45)Y_i/L_i.
$$
In order $B0,B1,G0,G1$ the joint transition matrix is
$$
P=\frac{1}{11520}
\begin{pmatrix}
6048&4032&360&1080\\
448&9632&24&1416\\
1080&360&3360&6720\\
105&1335&280&9800
\end{pmatrix}.
$$
Aggregate transition $Q_{ij}$ has probability $7/8$ for staying and $1/8$ for switching. Given $i,j$, employment transitions are $T^{ij}_{ee'}=P_{ie,je'}/Q_{ij}$. These flows apply after every personal history. They send the prescribed current employment shares into tomorrow's. The conditional unemployment probabilities in order of parent employment $0,1$ are
$$
BB:(3/5,2/45),\quad BG:(1/4,1/60),\quad
GB:(3/4,7/96),\quad GG:(1/3,1/36).
$$
Each lies between $1/60$ and $3/4$. Summing over aggregate transitions gives unemployment probability above $3/100$ in every joint state.

Consumption and next assets obey $c+s=x=R_i(k)a+ey_i(k)$, with $s\ge0$ chosen before the next shock. Total labor income is $(1-\alpha)Y_i$ and capital income including undepreciated capital is $dk+\alpha Y_i$, so total cash is $F_i(k)$ when mean assets equal $k$.

**Sequential existence theorem.** Every law of $(a,e)$ with nonnegative assets, finite strictly positive mean, prescribed employment shares and positive cash almost everywhere admits a sequential equilibrium with finite individual utility. No density, bounded support or independence is needed.

Positive mass at $(a,e)=(0,0)$ forces zero consumption there. Finite log utility is then impossible. At zero aggregate capital the stated gross return is undefined. An employed household with zero assets is admissible. Individual finite utility does not imply finite population-average welfare if initial log cash has infinite negative integral.

## 2. Households on a bounded positive price tree

Fix bounds $0<l<H<\infty$ on aggregate capital. Prices vary continuously in stocks and are uniformly bounded, with gross return at least $d$ and employed income bounded away from zero. Terminate the household problem at $N$ with consumption $x$ and value $\log x$. At a nonterminal date, assume the child policies $c_j$ are continuous increasing in cash with zero extension at zero, and the child value derivative is $1/c_j$. The objective derivative in saving is
$$
-1/(x-s)+\beta\sum_j P_{vj}R_j/c_j(R_js+e_jy_j).
$$
Here $v,j$ are parent and child joint states. This is strictly decreasing, tends to positive infinity at zero by unemployment risk, and tends to negative infinity as $s\to x$. The optimizer is unique. It satisfies
$$
J_v(s)=\left(\beta\sum_jP_{vj}\frac{R_j}{c_j(R_js+e_jy_j)}\right)^{-1},
\qquad x=s+J_v(s),\qquad c_v(x)=J_v(s).
$$
The root varies continuously with cash and prices by continuity and strict increase of $s+J_v(s)$, extended at zero. The envelope derivative in cash is $1/c_v(x)$, completing the value derivative induction. Saving and consumption increase with cash and sum to cash, so both are 1-Lipschitz.

The harmonic mean $(\sum_j p_j/u_j)^{-1}$ equals the minimum of $\sum_j b_j^2u_j/p_j$ over $\sum_j b_j=1$ by Cauchy–Schwarz, with equality for $b_j$ proportional to $p_j/u_j$. Thus it is concave and increasing. Inductively $J_v$ is concave and increasing, making the inverse of $s+J_v(s)$ convex. Subtracting this inverse from cash gives concave consumption. If child consumption exceeds or equals $.01$ times cash, $J_v(s)\ge .01s/\beta$, hence $c\ge .01x$. The terminal date satisfies the induction base. Concavity above this line on the whole ray gives every secant slope at least $.01$, by taking a comparison secant to infinity. On unemployment child consumption is at most $R_js$, so $1/c\ge .03\beta/s$ and $s\ge .03\beta x/(1+.03\beta)\ge .02x$ at every nonterminal date. Finally $c_{i1}(x)\ge c_{i0}(x)$ at common cash. Equality holds at the terminal date. The better employment transition of employed parents, the inductive child ordering and the extra income when employed give $J_{i1}(s)\ge J_{i0}(s)$, which gives the claimed order by inversion.

Consider finite trees with horizons tending to infinity and stocks converging at each finite node. Extract one diagonal subsequence of policies converging at all rational cash levels and finite nodes. The Lipschitz bound extends convergence locally uniformly to all cash levels. Euler equations and budgets pass to the limit at positive cash. Every resulting plan satisfies $x_t\ge x_0(.02d)^t$, while $x_{t+1}\le R_{\max}x_t+y_{\max}$ gives an exponential upper bound. Thus discounted absolute log consumption is summable along the limit plan. Positive parts are summable along every feasible comparison.

For an alternative with positive consumption put $\Delta s_t=s_t-\widetilde s_t$, $\Delta s_{-1}=0$. Concavity of log and Euler give
$$
\begin{aligned}
\mathbb E\sum_{t=0}^N\beta^t(\log\widetilde c_t-\log c_t)
&\le\mathbb E\sum_{t=0}^N\beta^t(\Delta s_t-R_t\Delta s_{t-1})/c_t\\
&=\beta^N\mathbb E[\Delta s_N/c_N]\le99\beta^N .
\end{aligned}
$$
Cancellation uses that $\Delta s_{t-1}$ precedes the period $t$ shocks. Passing to infinity proves optimality even if the comparison has infinite negative utility. Strict concavity and positive finite path probabilities give uniqueness. Thus convergence holds without subsequences. Applying the same subsequence proof to infinite optimal policies proves continuity under pointwise convergence of capital trees, locally uniformly in cash. The zero-cash extension serves only for taking limits.

## 3. Market clearing from any admissible initial law

Let $\mu_0$ be the initial distribution and $k_0=\int a\,d\mu_0$. Take $l=\min(k_0,10^{-4})$ and $H=\max(k_0,400)$. The increasing maps $.02F_B(k),F_G(k)$ have decreasing ratios to $k$. At $10^{-4}$ bad output exceeds $.99(10^{-4})^{1/2}=.0099$. At 400 good output is below $(101/100)(16/15)9<10$ since $400^9<9^{25}$. Hence $.02F_B(l)>l$ and $F_G(H)<H$.

For finite terminal date $N$, assign one guessed next stock in $[l,H]$ to each aggregate node before $N$. Both child regimes inherit this same stock. Compute optimal household policies at the guesses. Move the distribution forward by deterministic saving and the conditional employment transitions. Replace each guess by the corresponding mean saving clipped to $[l,H]$. This is a continuous self-map of a finite box. Indeed along each fixed finite history, savings are continuous in guesses and at depth $t$ bounded by $C_t(1+a_0)$ independently of guesses, by iterating the affine cash upper bound. The envelope is integrable and there are finitely many personal histories to each depth. Dominated convergence gives continuity of each mean.

Brouwer's theorem gives a fixed point. At the root mean assets equal assigned capital. Whenever this is true at a nonterminal node, total cash is $F_i(k)$, so mean saving lies in $[.02F_B(l),F_G(H)]\subset[l,H]$. Clipping is inactive and both children have assigned stocks equal to actual mean assets. Induction proves this throughout the tree.

Take a diagonal subsequence of capital guesses as $N\to\infty$ converging at each finite node. Section 2 gives policy convergence for every initial asset and personal history. The same integrable envelope $C_t(1+a_0)$ passes every fixed-node mean to the limit. This proves market clearing, exact employment flows and optimality on the limiting infinite tree, establishing the theorem.

Conversely every finite-value equilibrium has an interior Euler equation, by varying saving and offsetting next consumption in every child, holding later assets fixed. Zero saving is excluded by unemployment risk. The unemployment estimate therefore gives $.02F_B(K)\le K'\le F_G(K)$, so every such equilibrium stays in $[l,H]$ and Section 2 applies. Each path enters $[10^{-4},400]$ in finite time by comparison with iterates of the deterministic lower and upper maps. For example below the lower endpoint the lower map multiplies capital by at least its endpoint ratio, strictly over one. The upper comparison works with ratio strictly below one. The smaller interval is absorbing, so every stationary law with finite positive capital lies there almost surely.

## 4. Compactifying the public state

**Stationary existence theorem.** The time-averaged state laws of any sequential equilibrium above have weakly convergent subsequences. Each such limit defines a strictly stationary sequential competitive equilibrium in the public state space described next.

Record a state $X=(i,\mu,\kappa)$, with current regime, population on $[0,\infty)\times\{0,1\}$ and capital labels $\kappa_w$ for every finite binary continuation word $w$, including the empty word with stock $k$. The two child labels agree at each parent. Use weak convergence of populations and coordinatewise convergence of labels in $[l,H]$. Require the prescribed employment shares and $\int a\,d\mu\le k$. This is a compact metric space. The tree box is countable and compact, the populations are uniformly tight by Markov's inequality $H/A$ above $A$, and the mean inequality passes to limits by truncation at every finite level followed by monotone convergence. Tightness gives subsequential compactness by the weak compactness theorem for probability measures on a complete separable metric space.

On this space the formal update for shock $j$ shifts to the corresponding subtree and pushes the population by optimal saving and $T^{ij}$. This update is continuous into the ambient space of probabilities and bounded labels. For bounded continuous test functions, truncate the asset domain using tightness. On the resulting compact domain the saving functions converge uniformly by Section 2, so the compositions converge uniformly, and weak convergence handles the limiting test function. All components are therefore continuous. Restrict now to the closure $E$ of all nodes of the initial equilibrium tree. Each update maps $E$ into itself by continuity. Both shocks have positive probability. The Markov operator $Qh(X)=\sum_jQ_{ij}h(X'_j)$ thus maps continuous functions on $E$ to continuous functions.

Let $\nu_n=n^{-1}\sum_{t=0}^{n-1}\mathcal L(X_t)$. Compactness gives weak limit points. For continuous $h$,
$$
\int (Qh-h)\,d\nu_n=(\mathbb Eh(X_n)-\mathbb Eh(X_0))/n\longrightarrow0 .
$$
Hence every limit $\nu$ is invariant. The only remaining obstacles to interpreting this law as an equilibrium are loss of the mean and zero cash. We resolve both below.

## 5. An exact equation for a missing first moment

Set $D(X)=k-\int a\,d\mu\ge0$, $\rho(X)=\beta R_i(k)$. We prove on the entire closure $E$ that
$$
D(X'_j)=\rho(X)D(X)\quad\text{for each shock }j.
$$
The key estimate is $s_e(a)=\rho(X)a+o(a)$ uniformly over bounded positive capital trees. Write $B_t=(R_1\cdots R_t)^{-1}$ and $B_0=1$. At positive cash $x$, iterated Euler gives $\mathbb E[(B_tc_t)^{-1}]=\beta^{-t}/c_0$. Jensen gives $\mathbb E[B_tc_t]\ge\beta^tc_0$. Multiplying each budget by $B_t$, summing from 0 through $T-1$ and discarding nonnegative terminal assets gives
$$
.01x\le c_0\le\frac{1-\beta}{1-\beta^T}
\left(x+y_{\max}\sum_{t=1}^{T-1}d^{-t}\right).
$$
First take the upper limit of $c_0/x$ at infinite cash for each fixed $T$, then let $T\to\infty$. This proves uniform convergence to $.01$. The saving estimate follows since cash is $R_i a+ey_i$ with bounded positive returns and bounded wages.

Thus the integral of $s_e(a)-\rho(X)a$ is continuous on $E$. Above a sufficiently high cutoff its absolute integral is at most $\epsilon H$ for every label and population. On the bounded part use a continuous cutoff and Section 2. At actual nodes this integral equals $k'-\rho(X)k$ by market clearing. Both sides are continuous, so the identity holds on $E$. Since the next mean of assets is the integral of saving, rearranging proves the displayed equation.

## 6. Strictly negative log growth and market clearing

Under any invariant law of this update, including laws with a potential missing mean, conditionally sample a household from $\mu$ and update it by the given flows. Its joint law with $X$ is stationary because each child population is exactly the corresponding pushed-forward distribution. The conditional probabilities of unemployment are at most $3/4$, so the chance that the last $n$ dates were all unemployed is at most $(3/4)^{n-1}$. This bound holds in each cross-section along a fixed aggregate path of length $n$ by exact conditional flows.

At a date of employment cash is at least $y_{\min}>0$. After $r$ more dates it is at least $y_{\min}(.02d)^r$. Thus the cross-sectional share consuming less than $.01y_{\min}(.02d)^n$ is at most $(3/4)^{n-1}$ almost surely for each $n\ge1$. This follows by starting the invariant law $n$ dates earlier and applying the conditional flow bound. Taking the countable intersection gives positive cash almost everywhere and an integrable negative part of log consumption, uniformly over almost all states. For example, apart from the first $|\log(.01y_{\min})|+|\log(.02d)|$ units, sum the tail probabilities at intervals of length $|\log(.02d)|$. The positive part is bounded in cross-sectional mean by $R_{\max}H+y_{\max}$. Thus $U(X)=\int\log c\,d\mu$ is essentially bounded.

Household Euler and strict concavity of log imply
$$
-\log c=\log\mathbb E[\rho(X')/c'\mid X,a,e]
>\mathbb E[\log\rho(X')-\log c'\mid X,a,e].
$$
Indeed for either aggregate child both employment outcomes have positive probability and the same inherited assets. Employed child consumption exceeds unemployed child consumption by at least $.01 y_j(k')$ by Section 2. The corresponding inputs to the logarithm differ strictly. Integrating over the stationary household law yields
$$
                         \int \log\rho\,d\nu<0.
$$

The same strict inequality holds under every invariant law supported on $E$. Since $\rho>0$, the event $D>0$ is preserved exactly under both updates and so is its complement. If it has positive stationary probability, conditioning on it produces another invariant law with the same transitions. Under this law $\log D$ is finite, though possibly not integrable. Clip $\log D$ to $[-n,n]$ and subtract current clipped value from next. The expectation of this difference is zero by invariance. Its absolute value is at most $|\log\rho|$, bounded on the capital box, by the identity in Section 5 and the 1-Lipschitz clipping map. Dominated convergence gives $\int\log\rho=0$ under the conditional law, a contradiction. Therefore $D=0$ almost surely.

The invariant law now has exact mean capital, positive cash almost everywhere and optimal policies on the prescribed trees. Both updates preserve these properties at almost every state and all its finite descendants by stationarity, positive shock probabilities and countability. Starting in this invariant law gives the asserted stationary equilibrium. The continuation tree consists of contingent prices for all shock paths, without revealing future shock realizations.

## 7. From stationary exclusions to paths

Fix an admissible initial population and any sequential equilibrium. Almost surely every weak limit of its empirical public-state distributions is invariant. To verify this for a continuous $h$ on $E$, put $Z_{t+1}=h(X_{t+1})-Qh(X_t)$. The $Z_{t+1}$ have zero conditional mean and are bounded by $2\|h\|_\infty$. Cross terms have zero expectation by conditioning on the earlier history, so the variance of the sum through $n$ is at most $4n\|h\|_\infty^2$. Chebyshev's inequality on $n=r^2$, followed by summability in $r$ and Borel–Cantelli, gives almost sure convergence of its average to zero along squares. The at most $2r+1$ bounded extra terms between squares prove convergence at all dates. By telescoping, the averages of $Qh-h$ go to zero. Take a countable uniformly dense set of continuous test functions on the compact metric space $E$ and intersect the corresponding probability-one events. Uniform approximation extends the conclusion to all continuous tests simultaneously. Compactness and continuity give the claim.

For a continuous forecast pair $f=(f_B,f_G)$ on the stock box, loss $(k'-f_i(k))^2$ is continuous on $E$. Invariant measures on $E$ form a nonempty compact set. If no stationary equilibrium permits this exact pair, the minimum integrated loss across these measures is strictly positive. The lower limit of realized time-average loss is at least that minimum almost surely. Otherwise a subsequence with smaller limiting loss has a further convergent empirical subsequence, giving an invariant measure with smaller loss. The same argument applies to expected time averages. This gives no explicit numerical size. For a uniformly bounded equicontinuous family the conclusion is uniform if every pair in its uniform closure is excluded, by joint compactness. This applies in particular to a fixed Lipschitz bound below one after clipping predictions to the stock box.

For a nondecreasing pair with jumps, exactness on a realized trajectory puts the empirical triples $(K,i,K')$ into the closed graphs obtained by adjoining all limits at jumps. Each graph preserves order between distinct inputs. Only countably many inputs have a nontrivial vertical fiber since their interiors are disjoint in the output axis. An atomless stationary limiting capital law thus gives an exact nondecreasing pair by selecting values in these fibers. Without atomlessness or another argument controlling the fibers the continuous-path proof alone cannot be invoked for jumps.

## 8. What stationarity controls about very large fortunes

### A history-dependent ceiling

Use a two-sided stationary realization, obtained by shifting stationary finite-dimensional laws consistently to integer dates. Along this process averages of $\log\rho$ over dates $-n,\ldots,-1$ have strictly negative upper limit almost surely. To see this, take $E$ to be the compact support of stationary public states. Section 5 still applies since this is the closure of genuine equilibrium histories. Section 6 shows every invariant measure on $E$ gives a strictly negative integral of $\log\rho$. The maximum of this continuous integral on the compact invariant set is therefore strictly negative. The empirical proof of Section 7 works over $-n,\ldots,-1$ as each block has the same variance estimate and the added terms between square lengths are bounded.

Consequently $\prod_{j=1}^n\rho_{-j}$ decays exponentially almost surely. By $s\le\beta x$ each household obeys
$$
 a_0\le a_{-n}\prod_{j=1}^n\rho_{-j}
  +\beta y_{\max}\sum_{r=0}^{n-1}\prod_{j=1}^{r}\rho_{-j}.
$$
The empty product is one. The infinite version of the sum multiplied by $\beta y_{\max}$ is a finite history-dependent number $A$. For each $n$, integrate the excess $(a_0-A)_+$ along household flows for this fixed aggregate history. It is bounded by $400\prod_{j=1}^n\rho_{-j}$ since the starting mean is at most 400. Taking $n\to\infty$ proves that the current cross-section is supported on $[0,A]$ for almost every history. This applies to any stationary equilibrium of the notes by including the public continuation tree as a state coordinate, since all future aggregate uncertainty comes from productivity.

### Mean tails versus worst-history tails

For a stationary law $\nu$ the averaged integral $\int\!\int a\,1_{\{a>T\}}\,d\mu\,d\nu$ tends to zero by integrability of the joint law. A random finite ceiling need not have finite essential supremum. At rare histories the partial products in the formula for $A$ need not decay at a common rate. The preceding argument does not establish uniform integrability across the stationary support.

The essential supremum over histories of the cross-sectional tail integral tends to zero if and only if $D=0$ at every point of the compact public-state support. Indeed, if $D=0$ on the support, the continuous functions $k-\int\min(a,T)\,d\mu$ decrease to zero there, uniformly by compactness and monotonicity. For $a>2T$ we have $a\le2(a-T)_+$, giving the required uniform tail bound. Conversely, an almost sure bound on the continuous truncated excess $k-\int\min(a,T)\,d\mu$ holds on the whole support by continuity. If the essential supremum of asset tails vanishes, so do these bounds because the excess is bounded above by the tail on actual states.

Each support point admits an infinite backward chain of support points, since the support is the union of its two compact child images. Iterating Section 5 along any such chain gives
$$
D(X_0)\le400\prod_{j=1}^n\rho(X_{-j}).
$$
Thus a single backward chain ending at that particular public state with products tending to zero suffices. A backward chain of capital values alone can produce a public state with that capital and zero missing mean, even when it does not end at a previously chosen public state. If capital follows continuous exact forecasts, both regimes have the same capital support by predetermination and positive transition probabilities. Choose an initial support state realizing the oldest stock and regime of each finite backward word, then follow the prescribed transitions. Extract a diagonal subsequence of the *whole* backward chains. Continuity of updates gives a genuine infinite chain ending at the desired capital and regime. The product argument then proves $D=0$ there. Convergence of terminal deficits to zero alone would be insufficient since $D$ is upper semicontinuous. This construction suffices at a capital where every limit population would otherwise have to lose a positive mean. It does not show that every stationary equilibrium has uniform tails over all histories.

## 9. A stronger return-product obstruction at the critical stock

This last result uses the exact critical-stock saving certificate from the reversals note. Suppose the bad stock map is continuous, all bad iterates in question approach its critical fixed point $b$ with $\rho_B(b)=1$, and every support state at $b$ in bad times loses a strictly positive mean. Suppose the bad fixed-stock saving policies for wealth 200 have offsets from 200 at most $-2.33501824$ and $.20538669$ for unemployed and employed households respectively, as in the note's high-minimum test. The price trees must converge to the fixed-stock continuation tree as the starting stocks converge, as happens under a continuous exact forecast pair on its support.

**Claim.** At every support state with $D=0$, along its repeated bad transitions the product $P_n=\prod_{t=0}^{n-1}\rho_B(K_t)$ must tend to positive infinity. Take the starting regime to be bad. The state need only belong to the public-state support. In particular a state with $D=0$ may be obtained from the backward-chain construction above.

If this fails, choose an unbounded subsequence of dates $n$ and a constant $V\ge1$ such that
$$
 w_t=P_n/P_t\le V,\qquad 0\le t\le n.
$$
For $\inf_tP_t=0$ take successive record lows. Otherwise take any bounded subsequence and divide its bound by the positive infimum. Let $z_t=w_t a_t$. The weights depend on the chosen endpoint but are deterministic conditional on the prescribed aggregate path.

By continuity at wealth 200 and the slope bound $\partial s/\partial a\le\rho_t$ in the sense of secants, there is a fixed date $T$ such that for all $t\ge T$,
$$
 s_{t,e}(a)\le \rho_t a+\xi_e\quad(a\ge200),\quad
 \xi=(-2.32,.22),\qquad |\rho_t-1|\le .001 .
$$
Indeed $s_{t,e}(200)-200\rho_t$ tends to the certified critical offset. At smaller assets the saving is below 201 by monotonicity and convergence at 200. Thus a small-asset step resets $z_{t+1}$ to at most $201V$. At large assets $z_{t+1}\le z_t+w_{t+1}\xi_{e_t}$ since $w_t=\rho_tw_{t+1}$. Using the last small-asset step, or starting at $T$ if there is none, gives
$$
 a_n\le V a_T+201V+\max_{T\le l\le n}\sum_{t=l}^{n-1}w_{t+1}\xi_{e_t}.
$$
The empty sum is zero. The law of $a_T$ has finite mean independent of $n$. We show the last maximum has a uniform exponential tail.

Along the fixed bad run the employment chain starts with stationary probabilities $(.1,.9)$, and is reversible because $.1(2/5)=.9(2/45)$. Its transition matrix $T_B$ has second eigenvalue $5/9$. Reverse the order, writing $Z_r=e_{n-1-r}$ and $v_r=w_{n-r}$, starting at $r=0$. Extend the reversed chain one additional step if needed. Then $0<v_r\le V$ and $|v_{r+1}-v_r|\le .001v_r$ over the required steps. The stationary mean of $\xi$ is $-.034$. The centered function $h=(9/4)(\xi+.034)$ satisfies $h-T_Bh=\xi+.034$ and $\|h\|_\infty<6$. Put
$$
 \eta_{r+1}=h(Z_{r+1})-(T_Bh)(Z_r).
$$
These have zero conditional mean and absolute value below 12. For every prefix of length $j$,
$$
\begin{aligned}
 \sum_{r<j}v_r\xi(Z_r)
 &= -.034\sum_{r<j}v_r
 +\sum_{r<j}v_r[h(Z_r)-h(Z_{r+1})]
 +\sum_{r<j}v_r\eta_{r+1}\\
 &\le12V+\sum_{r<j}v_r(\eta_{r+1}-.028).
\end{aligned}
$$
The two boundary terms cost at most $12V$ and the internal differences at most $.006\sum_{r<j}v_r$. Take $\lambda=1/(10000V)$. Since $|\lambda v_r\eta_{r+1}|<1$, the inequality $\exp(x)\le1+x+x^2$ on $[-1,1]$ gives
$$
 \mathbb E[\exp(\lambda v_r\eta_{r+1})\mid Z_0,\ldots,Z_r]
 \le\exp(144\lambda^2 v_r^2)\le\exp(.028\lambda v_r).
$$
Thus the exponential of the last sum times $\lambda$ is a nonnegative supermartingale starting at one. Stopping on its first crossing of $\exp(\lambda u)$ or at the endpoint gives a probability at most $\exp(-\lambda u)$ for the maximum weighted sum to exceed $12V+u$.

This proves uniform integrability of the endpoint assets on the chosen subsequence. Take a weakly convergent public-state subsequence. Its limiting stock is $b$. The means of endpoint assets equal the stocks by Section 5 since the starting state had $D=0$. Uniform integrability gives a limiting mean of $b$, contradicting the assumed positive deficit. The claim follows.

**Application.** No stock in the finite forward orbit of $b$ can have a cleared support state in bad times under these hypotheses, if the stock rules determine its continuation and all repeated bad paths tend to $b$. Indeed a support state with positive deficit at $b$ carries a positive deficit along every finite word. Insert a preliminary bad step at $b$ if needed and choose the final regime to be bad. Its bounded subsequent deficits bound all its subsequent return products by Section 5. These same products apply to any other state at the resulting stock and regime. In particular, if the forward orbit is dense, a relatively open nonempty high-stock subset covered by its own two images with both multipliers uniformly below one is impossible. Every point of such a subset would admit a cleared state by the backward-chain proof. This observation allows gaps elsewhere in the support.
