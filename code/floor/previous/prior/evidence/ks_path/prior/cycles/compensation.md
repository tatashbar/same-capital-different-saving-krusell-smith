# Exact compensation of return products at a critical fixed stock

This supplement gives a further necessary condition under the nonexpansion hypothesis on an arbitrary stock support. It uses the preceding fixed-point reduction and R. It does not resolve the critical case on general disconnected support.

Write $b=k_*$ for the unique bad fixed stock, $f=f_B$, and $\rho_i(x)=\beta R_i(x)$. The conclusions of R imply that $f^n(x)\to b$ for every stock $x$ in the support $S$, and that the public support at $b$ in bad times has missing mean strictly greater than $1.5729$. Write $D(X)$ for this missing mean at a public state $X$. It evolves as $D'=\rho_i(x)D$ by the existence appendix. All arguments concern support states. Each of the two regime updates maps support into support.

**Claim.** For every finite forecast word $w$ starting at $b$, let $x$ be its terminal stock and $p_w$ its product of current discounted returns. Then
$$
 p_w\lim_{n\to\infty}\prod_{t=0}^{n-1}\rho_B(f^t(x))=1.
$$
Consequently any two words from $b$ arriving at the same stock have equal products. Every finite word returning a reachable stock to itself has product one. In addition to bounded products, exact compensation of any initial change is required.

## 1. One possible limiting population in an infinite bad past

Consider the fixed bad price tree at $b$. Its joblessness policy satisfies $s_U(a)<a$ at every $a>0$. Indeed $R_B(b)=1/\beta$, consumption at cash $R_B(b)a$ is at least $.01R_B(b)a$, and the inequality is strict. The strictness follows at 200 by R's critical test $s_U(200)\le200-2.33501824$. It extends below 200 by concavity of consumption through zero, and above 200 by the lower consumption slope $.01$. Thus unlimited successive joblessness at this stock drives every bounded asset to zero, by monotonicity and continuity. Each saving policy in assets at this stock is 1-Lipschitz.

A bi-infinite sequence of population laws following these same bad transitions at every date, with the prescribed employment marginals and means bounded by 400, has a unique possible law $\nu_*$ at date zero. Existence follows by taking a support point at $b$ in bad times, iterating bad updates and taking a weak limit of their empirical public laws. This gives an invariant public law by continuity. Its average population is invariant under the common household transition and has the required mean bound. Use it at every date for one bi-infinite sequence.

For uniqueness, compare any two such sequences from date $-N$ with identical employment states and identical future employment draws. Use the distance $\min(1,|a-\tilde a|)$, which never increases. If the two terminal laws differ, the expected distance at date zero is at least some $\epsilon>0$ for every coupling of this form. Otherwise a weakly convergent subsequence of couplings, tight by the fixed marginals, would give a diagonal coupling and equal laws. Hence the distance has expectation at least $\epsilon$ at every intermediate date. At any date choose $A=6400/\epsilon$. The probability that either asset exceeds $A$ is at most $\epsilon/8$ by the first moment bounds. The event that both are at most $A$ and their distance exceeds $\epsilon/2$ therefore has probability at least $\epsilon/4$.

After one step assets on this event are bounded by $A+4$. Choose a fixed number $L$ of subsequent unemployed decisions sufficient to drive both assets below $\epsilon/4$. The probability of these decisions conditional on the current pair is at least $(2/45)^L$. Thus in any block of $L+1$ steps the expected distance drops by at least $(\epsilon/4)^2(2/45)^L$. This is impossible for arbitrarily large $N$. It proves uniqueness.

## 2. Uniform integrability along a bounded-product bad run

Let a public support state in bad times have repeated bad partial products $P_n$, with $P_0=1$ and $\sup_n P_n<\infty$. Its stocks converge to $b$. If $\inf_nP_n=0$, choose successive record lows tending to zero. For each such endpoint $n$, $P_n/P_t\le1$ for $0\le t\le n$. The uniform integrability argument in Section 9 of the existence appendix applies to these endpoint populations, including when the initial support state has positive deficit. In detail, only finiteness of the initial population mean, convergence of prices, and the bound on $P_n/P_t$ are used in the weighted asset inequality and its exponential-tail estimate. The zero-deficit premise is used there only after uniform integrability has been established. Here the endpoint deficits $P_nD(X)$ tend to zero, so a limiting support state would have full mean at $b$, impossible.

Thus $\inf_n P_n>0$. Now $P_n/P_t$ is uniformly bounded for all $0\le t\le n$, and the same argument gives uniform integrability at every endpoint. In particular this holds for every repeated bad run starting at $b$.

## 3. Identifying the limit and the product

Take any subsequence of endpoints tending to infinite time. Extract a further subsequence converging simultaneously at every fixed positive and negative time displacement, using compactness of public support. All stocks of this limit sequence equal $b$, with the fixed bad price tree there by exact continuous forecasting. Hence its date-zero population is $\nu_*$ by Section 1. By uniform integrability its mean equals the limit of the endpoint means. Therefore along the full run the endpoint deficits converge to
$$
 d_* = b-\int a\,d\nu_* > 1.5729.
$$
The strict bound follows, for example, by applying R's critical test to the invariant population of Section 1. At $b$ itself all these multipliers equal one, so every bad support state there has precisely this deficit.

Begin with a support state in bad times at $b$. Prepend one bad transition at $b$, which costs factor one and allows the next regime to be chosen freely. Follow any word $w$ and choose bad at its terminal stock. Its new deficit is $d_*p_w>0$. Since deficits are bounded by 400 along all subsequent transitions, the ensuing bad partial products are bounded above. Sections 2 and 3 show that their limit is $d_* /(d_* p_w)=1/p_w$. This proves the claim. Applying it to a word and to the same word extended by a loop gives the loop condition, with no probability assigned to any infinite string.
