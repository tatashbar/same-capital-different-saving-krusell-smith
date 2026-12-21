# Even a quantitative rare-event test can leave negligible RMSE

This variant keeps the resource identity, stock box, polynomial and one-quarter bounds, and strengthened harmonic inequality verified in ix_adversary. It also satisfies the upper bound on mean log stock from ix_moments and the **conclusion** of ix_finite, including its uniform conditional probability test. It does not supply household policies, market clearing from individual saving, or a counterexample in the economy.

Keep the two-sided chain and constants $r=47\cdot10^{-6}$, $z=3.762$, $d_B=.035$, $d_G=.038$, $\Delta=.005080$ as in ix_adversary. Let $m_t$ count consecutive G shocks immediately before $t$.

* If $m_t\ge400$, take $v_t=(-1)^{\lfloor(m_t-400)/1400\rfloor}$.
* Otherwise call $a<t$ eligible if some $n\ge400$ consecutive B shocks end at $a$ and $t-a\le2n$. If any are eligible use the earliest such $a$. Look back to the start of that B run. Take $v_t=+1$ if the immediately preceding G run had odd length, and $-1$ otherwise.
* In every other case $v_t=0$.

Put $e_t=(r/128)\sum_{j=0}^{127}v_{t-j}$. These variables depend only on past regimes. Almost surely all inspected runs are finite and only finitely many endpoints qualify. Indeed
$$
 P(v_t\ne0)\le(7/8)^{399}+2(7/8)^{399}(8\cdot400+56)<10^{-18}
$$
by the endpoint count in ix_adversary.

The conditional stock equations with this error have the same bounded stationary construction. All economic inequality checks there apply since $|e_t|\le r$ and $|e_{t+1}-e_t|\le 2r/128$. By the triangle inequality the log RMSE is at most $r\,10^{-9}$, or **0.000000047 ppm**. Sample RMSE converges to stationary RMSE by ergodicity. The identity in ix_moments with both conditional mean errors bounded by $r$ places mean log capital strictly between 3.670623 and 3.73055.

## A forced error in every sufficiently long expansion

Whatever the past, 5,000 consecutive G decisions contain two entire opposite-sign blocks of 1,400 decisions. Allow 400 decisions to start the pattern and at most 1,400 more to finish a partial block. On the last 1,000 decisions of each complete block the perturbation is constant at the respective $\pm r$, and it has already been constant for at least 1,000 updates by the last decision. Thus both the current and next log stocks at those last decisions are within $u=.15(.965)^{1000}$ of $z\pm r/.038$, respectively. For any rule with absolute G slope at most .966 in logs, subtract the two errors. Half their absolute difference is at least
$$
 (1-.966)r/.038-2u>42\cdot10^{-6}.
$$
One of these errors must exceed 42 ppm in absolute value. This continuation has conditional probability at least $(7/8)^{4999}/8$, more than enough for the test of ix_finite.

## Every continuous rule still encounters a collision

Fix either sign and the interval $I=[3.64,3.74]$. At constant perturbation of that sign the B and G images of $I$ cover $I$, since their respective fixed points are below and above it and the two images overlap. Every target in $I$ thus has arbitrarily long inverse words staying in $I$. No such word contains 400 consecutive G shocks, since even the smallest starting value in $I$ then lands above it.

Fix a length $L$ and such a word at dates $-L,\ldots,-1$. End a block of $n\ge400$ consecutive B shocks at $a=-L-128$ with $2n\ge L+128$. Write $b=a-n+1$ for its first date. Immediately before $b$ prescribe G, then one B, then either one or two G shocks to select the sign. At the first of those G dates require that no earlier endpoint be eligible. This has positive probability by the union bound. Earlier endpoints cannot become eligible later, and the intervening single B cannot be eligible. All specified continuations have positive probability.

Fill the gap from the block to the inverse word with B. Then at dates $-L-127$ through zero the endpoint $a$ qualifies, the earliest eligible endpoint belongs to the designated B run, and the G override never applies. Thus $e_t$ is constant with the selected sign from $-L$ through zero. Either regime can be imposed at zero. Contraction puts log capital within $.15(.965)^L$ of the target. Passing to the support as $L$ grows gives both successor logs at the same input, separated by $2r$. Continuity forces essential maximum error at least $r$ for any continuous forecast pair. Run ix_limits/check.py for the scalar inequalities and ix_adversary/check.py for the economic inequalities.
