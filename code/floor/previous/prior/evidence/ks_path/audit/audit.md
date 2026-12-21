# Second implementation of the finite-word mean test

This verifier starts with the three household tables produced as out0 by the main, gap and wide calculations. It does not independently derive those tables or verify the stock boxes. It reconstructs saving bounds, slope bounds, shock probabilities and the finite-horizon calculation without the original price, interpolation or propagation routines.

From this directory run **sh run.sh**. It builds tables in disposable directories from the sibling run, gap and wide sources, unless the three original out0 tables are present in the corresponding working directories. Alternatively run **python3 prices.py** with argument main, gap or wide to produce the price input and pass it on standard input to a C++17 build of audit.cpp with two arguments, namely the case name and path to out0. Compare output with checked.txt.

## Method

Use the same household cash curves but compute upper prices directly. In units of $10^{-8}$, bracket the production term multiplied by the entire income or marginal-product factor by raising integers to the 25th power. Add the exact depreciation term for returns. Use left-endpoint returns and right-endpoint earnings. Read each curve in increasing order, applying the certified lower chords and then the .01 lower slope at large cash. For every asset knot $a$ in quarters this gives a saving ceiling from upper cash less lower consumption evaluated there. Maximize this ceiling over all eligible current stock cells. This step uses monotonicity of true saving in cash. It makes no claim that the maximizing cell stays fixed as assets change.

For a fixed aggregate word write $V_e(a)$ for the true expected terminal assets of a household currently in employment state $e$ with assets $a$, conditional on the word. Future prices are taken from the corresponding equilibrium history. At the terminal date $V_e(a)=a$. Backward induction gives increasing convex $V_e$ because saving is increasing convex and the conditional employment probabilities do not depend on wealth. If the common Lipschitz bound is $s$ tomorrow, today's bound is at most $s\max_K(.99R_i(K))$ since consumption's cash slope is at least .01. Take this maximum over the same eligible stocks. Convexity and the slope bound apply to the true functions regardless of the shape of rounded arrays.

For each asset knot let $b$ be the current saving ceiling. Tomorrow's two value functions mixed by the true employment weights give an increasing convex function $P$. Through the final asset knot $A$, use the chord of tomorrow's mixed upper values bracketing $b$. For $b>A$, use $P(A)+s(b-A)$ with its upper ingredients. Carry the whole transition and interpolation as a single rational number using signed 128-bit integers, then round up once in billionths. The slope is also rounded up in billionths. The conditional unemployment fractions from the joint transition matrix are $(6048,448)/10080$ for bad to bad, $(1080,105)/1440$ for good to bad, and $(3360,280)/10080$ for good to good.

## Results

Case | Stock range | Good-stock floor | Last asset knot | Bad dates | Good dates | Mean ceiling | Margin
---|---|---:|---:|---:|---:|---:|---:
Main | 37.304 to 43.55 | 42.076 | 400 | 3000 | 6501 | 36.439199113 | .864800887
Gap | 37.385 to 43.8 | 42.185 | 1000 | 15000 | 8001 | 36.422292127 | .962707873
Wide | 37.385 to 120 | 42.185 | 1000 | 15000 | 11001 | 36.208141249 | 1.176858751

Dates are processed backward, beginning with bad transitions, then one switch and the remaining good transitions. At the start of the word the good-regime population has unemployed mass .04 and employed mass .96. The final upper mean uses $.04V_0(0)+.96V_1(0)+sH$, with $H$ the stock ceiling, so there is no wealth support restriction. The good dates must all be above the stated good floor. This requires a preceding run sufficiently long to reach that floor. A word of this finite length has positive probability even if its occurrence is extremely rare. The margins are stock contradictions under the stated hypotheses, not forecast errors.

The two implementations have different final digits because the first rounds intermediate values at scale $10^6$ and this implementation rounds the whole update at scale $10^9$ with direct price enclosures. Both contradict the respective stock floor.


## Wider stock range

In the wide case the discount-adjusted return can exceed one in recession. Only the expansion part of the word uses a slope contraction. The independent price routine allows gross returns from .9 to 2 and earnings through 6. The expanded grid after 42.185 includes the .015 spacing through 45.995, then 46.05 through 55 in .05 steps, and 55.2 through 120 in .2 steps. Every intermediate interval is covered, including the .055 interval at the change of spacing.

The primary Euler floor calculation for stock lower bounds up to 43.8 remains usable without an upper stock ceiling of 43.8. Initially the two lower targets are below that threshold at the top by the affine bounds. The refinement never exceeds 43.8 because the search returns at most the final grid index. A successor above 43.8 therefore automatically passes every refined lower comparison. The cell argument is needed only for successors at or below 43.8. Above that threshold the primary verifier uses the affine stock floor for either regime. These checks concern the primary reduction, separately from the second implementation of the mean calculation.
