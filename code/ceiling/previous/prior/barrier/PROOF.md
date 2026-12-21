# A limit on what the aggregate inequalities can certify

**Theorem.** The aggregate restrictions below admit a single stationary ergodic process for which the RMS log error is greater than **1,076 ppm for every capital-and-regime rule** and greater than **1,402 ppm for the fitted rule**. The same assertions hold for time RMS almost surely. Consequently even the 1,000 ppm target requires information beyond these restrictions.

This is an obstruction to a proof method. The constructed process is an aggregate process, with no household policies or population claimed to implement it. Its error gives no lower bound for an actual equilibrium.

## 1. Exact relaxation tested

Set $i,j=0,1$ in recession, expansion order, $Q_{ii}=7/8$, $Q_{i,1-i}=1/8$. Write
$$
 Y_i(k)=z_i k^{.36}L_i^{.64},\quad z=(.99,1.01),\quad L=(1,16/15),
 \qquad F_i=.975k+Y_i,\quad \rho_i=.99(.975+.36Y_i/k).
$$
Use $p_i=F_i-H_i$ for the old stock floor in `wh_paired/transferred.md`, where $H_i$ has the following coefficients in ascending powers of $(k-45)/9$, scaled by $10^{12}$.

~~~text
3086039386405 386476108944 -11665537651 1115200847 -136638177 19624045 -2806123
3108067579326 387250267245 -11725861499 1122473200 -137471681 19862327 -2990069
~~~

The process satisfies all of these tests.

1. The next regime has law $Q_{ij}$ conditional on the full current history and public state. Next capital $q$ is known before the draw. Current consumption is $C=F_i(k)-q>0$. The clock used below is public, evolves deterministically and has no new shocks.
2. $36.24<k<50.30$, $q\ge p_i(k)+.00245$ and $q-k$ is at most both the old `forecast.csv` and the new `improved.csv` ceilings on every applicable cell. The verified lower bound implies $q\ge p_i(k)+.0001$ and also clears the newer seven-spread floor, whose difference from $p_i$ is bounded by $.00005$ by coefficient sums.
3. Writing $C'_j$ for true aggregate consumption in branch $j$ of this process,
$$
 C\le\left(\sum_j \frac{Q_{ij}\rho_j(q)}{C'_j-\ell_{ij}}\right)^{-1},\qquad
 \ell=10^{-9}\begin{pmatrix}54826&18563\\63790&19292\end{pmatrix}. \tag{1}
$$
This implies the arithmetic Euler inequality including these losses, and hence the original conditional aggregate Euler inequality.
4. $39.9884<E K<39.9886$ and $3.68789<E\log K<3.68790$. In particular this respects both the supplied mean bounds and the sharper $3.689471392765$ ceiling.
5. In a pre-shock state write $i$ for the last regime, $k$ for today's capital and $C_j$ for today's branch consumption. For each cell $a/50\le k\le(a+1)/50$, let $d_{ai}$ be column three of `drift.txt` divided by $10^{10}$ and $b_{ai,t}$ column four of `inherited.txt` divided by $10^{10}$, indexed by its third column $t$. Define
$$
 B=\min_{a}\min\left(d_{ai},\ \min_{t}\{b_{ai,t}-(t/1000)\sum_jQ_{ij}C_j\}\right),
$$
where the outer minimum uses all applicable cells. The process satisfies $E B>.00016$. Thus it passes the delayed drift test even with the pointwise minimum of the consumption-dependent corrections. These are the tables of the joint-shock calculation. We use their numeric entries as constraints, without assuming the validity of the derivation for households.

In fact the last test also admits some bounded abstract potential with conditional expected increase at most $B$ at each pre-shock state. On a finite irreducible class with transition matrix $P$ and invariant law $\pi$, solve $(P-I)V=B-\pi B$. A harmonic vector is constant by the maximum principle, so the range is exactly the subspace of vectors of $\pi$-mean zero. This assertion imposes no prescribed functional form or bound on the size of $V$. The actual household representation of a potential is extra information.

## 2. The construction

Use capital grid $36.24+n/25000$ through $50.30$. At knots $a/50$ for $1812\le a\le2515$, evaluate $p_i$ with production rounded down at scale $10^{14}$, then round the result down at scale $10^8$. Let $P_i$ be their linear interpolant. The schedule repeats every $T=480$ quarters. Start a list at $.0025$. Append $\min(.264,1.036x-.000082)$ rounded down at scale $10^8$ for last entry $x$, until reaching $.264$. Append eleven more copies of $.264$, and prepend $.0025$ until the length is 480. Let $x_t$ be this list read cyclically. At date $t$ set
$$
 m(k)=.169+.014(k-36.25),\quad z_t(k)=\min(x_t,m(k)),\qquad
 v=P_i(k)+z_t(k).
$$
Round $v$ to one of the adjacent capital grid points. Its fractional part in grid units is $r/D$, where $D=2,000,000$, because the interpolation has 500 subdivisions of each old cell. Round up if the current public digit is less than $r$, down otherwise. Digits take values $0,\ldots,D-1$.

**A deterministic clock suffices.** Use blocks of $T$ digits as letters. Choose a cyclic word in these letters containing each ordered triple exactly once, and concatenate its blocks. Such a word exists by taking an Euler circuit on ordered pairs of letters with edges $(a,b)\to(b,c)$ for all triples. The graph is balanced and strongly connected. One block is one entire schedule. The public clock is position in this concatenation, with period $T D^{3T}$. At every step it advances by one. This gives a finite Markov chain on clock, capital and current regime. Take any closed irreducible class in stationarity, which gives ergodicity of time averages even though the clock is periodic. Given the clock the regime has stationary law $(1/2,1/2)$, since the conditional law returns to itself after the full period of the positive transition matrix. The clock is uniform, and the future regime path conditional on today's regime has the usual law regardless of the clock.

Conditional on starting at a block boundary, three successive blocks of digits therefore have the joint law of $3T$ independent uniform digits and are independent of the regime sequence over this interval. Starting capital can depend on the digits. The coupling below allows arbitrary dependence. This construction avoids adding any further innovations to the full public filtration.

## 3. Bands and conditional Euler

The script verifies by coefficient sums on $[36,51]$ that $2<H<4$, $.039<H'<.048$, $-.0005<H''<0$, $|H_G-H_B|<.03$. Production derivatives give $|F''|<.0008$, $|p''|<.0013$, $0<p'<1$, $.99<\rho<1.004$, $|\rho'|<.0008$, $|\rho''|<.000037$. Thus $|P_i-p_i|<.00000008$ by the chord error bound $.0013(.02)^2/8$ and endpoint rounding. Write $s=q-p_i(k)$, so $|s-z_t(k)|<.0000401$, $.00245<s<.265$.

The computed slopes of $P$ are in $(0,.969)$. Its endpoint checks put every rounded successor strictly inside the grid range. On each cell $[l,u]$, bound the jump above by $P_i(l)-l+\min(.264,m(u))+.00004$, below by $P_i(u)-u$ since the schedule exceeds the rounding error. The upper values clear both band tables. The jumps lie between $-.60$ and $.39$. For any next branch the associated excess $s'$ satisfies
$$
 s'\le1.036s.
$$
Indeed $x_{t+1}\le1.036x_t-.000082$ even on the flat portions and reset. Also $m(q)\le m(k)+.014(.39)\le1.036m(k)-.000082$. Take minima and use $2.036(.0000401)<.000082$.

To show (1), fix $k,i$. It suffices to show nonnegativity at the realized $s$ of
$$
 G(s)=\left(\sum_j Q_{ij}/V_j(s)\right)^{-1}-H_i(k)+s,\qquad
 V_j(s)=\frac{H_j(p_i(k)+s)-1.036s-\ell_{ij}}{\rho_j(p_i(k)+s)}.
$$
For $s=0$ every knot evaluation bounds $G(0)$ below by $.000002$, using $P_i$ at the knot since $(H_j-\ell_{ij})/\rho_j$ increases. Here are interpolation details. Write $J$ for the harmonic mean of $V_j$, $\theta_j=Q_{ij}(J/V_j)^2$. The sum of these weights is at most $1.00008$ along the segment from 0 to $s$. Indeed their sum is the second moment of $1/V_j$ divided by its squared mean. The two numerators in $V_j$ are above $2.3$ and differ by at most $.0301$ while the two returns differ by at most $.003$. The ratio of largest to smallest $V$ is at most $(1+.0301/2.3)(1+.003/.99)$. Use variance at most one quarter the squared range. These checks apply on $[36.24,50.30]$ for successor stock including $p_i(k)$, whose range follows from monotonicity and endpoint tests.

At zero, differentiating $V$ with respect to successor stock gives $|V'_j|<.06$, $|V''_j|<.001$ by the quotient rule and bounds above. Thus $|J'|<.061$, $V_j,J>2.2$, and
$$
 J''=\sum_j\theta_j V''_j+2(J')^2/J-2\sum_j\theta_j(V'_j)^2/V_j
$$
has absolute value less than $.008$. Composition with $p_i$ and subtraction of $H_i$ give a second derivative bound $.009$ in $k$. Interpolation costs at most $.009(.02)^2/8=.00000045$.

Finally, for variable $s$ write $q=p_i(k)+s$. In any cell $[l,u]$ containing $q$, the derivative of $V_j$ with respect to $s$ is at least
$$
 \frac{H'_j(u)-1.036}{\rho_j(u)}
 +\frac{(H_j(l)-.28)\,.64(\rho_j(u)-.99\cdot .975)}{u\rho_j(l)^2}>-.9998.
$$
Here the first numerator is negative and $1.036s+\ell_{ij}<.28$. Directed interval checks prove the displayed bound. Hence $G'(s)\ge1-.9998(1.00008)>0$. This proves (1) at every clock position, independently of any distributional calculation.

## 4. A finite computation for the stationary law

Start at a block boundary with capital 39, uniform current regime and the same digits and regimes as the actual stationary chain. During these three blocks this auxiliary process has the ordinary independent rounding probabilities. Its dynamics are therefore a finite recursion on grid point and regime.

For any fixed digit the rounding map is nondecreasing. For a uniform digit its mean is the target $v$. The expected distance between two updates with common digit and regime consequently equals the difference of their ordered targets. The Lipschitz bound is $.983$, reduced to $.969$ on at least 456 steps per block when the cap is inactive on the entire interval. Start two more chains at the extreme grid points and use the same future data. They sandwich the stationary and auxiliary chains regardless of initial dependence. After two blocks their probability of disagreement is at most
$$
 15\cdot25000\left(.969^{456}.983^{24}\right)^2<10^{-7}.
$$
This is expected distance divided by grid spacing. Equality persists once achieved. Thus the average over the third block of each bounded test of capital, regime and successor differs from its stationary value by at most its range times $10^{-7}$. The same argument covers next-period drift tests bounded below by functions of next stock, last regime and schedule. Averaging over a full block recovers the stationary clock law.

The C++ recursion starts with mass $2^{60}$ and splits by $r/D$ and $1-r/D$, rounding each flow down. It then applies $Q$ to the mass arriving at each point from the two regimes, again rounding down. Nonnegative linearity makes every stored mass a lower bound in the chosen units. During the third block the moment calculation uses the two rounded flows before the next regime draw. After division by $480\cdot2^{60}$ this is a submeasure of the corresponding auxiliary law, with missing mass below $3\cdot10^{-9}$. Intermediate masses and products use signed 64-bit and 128-bit integers. For the split use quotient and remainder before multiplication. The command compiles with undefined-behavior checks enabled.

### Means and drift

Log knots use $5\log2+\log(k/32)$ and the first 15 odd powers of $(v-1)/(v+1)$ in the standard $2\operatorname{arctanh}$ series, rounded down at $10^{10}$. The combined tail is less than one rounding unit. A second rounding down after chord interpolation and the Taylor interpolation cost $.02^2/(8\cdot36^2)$ give total error below $4\cdot10^{-8}$. The submeasure means of stock and the log chord rounded down are $39.98847935$ and $3.6878946728$, within one unit of their last place. Add at most $51$ or $4$ times the missing mass for upper bounds, and the same respective factors times $10^{-7}$ for coupling in both directions.

For the drift at the successor, the previous regime is $i$. Given successor stock in $[l,u]$ and the next schedule entry $x$, the mean consumption over its two possible regimes lies between
$$
 \sum_jQ_{ij}H_j(l)-\min(m(u),x)-.0000401,\qquad
 \sum_jQ_{ij}H_j(u)-\min(m(l),x)+.0000401.
$$
The program rounds the two $H$ averages down in $10^{-8}$ units and uses 4011 units on each side. It subtracts the consumption correction in the unfavorable direction for each coefficient, paying an extra $10^{-10}$ for signed integer division. It takes the least result over all coefficients and also the previous cell when available, which covers shared endpoints. The script verifies entrywise that this table is at least as restrictive as `weighted.txt`. The zero coefficient is no larger than the entry in `drift.txt`. The computed lower test is in $[-1,1]$ and its submeasure integral exceeds $.00016065$. Deduct the missing mass and twice the coupling allowance. This gives the stated $.00016$ lower bound.

### Forecast errors

At each pair $(k,i)$ let $M,A,B_2$ be the submeasure's mass and first two raw moments of $u=25000(q-k)+15000$, in unnormalized integer units summed over all third-block dates. Pooling by the **exact** grid point is essential for arbitrary discontinuous rules. Since all possible $q$ are at most $k+.4$, the distance between two log outcomes is at least their level separation divided by $k+.4$. The pairwise formula for variance gives the following lower bound for squared error about any log prediction, weighted by $M$,
$$
 \frac{B_2-A^2/M}{[25000(k+.4)]^2}.
$$
Skip zero masses. For $t=\lfloor A/M\rfloor$ replace the numerator by $\max(0,B_2-2tA+t^2M-M)$. Round each resulting quotient down before summing, then normalize and multiply by $10^{12}$.

For the fitted rule $f_i(k)=k(k_{*,i}/k)^{d_i}$ with $k_*=(36.61,42.46)$ and $d=(.035,.037)$ the verifier obtains an upper bound on $f_i-P_i$ at every knot by exact 1000th powers. Floating point only proposes a starting integer for these comparisons. Interpolate and add $20\cdot10^{-8}$, sufficient since $|f_i''|<.0013$ and $P_i$ is linear on the cell. The positive part of $q-f_i$ is bounded below by subtracting this upper bound from the lift $z_t(k)$ and allowing two grid steps in the integer calculation. Divide by $k+.4$ to bound the positive log difference, square, weight and sum.

The submeasure lower bounds are respectively **1,158,685** and **1,967,775** squared ppm. The discarded mass needs no correction for these nonnegative tests. For coupling, project any log prediction to the log of $[k-.60,k+.40]$. This only reduces its loss and ensures absolute log error below $.03$, so at most $90$ squared ppm is lost under coupling. For the fitted positive-part lower bound apply the same allowance, since $f_i\ge k-.60$ over this interval by concavity of $f_i(k)-k$ and exact endpoint power comparisons. Thus
$$
 1,158,685-90>1076^2,\qquad 1,967,775-90>1402^2.
$$
The chain has finite state space. Stationary frequencies in any irreducible class hold almost surely for all states simultaneously, so all rules on the finite support have the same limiting losses as under the stationary law, on a single probability-one event.

## Reproduction and margins

Run `sh run.sh` in this directory with Python 3 and a C++17 compiler supporting signed 128-bit integers. It compares the entire output with `checked.txt`. The two band files and three drift files are supplied numeric inputs to the obstruction theorem. No inference from this theorem depends on treating the auxiliary process as a household equilibrium.

The schedule rounding allowance clears $2.036(.0000401)$ by $3.564\cdot10^{-7}$. The harmonic comparison after interpolation clears zero by $1.55\cdot10^{-6}$ or more. The slope bound for the harmonic inputs has additional slack $>.00044674$, and the jump tests leave $.0015802$ inside the upper bands. The coupling test gives $5.5448\cdot10^{-8}$ rounded up against $10^{-7}$. The missing mass is at most $4.50\cdot10^{-10}$. The two final squared-error margins after the conservative coupling allowance are 819 and 2,081 squared ppm.
