# A test at fixed stocks 36.61 and 42.46

Use the stationary quarterly benchmark of ks_path/pool/pool.md. In log capital $x$, take the forecast
$$
 f_i(x)=x+d_i(z_i-x),\qquad d=(.035,.037),\quad z=(\log36.61,\log42.46).
$$
There is a stationary allocation with exact household budgets, market clearing, employment flows and the aggregate bounds below in which this forecast has RMSE **below 47 ppm**. At every history even the aggregate harmonic inequality with the four-date effective loss matrix holds. Yet a group of households selected by saving violates Euler. This limits proofs based on the specified aggregate restrictions. It gives no upper bound on equilibrium error and does not claim the household-level average harmonic equality of wh_adversary.

## A group restriction in the actual economy

At any date let $g$ be a Borel function satisfying $|g(a)|\le M a$. It may depend on current public history. Write $s$ for each household's saving, $e$ for employment, $y$ for wages and $c$ for consumption. In the benchmark
$$
 \int g(s)/c\,d\mu=E_t\left[\int \rho' g(a')/c'\,d\mu'\right],\qquad \rho'=.99R'.
$$
Indeed multiply individual reciprocal Euler by $g(s)$ and use the exact flows of the same assets into each successor. Both sides are bounded since consumption is at least .01 of cash. Positive cash implies positive saving because future unemployment has positive probability, and uninterrupted past unemployment has zero mass. Taking $g(a)=a$ and stationary expectations gives $E\int(.01Ra+ey)/c\,d\mu=1$ by the budget identity. The full family tests savings intervals as well.

## Stationary process

At knots $3.598+.002h$ for $0\le h\le77$ use rows B and G of offsets.txt in billionths to define linearly interpolated functions $u_i$. Put
$$
 X_{t+1}=f_i(X_t)+u_i(X_t)+b_t,\qquad b_t=86\cdot10^{-6}\frac1{1024}\sum_{j=0}^{1023}v_{t-j}.
$$
On the two-sided chain an endpoint $a<t$ is eligible if some $n\ge400$ consecutive B shocks end there and $t-a\le2n$. Take the earliest eligible endpoint. Set $v_t=1$ if the G run preceding its B run had odd length and zero otherwise, including if none qualifies. The expected number of eligible pairs is at most $2(7/8)^{399}(8\cdot400+56)<10^{-18}$ by summing over lengths. Thus the definition works almost surely. We have $0\le b_t\le86\cdot10^{-6}$ and $|b_{t+1}-b_t|<9\cdot10^{-8}$. Each map preserves $I=[3.598,3.752]$ by its endpoints and is increasing with Lipschitz constant at most .969 by the knot differences. Composition from the infinite past defines a stationary solution. By the triangle inequality RMSE in ppm is at most $46.138+86\cdot10^{-9}<47$. Ergodicity gives the same long-run error.

For either constant $b=0$ or $b=86\cdot10^{-6}$ the two images of $[3.64,3.71]$ cover it by direct endpoint checks. Thus each target there admits length-$L$ inverse words staying there for arbitrary $L$. End a homogeneous B block at $a=-L-1024$ of length $n\ge400$ with $2n\ge L+1024$. Precede it by G, B, and then one or two G shocks to select parity. At the first prescribed G require no earlier endpoint to qualify, an event of positive probability by the union bound. No such earlier endpoint can qualify later. Fill the gap after $a$ with B, put the chosen forward word at dates $-L$ through $-1$ and prescribe either regime at zero. This continuation has positive probability. From $-L-1023$ through zero the earliest eligible endpoint belongs to the designated B block. Hence $b_t$ is constant throughout the word and at zero. Contraction puts $X_0$ within $.154(.969)^L$ of the target. Thus the support at that stock and regime contains two successor logs separated by 86 ppm, forcing worst absolute error at least 43 ppm for every continuous pair.

## Allocation and failure of the group restriction

Write $C=F_i(K)-K'$, household cash $x=Ra+ey$, $\phi(x)=\min(x/y,1)$ and $T=\int\phi\,d\mu$. For any population with prescribed employment masses and mean capital $K$, $1-m_i\le T\le1$, where $m_i$ is unemployment. Use
$$
 c(x)=.04x+B\phi(x),\quad B=(C-.04F_i(K))/T,\quad s=x-c(x).
$$
Then mean consumption is exactly $C$. The verified low cash slope $.04+B/y$ lies in $[.46,.54]$ and in expansion is at most .513. Also $1<R<1.014$ and $2.55<y<2.76$. Thus consumption is increasing concave, saving increasing convex, and $[0,110]$ is invariant in wealth. Both next regimes inherit identical savings, with the prescribed employment transitions.

For clarity this population process can be constructed from past shocks alone. Couple two populations by current employment. With cash $x,\tilde x$ the saving distance using the first coefficient $B$ is $.96|x-\tilde x|-B|\phi(x)-\phi(\tilde x)|$. Correcting the second coefficient costs at most $|B-\tilde B|\tilde T=B|T-\tilde T|$ on average. Thus average distance contracts by $.96R<.974$. Couple next employment identically. Starting everyone at mean capital in the remote past gives a Cauchy sequence in mean absolute transport distance within employment types, since any two starts differ by at most 110 at the later start. Completeness on compact support gives the stationary limit. The same contraction passes the recursion to the limit.

Take $g(s)=s1_{0<s<.01}$. Selection requires unemployment and low cash, since $s\ge.46x$. The selected group has positive mass at every history by sufficiently many consecutive unemployment dates and no atom at zero. During expansion $s/c\ge.487/.513$ on it. For unemployed children $s/c'$ after multiplication by $\rho'$ is at most $.99/.46$, as child cash is below .011. Employed children consume more than one. The conditional shortfall per selected parent therefore exceeds
$$
 .487/.513-(3/32+7/24)(.99/.46)-1.004(.01)>.10.
$$
The group identity fails strictly.

## Aggregate checks

Run `python3 mid_audit/check.py` with ks_path beside mid_audit. The transferred polynomial in wh_paired/transferred.md and $V$ in ks_path/forecast/forecast.md exceed actual consumption, and each forecast.csv cell ceiling exceeds actual net saving. Use $L$ from wh_households/transfer.md. For every history,
$$
 C\le \left(\sum_j Q_{ij}\frac{\rho'_j}{C'_j-L_{ij}}\right)^{-1}.
$$
Here imposing these four effective deductions is simply an additional restriction in this example. Their original use was in a comparison proof.

The interval proof follows ix_adversary/obstruction.md. In that notation take growth $U_i(x,b)=d_i(z_i-x)+u_i(x)+b$, successor $y=x+U_i$, and child growth $U_j(y,b+9\cdot10^{-8})$ to give a lower bound for child consumption. For the harmonic margin divided by $\exp y$ put
$$
 H=1-(.975+S_i(x))\exp(-U_i)+1/v,\quad
 v=\sum_j Q_{ij}R_j/c_j,
$$
where $S_j$ is output per unit capital, $R_j$ now denotes the discounted return as in the interval calculation, and $c_j=.975+S_j(y)-\exp(U_j)-L_{ij}\exp(-y)$. Use
$$
 H_x=(.64 S_i+(.975+S_i)U_{i,x})\exp(-U_i)-v_x/v^2,\qquad
 H_b=(.975+S_i)\exp(-U_i)-v_b/v^2 .
$$
In each summand differentiate the quotient in $y$, using $c_{j,y}=-.64S_j-\exp(U_j)U_{j,y}+L_{ij}\exp(-y)$. Multiply by $1+U_{i,x}$ for $v_x$. For $v_b$ add the direct derivative $R_j\exp(U_j)/c_j^2$ instead. On stock-log cells of width .0002 the derivative bounds include every intersecting segment of each offset function. The functions are continuous and piecewise smooth, so integration across corners preserves these bounds. The check gives $H_b>.041$, and $H>10^{-7}$ at zero perturbation using each midpoint and the full derivative enclosure. The other rows use direct interval evaluation. The logarithms of the two fixed stocks are bracketed by directed exponential tests. Offsets were explored numerically, then verified with integers and rational arithmetic.
