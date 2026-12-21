# A uniform lower bound with unrestricted intercepts

## Claim

Use the quarterly zero-benefit log benchmark in the existence note. For either regime $i$ forecast $X'=\log K'$ by $a_i+b_iX$, where $X=\log K$, $a_i$ is arbitrary, and both $b_i\in[.961,.966]$. This contains the rectangle $b_B\in[.964,.966]$, $b_G\in[.961,.963]$. Set
$$
 H=47000000,\qquad p=(7/8)^H8^{-2002},\qquad \gamma=10^{-6}.
$$
Every stationary equilibrium satisfies
$$
 P(|X'-a_i-b_iX|>\gamma)\ge p/H,\qquad
 \mathrm{RMSE}\ge\gamma\sqrt{p/H}>10^{-1363725}.
$$
The RMSE conclusion is uniform and extends to almost sure sample liminfs from every admissible start, including fitting anew after each sample. Use Section 5 of this directory's existence note. There is **no** claim of a 50 ppm bound. The magnitude shows the cost of the rare-history argument.

## Audit of the earlier finite test

I checked the full argument of ix_finite/proof.md and reran ix_finite/check.py. I found no gap conditional on the earlier household certificates. This is a logical audit of their use. With its original $H=260000000$ the earlier RMSE lower bound exceeds $10^{-7539868}$. Both exponents here are in natural log units before scaling by 100 for percentages. The shorter test changes the treatment of the long recession.

* **Information and probabilities.** Use dates 1 through $H$ after the initial public history and test all words consisting of G decisions, then B decisions, then up to 2,000 arbitrary letters, allowing empty strings. There are at most 2,002 transitions that need the lower probability $1/8$. The other transitions have probability $7/8$. Thus each tested node has conditional probability at least $p$. Almost sure stationary restrictions hold on the entire finite tree outside a null set by positive transition probabilities. One violating node somewhere in the test gives conditional expected violation count at least $p$. Stationarity gives $H P(|\epsilon|>\gamma)\ge p$. For stationary samples subtract those conditional expectations on disjoint blocks. Bounded martingale differences have vanishing block averages. Uniformity for RMSE follows by simultaneous application on a countable dense set of clipped coefficients and the Lipschitz bound for sample RMSE in coefficients on a bounded stock box.
* **Center and upper-stock tests.** If all tested errors are bounded by $\gamma$, write $u_i=\exp(a_i/(1-b_i))$, $w=1.00004$. Then $(u_i/w)^{1-b_i}K^{b_i}\le K'\le(wu_i)^{1-b_i}K^{b_i}$. This uses $.034\log w>\gamma$. After 1,000 consecutive decisions of type $i$ the stock lies in $[u_i/w,wu_i]$ by geometric contraction, including just after the last such decision. The unconditional support and expansion floor yield $u_B>36.228$, $u_G>42.19$. The upper tests of ks_path/order and ks_path/endpoint apply respectively if $u_B\ge42.10$ or $u_G\ge43.26$. In the cell $[a,b]$ containing $u_i/1.001$, the tested stock then lies in $[a,1.0024b]$ during the test. For expansion the additional floors follow from $u_B/w>36.10$ and $u_G/w>43.15$, and $u_G/w>a$ keeps the special label valid. The tests use at most 1,140 future cash updates at each date. Their drift upper bounds 30.221506 and 35.6607 are both below 36.
* **Rich households.** The 110,000 initial expansions, plus 1,000 B decisions in the B test, give entry wealth at most $3(.61^{100}x+12000)$ from individual wealth $x$ after the first 10,000 expansions. Its population mean excess above 40,000 is below .001 by the stock bound at that earlier date. The two saving envelopes are increasing and 1-Lipschitz. Thus the shortfall after clipping cannot increase if each comparison successor is the smaller of the actual successor and the envelope at the comparison asset. Initial expected potential is bounded by $(4\cdot40000+70)51+70<10^7$. The drift bound over $10^7$ decisions then gives mean stock at most $36+1+.001<42\le a$, a contradiction. Thus $u_B<42.10$, $u_G<43.26$.
* **Income bounds at a low recession center.** The earlier cutoff $37.31$ and our smaller one allow the same two stock ceilings $l=36.85$ or $37.40$ upon entry into sustained recession. For a grid upper bound $k\in[l,43.64]$, the displaced centers and the weighted arithmetic-geometric mean inequality give successor upper bounds $.96608k+.03392l$ in B and $.961k+.039(43.64)$ in G. Rounding upward matches the grid in ks_path/endpoint/pv.py. All branches used in the first 2,000 discounted future income terms are tested. For those terms returns exceed 1.006. Subsequently $R>1.002$ and earnings are below 4 unconditionally, so the omitted value is at most $2000/1.006^{2000}<.02$. The old proof bounds each household even after the original employed cohort begins losing jobs. It is valid but expensive.

## Shorter recession test

Assume now that $u_B\le37.306$. Start with 110,000 G decisions followed by 1,000 B decisions and continue B. During the continued recession $K$ remains in the range in the second column by the displaced center bound and $K>36.23$. Use the noted grid with starting label $l$.

| Range of $u_B$ | Range of $K$ | $l$ | Employed future income cap before tail | $d$ | $g$ |
|---|---|---:|---:|---:|---:|
| $\le36.80$ | $[36.23,36.85]$ |36.85|248.850014|12500|.005|
| $(36.80,37.26]$ | $[36.75,37.262]$ |37.40|254.530507|12500|.005|
| $(37.26,37.306]$ | $[37.25,37.3075]$ |37.40|254.530507|18750|.0175|

The maximum expected present value $J$ of future earnings in either state is bounded by $278.242+.02<280$. The household budget inequality $c\le.01(Ra+ey+J)$ yields, using the displayed caps plus .02 when employed,
$$
 s_e(a)\ge(1+1/d)a+\begin{cases}
 g& e=1,\\
 -2.8 & e=0 .
 \end{cases}
$$
Indeed $.99R_B>1+1/d$ at the upper capital endpoint, and $(99y_B-J)/100>g$ using wages at the lower endpoint. Checks use integer powers.

Select the cohort employed throughout the next $n=54000$ B decisions. Its mass is at least $.9(43/45)^n>.9\,2^{-3600}$ because $(43/45)^{15}>1/2$. At the end its mean wealth $A_0$ satisfies
$$
 A_0\ge gd((1+1/d)^n-1)>.28d+200.
$$
Now follow **all** of this cohort, including those who subsequently lose work. At the next date the cohort unemployment share is $2/45$. A share $u$ becomes $(3/5)u+(2/45)(1-u)$ with continued recession. This increasing affine map fixes $.10$, so every subsequent share stays at most $.10$. This use of exact transitions after each personal history is essential. No independence between employment and wealth within the cohort is required.

Mean wealth therefore satisfies $A_{t+1}\ge(1+1/d)A_t-.28$. Equivalently the excess above $.28d$ grows by a factor at least $1+1/d$. Each 13,000 decisions more than doubles this excess even at $d=18750$. After 3,600 blocks this cohort contributes more than $.9\cdot200>51$ units to aggregate capital, impossible. Thus $u_B>37.306$.

## Final contradiction and size of the bound

Since $37.306/w>37.304$ and both displaced centers lie in $[37.304,43.55]$, after the 110,000 preparatory G decisions this box holds on all tested continuations from that node. In the final test use the same run and household comparison as ix_finite. The two successor floors $37.22^{.039}K^{.961}$ and $42.08^{.034}\min(K,42.08)^{.966}$ follow immediately from the lower displaced centers and slope bounds. For each of 6,501 further G decisions and 3,000 B decisions the needed 1,400 future updates are among the tested branches. All G stocks on the main word exceed 42.2. The upper terminal mean $34.290828+.050595(43.55)=36.49424025$ from ks_path/run contradicts the stock box.

The required horizon is bounded by
$$
 110000+1000+\max(10^7,54000+3600\cdot13000,9501)+2000+2<47000000.
$$
This completes the probability proof. The program check.py verifies the replacement constants by integer 25th powers and positive partial binomial sums. For the decimal exponents it bounds logarithms by writing the input as $2^r z$ with $1\le z<2$. For $z$ and 2 use $2\sum_{j=0}^{19}t^{2j+1}/(2j+1)$ with $t=(z-1)/(z+1)$ and absolute remainder at most $2(1/3)^{41}/(41(1-1/9))$. The negative base-ten logarithms of the original and revised floors respectively lie in $(7539867.307,7539867.308)$ and $(1363724.583,1363724.584)$. No tail event is assigned probability via simulation.

## A second calculation

The separate script second.py uses no code from check.py or the inherited verifiers. It directly bounds 2,000 terms of payroll. At a capital ceiling it computes upper earnings in units of $10^{-7}$ and lower returns in units of $10^{-8}$ by integer Newton iteration for output, bracketing output first in units of $10^{-12}$. On the same meshes it starts at zero and adds one future quarter at a time. At the rounded-up successor ceiling $t$ its update for joint state $v$ is the rounded-up sum of $P_{vj}(e_j y_j(t)+V_j(t))/R_j(t)$ over joint children, rounding each quotient upward before averaging. Induction uses increasing earnings and decreasing returns. Products in the discount step are below $404\cdot10^7\cdot10^8$, and weighted sums use nonnegative integer weights totaling 11,520, within signed 64-bit range. The employed upper bounds at the first labels are 248.8488908 and 254.5293850. The maximum across both grids is 278.2400210. Thus the earlier caps for these finite sums are conservative.

The second calculation iterates the employed saving floor 54,000 times, rounding wealth down to units of $10^{-7}$ after each decision. Direct integer powers check doubling, retention and the logarithm bound. In particular $\log_{10}(8/7)<562/9691$, $\log_{10}8<28/31$ and $\log_{10}(47000000)<468/61$ by raising to the displayed denominators. Run both scripts with Python 3, using NumPy for the second. Their expected outputs are checked.txt and second.txt.
