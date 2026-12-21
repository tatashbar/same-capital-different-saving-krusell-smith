# A limit on proofs that use a uniform interval for next capital

**Scope.** Every strictly stationary sequential equilibrium of the quarterly zero-benefit benchmark. These are restrictions on the upper endpoint of one-quarter errors. They do not give lower bounds of comparable size on RMS errors.

Let $p_i(k)=F_i(k)-H_i(k)$ be the predictor with the degree-six coefficients from *KS Dynamics* (`code/ceiling/previous/`), reproduced in `tube.py`. Let $f_B(k)=36.61^{.035}k^{.965}$ and $f_G(k)=42.46^{.037}k^{.963}$. Put
$$
d=\left(\frac{.36(.99)}{1/.99-.975}\right)^{25/16},
\qquad \beta R_B(d)=1.
$$

## Theorem

For $q=K'$ and current regime $i$, each of the following holds under the stationary law.
$$
\begin{aligned}
\operatorname{ess\,sup}\log(q/p_i(K))&\ge\log(d/p_B(d))>.0010455,\\
\operatorname{ess\,sup}(q-p_i(K))&\ge d-p_B(d)>.0390797,\\
\operatorname{ess\,sup}\log(q/f_i(K))&\ge .035\log(d/36.61)>.0007447.
\end{aligned}
$$
In particular, controlling every history by $p_i\le q\le p_i\exp(.001)$ cannot certify a 500 ppm ceiling using the geometric midpoint. That midpoint incurs more than 545.5 ppm on a set of positive probability. Even a perfect proof of household optimality cannot recover these pointwise intervals. The result places no similar restriction on a long-run RMS proof allowing rare large errors.

## Lemma 1. A common envelope

Suppose one of the first weak inequalities in a line of the theorem fails. Then $q\le g_i(K)$ almost surely, for an increasing $g_i$ of one of the three forms $m p_i$, $p_i+c$, or $m f_i$ with a **strictly** subcritical multiplier or increment. We can choose a positive multiplier. The strict inequality gives $g_B(d)<d$. Work simultaneously at all dates and on all finite continuation histories using positivity of every finite word and stationarity.

Take $A=37.40$, $B=43.78$, $u_B(k)=A+.966(k-A)$ and $u_G(k)=B+.965(k-B)$. The program certifies
$$
0<g_i'<1\quad (36.23\le k\le50.30),\qquad
g_i(k)\le u_i(k)\quad(A\le k\le B).
$$
Indeed the multipliers and increment are bounded above by $1.001047$, $.0391$ and $1.000746$, respectively. For $p$, use $1<R<1.014$, $.039<H'<.048$, $|R'|<.0008$, $|H''|<.0005$ on $[36,51]$. The program obtains these from endpoint prices, $R'=-.64(R-.975)/k$ and coefficient bounds on $|(k-45)/9|\le1$. At spacing $.01$ the maximum chord charge is $1.001047(.0013)(.01)^2/8$. For the fitted pair use $f_i'(k)\le .965(1.01)$ on the checking interval, the tangent at $A$ for the recession line and weighted AM–GM with expansion center $43.34$ for the expansion line. All root endpoints in the verifier are bracketed by integer powers. The logarithmic comparisons use the exponential series through degree three with the remaining terms bounded by $x^4/(24(1-x))$ for $0<x<1$.

The checked stock support $36.23<K\le50.30$ suffices here. The essential supremum $M$ of stock obeys $M\le \max_i g_i(M)$ by stationarity. Since $g_i(B)\le B$ and $g_i'<1$, necessarily $M\le B$. A sufficiently long run of recessions puts $K$ below some $l<d$ and keeps it there while recession persists. Indeed choose $l$ strictly between $36.23$ and $d$ sufficiently close to $d$ that $g_B(l)<l$. While $K\ge l$, it decreases by at least $l-g_B(l)$ in recession. Below $l$, monotonicity gives invariance.

## Lemma 2. Expected payroll

From a public stock at most $A$, discounted expected future earnings of a currently employed recession household are at most $252.927740$. From any stock at most $B$, the corresponding bound for every joint type is $278.096334$. Earnings start one date ahead, discounted by products of gross returns.

To verify this, take ceiling labels $k=A+n/1000$ through $B$. From type $v=(i,e)$ at label $k$, use the next label $t$ obtained by rounding $u_i(k)$ up on this grid. By Lemma 1 and monotonicity this bounds the true next stock, including when the true current stock is below $A$. The program exhibits nonnegative entries satisfying
$$
V_v(k)\ge \sum_{w=(j,b)}P_{vw}\frac{b\,y_j(t)+V_w(t)}{R_j(t)},\qquad
y_j(t)=\frac{32}{45}\frac{Y_j(t)}{L_j}.
$$
Wages increase and gross returns decrease with capital. Finite induction starting with zero terminal earnings and then monotone convergence give the claim. The 1,800 iterations in the program only locate a candidate. The final inequality is checked directly. The initial values, maximum and minimum slack are in `tube.txt`.

## Lemma 3. The household cohort

For cash $x$ and the payroll bound $V$, current optimal consumption obeys $c\le .01(x+V)$. For completeness let $D_n$ be the product of future realized gross returns through date $n$, with $D_0=1$. The household Euler equality gives $E[D_n/c_n]=1/(\beta^n c)$, so $E[c_n/D_n]\ge \beta^n c$ by Jensen. Discounted budgets and nonnegative savings bound the sum by $x+V$, proving this comparison. The household facts of Annex A of the paper (programs in `code/floor/`) justify Euler equality at almost every positive-cash household. Zero next saving would imply zero next cash with positive probability under unemployment, incompatible with finite value.

Along a recession run already below $l$, set $\eta=\beta R_B(l)-1>0$. An employed household of assets $a$ saves at least $(1+\eta)a+.001$ because $99y_B(36.23)-252.927740>.86106$. Regardless of employment, every household saves at least $(1+\eta)a-3$. Follow any finite number $n$ of consecutive employment dates through this recession. By exact conditional flows the cohort has mass $.9(43/45)^{n-1}>0$. Choose $n$ so $.001((1+\eta)^n-1)>6$. Every cohort member now has assets above $6/\eta$. All descendants of the cohort grow by a factor at least $1+\eta/2$ each further recession date, regardless of jobs. This forces their total assets alone to exceed $B$ on a finite continuation. The continuation has positive aggregate probability. This contradicts market clearing and proves the theorem.

## Dependencies, arithmetic and margins

Only the stock bounds and the ordinary household Euler and exact flow assumptions from the earlier calculations of this package (`code/ceiling/` and `code/floor/`) are used. The calculations above adapt the recession-cohort and payroll technique of `code/floor/previous/prior/evidence/ks_path/endpoint/` to one-sided caps. They require no ceiling, drift or loss estimates from an earlier working note that is not part of this package; the argument is reproved in Annex F of the paper.

Run `python3 tube.py` and compare stdout with `tube.txt`. Price arithmetic uses Python integers and rational fractions. The payroll recursion rounds gross returns down at $10^8$, wages and values up at $10^6$, and both division and conditional averaging up. The integer transition denominator is $11{,}520$. Checks before multiplication bound $V\le300$, wages below $3$, and returns in $(1,2)$. In signed 64-bit arithmetic the numerator before division is below $304\cdot10^{14}$ and weighted sums below $304\cdot10^6\cdot11{,}520$. Grid and index products are smaller.

Small margins include the recession cap after chord interpolation $>.00005683445$ for the multiplier and $>.00007361965$ for the increment, expansion cap slacks $>.00090109$ and $>.00758$, minimum payroll slack $.000069$, employed gap $>.86106$ against $.1$, and the exponential comparison margins $>3.3797\cdot10^{-8}$ and $>3.8469\cdot10^{-8}$. The additive threshold margin exceeds $5.19\cdot10^{-8}$. For the fitted recession tangent the value slack at $A$ exceeds $.0000562$ and its slope slack exceeds $.001$ (the multiplier times the forecast at $A$ is below $A$). The expansion AM–GM line has slack at least $.003$ on the checking interval. The parameters $l$ and $\eta$ can depend on the hypothesized strict violation. No uniform lower bound on their distance from the threshold, or on the probability of the violating history, is needed.
