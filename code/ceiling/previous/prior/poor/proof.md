# Lemma B. Low assets, wealth and consumption

Take any stationary sequential equilibrium of the quarterly zero-benefit log model with positive finite aggregate stock, finite household values, exogenous regime transitions, exact employment flows conditional on personal histories, clearing and the continuation tree included in the public state. No uniqueness or ergodicity is used. Write \(E_h\) for a cross-sectional mean at public history \(h\). The cutoff event is strictly \(a<b\). In shares.txt the columns after regime and cutoff bound, in parts per million,
\[
 E_h 1_{a<b},\quad E_h[a1_{a<b}]/K,\quad E_h[c1_{a<b}]/C,\quad
 \Pr_h(a<b\mid e=0),\quad \Pr_h(a<b\mid e=1).
\]
These hold almost surely at every stationary date. Separate tables preceding these columns give upper bounds on the stationary expectation and almost-sure limiting upper time average of the **population** share.

## Inputs

From the supplied ks_path/forecast/forecast.md use \(36.23<K\le50.9\), the cellwise upper increments in forecast.csv and the strictly increasing stock floor \(p_i=F_i-V_i\) with its seven polynomial coefficients per regime. From ks_path/price use \(E_h(a-18)_+\le37.1\). From the household results use cash consumption between \(.01x\) and \(x\), increasing and concave with increasing saving and Euler equality, extended continuously to zero. The second run uses the tighter ceiling 50.3 and the first 715 data rows of improved.csv from the accompanying stock-band proof. Only the indicated strengthened **average** column uses the mean-stock bound from mid_bridge/alt.md, relaxed to \(40.456721\).

The order of states is recession unemployed, recession employed, expansion unemployed, expansion employed. Use the joint transition \(P\) in conditioned.py, regime transition \(Q\), masses \(m_v=(.1,.9,.04,.96)\), output \(Y_i=z_i K^{9/25}L_i^{16/25}\), \(F_i=.975K+Y_i\), return \(R_i=.975+.36Y_i/K\), employed income \(y_i=(32/45)Y_i/L_i\) and \(\beta=.99\). Here \(z=(.99,1.01)\), \(L=(1,16/15)\) and the regime persistence is \(7/8\).

## 1. Upper policies by affine majorants

Take descending stock ceilings \(h\) at spacing .05 from the supplied ceiling \(H\), ending just above 36.23. For \(K\le h\), bound \(K'\) by the maximum of \(\min(h,u)+d_i(l,u)\) over forecast cells \([l,u]\) with \(l<h\). Use \(H\) if smaller, and round up to a listed ceiling \(g\). At \(h=H\) one can always use \(g=H\).

Start each upper policy at the cash line. If a child policy in state \(w=(j,e')\) is majorized by \(m_w^*x+b_w^*\) with nonnegative coefficients for stock through \(g\), then at any saving \(s\ge0\)
\[
 z_w(s)=\frac{c'_w(R_j(K')s+e'y_j(K'))}{R_j(K')}
 \le m_w^*s+(m_w^*e'y_j(g)+b_w^*)/R_j(g).
\]
Return decreases and income increases with stock. Denote the right side by \(l_w(s)\). Euler expresses consumption at actual saving as \(1/(\beta\sum_wP_{vw}/z_w(s))\). For arbitrary nonnegative weights \(\alpha_w\) of nonzero \(P\)-mean, Cauchy–Schwarz bounds this above by
\[
 \frac{\sum_w P_{vw}\alpha_w^2 l_w(s)}{\beta(\sum_wP_{vw}\alpha_w)^2}=A s+B.
\]
Consequently consumption at cash \(x\) is at most \((Ax+B)/(1+A)\), using \(s=x-c\). Both saving-line coefficients may be rounded up **before** conversion since \(s\ge0\), then both resulting cash coefficients may again be rounded up. The code only needs to select valid lines and weights. Minimizing, pruning and rounding the trial saving locations need no accuracy assumptions.

The kernel tangent.cpp takes 750 global steps at \(H\), copies the curves to the other ceilings, and takes 100 simultaneous stock-dependent steps for this table. The proof works for any finite iteration counts. At trial savings starting at .00001 and growing by about 1.055 until passing 220, it selects one line per child and takes integer weights proportional to inverse estimated child ordinates, normalized to a maximum of 100000 and floored. At least one weight equals 100000. Every retained line bounds consumption at every cash value including outside the trial range.

## 2. Conditional stock and employment distributions

Use label \(n(a)=\min(4000,\lfloor200a\rfloor)\). For each cell \([l,h]\) between successive stock ceilings, clipping the last lower endpoint to 36.23, evaluate saving at lower cash for assets \(n/200\). For unemployed use the lower return at \(h\). For employed use lower return and income at \(l\). Indeed the derivative of employed cash in stock has the sign of \((32/45)K/L_i-.64a>0\) through 20. Subtract an upper policy line from this cash and take its label. The resulting nondecreasing map bounds the true next label from below by monotonicity of saving, also for actual assets beyond 20. Take minima over all cells through a given ceiling to obtain \(M_{v,h}\).

Given current stock at most \(h\) and preceding regime \(i\), a safe predecessor ceiling \(g_i(h)\) is the smallest listed \(g\) with certified \(p_i(g)\ge h\), or \(H\) when none exists. This follows from strict increase of \(p_i\). If \(D_{v,g}(r)\) upper bounds the label CDF for type \(v\) at all histories with stock through \(g\), set \(D(-1)=0\). A new upper bound for child \(w=(j,e')\) is
\[
 \max_i \sum_{v=(i,e)}\frac{m_vP_{vw}}{m_wQ_{ij}}
 D_{v,g_i(h)}\!\left(\max\{n:M_{v,g_i(h)}(n)\le r\}\right).
\]
An empty preimage gives index \(-1\). The coefficients are reverse employment shares by exact flows. First take 500 updates starting with unit CDFs, using the global maps and global ceiling. Copy the resulting bounds to every ceiling and take 100 further updates using the predecessor formula and retaining the lesser of each old and new bound. Each uses upward rounding at scale \(10^{12}\). Finite pullback follows by stationarity. Countable intersection handles all dates. No convergence test is needed.

## 3. From CDFs to shares

In a stock cell \([l,h]\) let \(p_e\) be the type mass times the upper conditional CDF at \(200b-1\), using unit CDF for \(b>20\). Set \(M=p_0+p_1\). For \(b<18\) take its minimum with \((18+37.1-l)/(18-b)\) because \(K-37.1\le E_h\min(a,18)\le18-(18-b)\Pr_h(a<b)\). Wealth below the cutoff is at most \(A=bM\).

For each type let \(u_e\) bound consumption at assets \(b\), using the upper policy at the upper cash endpoint, the opposite stock endpoint to that in Section 2. For \(b>20\), use \(b/20\) times the cap at 20 by concavity and nonnegative consumption at zero. Then
\[
 U=\min\{\sum_e p_e u_e,M\max_e u_e\},\qquad
 W=.01[R_i(h)(l-A)+y_i(l)(m_{i1}-p_1)]
\]
bound poor consumption above and remaining consumption below, respectively. Total consumption exceeds or equals \(C_0=Y_i(l)-h/40-\max d_i\), the maximum taken over intersecting forecast cells. The program checks \(l>A,\ W>0,\ C_0>0\). Valid wealth and consumption shares are \(A/l\) and \(\min\{U/C_0,U/(U+W)\}\). Take maxima separately over cells. Large-cutoff bounds are reported even when weak.

## 4. A forward bound for long-run population shares

Start a comparison process at the current ceiling \(h\), current joint state \(v\), and current label \(n\). Move the ceiling by the rounded upper update of Section 1, now allowing a lower ceiling even at \(H\). Move labels by \(M_{v,h}\) and states by \(P\). Using the same public and personal shocks gives comparison labels no larger than actual ones at every subsequent step. Thus the probability of terminal label below \(200b\) bounds the corresponding actual probability from above. The kernel forward.cpp applies this finite transition operator to the cutoff indicator for the printed horizon, rounding each probability up at scale \(10^8\).

The terminal probability is weakly decreasing in starting label. Averaging with the successive increments of Section 2's *upper* CDF, rounded up cumulatively at scale \(10^8\), bounds the actual conditional mean from above. Weighting the two types by \(m_v\) gives \(J_i(h)\) bounding the expected low-asset population share at the indicated horizon conditional on the entire current public history. The first reported bound averages \(\max_h J_i(h)\) equally over regimes. For the second, the program selects a common nonnegative slope \(s\) and computes exact intercepts
\[
 b_i=\max_{[l,h]}\{J_i(h)-s(l-40.456721)\}.
\]
Thus \(J_i(h)\le b_i+s(K-40.456721)\) on that cell. The mean-stock premise gives the second bound \((b_B+b_G)/2\). The final columns round the slope and individual intercepts to ppm separately, after computing the bound.

The stationary argument uses conditional expectation. For sample averages, the difference between the future share and its current conditional expectation has mean tending to zero almost surely by splitting times into residue classes modulo the horizon and applying the bounded martingale difference law. The terminal shift costs only finitely many endpoints, and limiting regime frequencies are one half. The strengthened sample column also uses the corresponding sample mean-stock bound.

## Reproduction and margins

Run sh run.sh with Python 3.10+, NumPy and a C++17 compiler with OpenMP and signed 128-bit integers. It rebuilds the three kernels with undefined-behavior trapping and compares the full transcript. Prices use integer comparisons at the 25th power. All policy coefficients have scale \(10^8\). In tangent.cpp the transition numerators sum to 11520, slopes are at most \(10^8\), intercepts at most \(5000\cdot10^8\) and squared weights at most \(10^{10}\). Products forming the rounded majorants are below \(10^{37}\) in signed 128-bit arithmetic. The 64-bit vector cash products in conditioned.py are at most \(30\cdot10^{16}\) before adding rounding allowances. Reverse updates use at most \(10^6\cdot10^{12}\) plus rounding, forward sums at most \(11520\cdot10^8\) plus rounding, and initial-distribution sums at most \(10^{16}\). Native binary arrays carry signed 32-bit or 64-bit integers of checked dimensions.

The new proof uses no near-equality sign tests on floating quantities. The employed cash derivative factor exceeds \(11\), and formulas involving division by consumption use certified \(C_0>2.41\) or a positive sum \(U+W\). The trivial wealth slack in \(l-A\) is at least 1.23. The predecessor and successor stock tests allow equality. Averaging cutoffs use rational comparisons before outward reporting. Thin margins in imported stock, increment and mean certificates remain prerequisites.
