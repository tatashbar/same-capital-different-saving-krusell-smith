# A stationary ordering of household wealth

In the stationary zero-benefit log economy of ks_path/pool/pool.md, at almost every history the assets of employed households first-order stochastically dominate those of unemployed households. This means every bounded increasing function of assets has weakly higher conditional mean among the employed. The saving distribution of employed households dominates the unemployed saving distribution shifted up by .17. These conclusions hold for arbitrary stationary equilibria under the stated assumptions, including equilibria with disconnected stock support.

In particular the pooled-income rule in that note underpredicts next capital by at least .000610 in recession and .0005285 in expansion. Its stationary mean level error is at least .00056925 and its stationary root mean squared level error exceeds .0005707. These numbers concern a specific pooled benchmark in units of capital. They do not supply a lower bound on log RMSE of fitted rules.

## 1. Saving at fixed assets

Use the stock range $36\le K\le50.9$ in ks_path/forecast/forecast.md and all the notation of the pooled note. We work on a full-probability set on which the stock and household results apply on the entire continuation tree. At the same assets $a$, employed and unemployed consumption differ by
$$
 \Delta_i(a)=c_1(Ra+y)-c_0(Ra).
$$
We prove $\Delta_i(a)\le2.37$. Since $y>2.549$, the corresponding savings obey $s_1(a)\ge s_0(a)+.17$. The saving functions are increasing with Lipschitz constants at most $.99R<1.004$.

For $0\le a\le200$ use the directed household kernels in ks_path/forecast/floor.cpp and ks_path/price/upper.cpp with the lower and upper construction in ks_path/tails/tails.md, restricted to one global floor 36 and one global ceiling 50.9. For clarity, at saving $s$ the Euler ordinate is the harmonic mean of child consumptions divided by their corresponding $\beta R'$. Concavity through zero makes $c(R's+e'y')/R'$ weakly decreasing in $R'$ and increasing in $y'$. Thus use the high return and low income at 36 for lower ordinates and the reverse at 50.9 for upper ordinates. A lower ordinate $v$ gives a lower point $(s+v,v)$ by the unit cash Lipschitz bound on consumption. Chords including the origin are lower bounds, and extension at slope .01 is valid. Start with $.01x$ and take 1,250 updates at savings from .001 through .029 by .001 and then multiplying by 1.035, rounded to the nearest hundred-millionth, until reaching 200 or more.

For an upper ordinate $u$, the bound $c(x)\le\max(x-s,u)$ follows by splitting actual saving above and below $s$. Take the minimum over savings in $[0,6],[6,20],[20,100],[100,240]$ spaced by $.002,.01,.1,.2$ respectively. Iterate until integer stabilization, starting with zero at zero saving and 100000 elsewhere. All child cash queries lie below this allowance. Only finitely many valid iterations are needed. For each $n=0,\ldots,19999$ take assets between $n/100$ and $(n+1)/100$. Evaluate the employed upper curve at $R_i(36)(n+1)/100+y_i(50.9)$ rounded out and the unemployed lower curve at $R_i(50.9)n/100$ rounded down. The largest differences are 2.36927470 and 2.35473172.

For $A\ge200$, use the ratio lemma and initial estimate of ks_path/prior/critical/near.md Sections 1–2. Write $d_i(a)=(c_1(Ra+y)/c_0(Ra)-1)_+$. Those results give
$$
 d_i(a)\le1100/a,\qquad
 d_i(a)\le h+(1+h)\max_j (p_0^{ij}-p_1^{ij})d'_j(s_0(a)),\qquad h=y/(Ra).
$$
Here $p_e^{ij}$ is the unemployment transition probability conditional on aggregate transition $ij$. Also $c_0(Ra)\le.031a+6.3$ and $s_0(a)\ge.959a-6.3$. Set $a_0=200$, $a_{n+1}=.959a_n-6.3$, giving $a_{16}>27$. On any sequence of unemployed saving choices starting at $A$, assets at step $n$ are at least $Aa_n/200$ by induction. Use $D_{16,i}=1100/a_{16}$ and iterate backward
$$
 D_{n,i}=2.9/a_n+(1+2.9/a_n)\max_j(p_0^{ij}-p_1^{ij})D_{n+1,j}.
$$
Since $y/R<2.9$, the ratio bound at step $n$ is $(200/A)D_{n,i}$. The test gives $\max_i D_{0,i}<.05$ and hence $\Delta_i(A)<.05(200/A)(.031A+6.3)\le.625$.

## 2. Transporting the order across dates

At a public history write $\mu_e$ for the conditional law of assets given employment type $e$. Put
$$
 D=\inf E[(A_0-A_1)_+]
$$
over all couplings with marginals $\mu_0,\mu_1$. This is a measurable nonnegative quantity. Indeed for any pair the integrand equals the integral over $t\ge0$ of $1_{A_0>t, A_1\le t}$. At each threshold the probability is at least $(\mu_0((t,\infty))-\mu_1((t,\infty)))_+$, and drawing the two quantiles at the same uniform random variable attains that lower bound simultaneously. Thus $D=0$ gives the claimed order and an almost surely ordered coupling.

Let $m_i$ be unemployment mass. On transition $ij$, child conditional asset distributions are mixtures of the two parent conditional saving distributions. The proportions of type-0 parents in the two mixtures are respectively
$$
 r_0=m_i p_0^{ij}/m_j,\qquad r_1=m_i(1-p_0^{ij})/(1-m_j).
$$
Exact conditional flows independent of assets within current type give these weights. Couple the common parts identically. In the remaining mass $r_0-r_1\in(0,.75]$ use the ordered-quantile coupling of parent assets and apply the respective savings. The positive part of the wrong-way difference is at most $1.004(A_0-A_1)_+$ by Section 1. Therefore $D'\le.76D$. Since $D\le50.9/.04$, stationarity implies $ED=0$ and hence $D=0$ almost surely. Applying Section 1 to the ordered coupling proves the stronger saving comparison.

## 3. Conditional Euler losses

Fix transition $ij$ and let $z=p_e a_0+(1-p_e)a_1$ be expected child consumption given a parent of type $e$ at its actual saving, where $a_0,a_1$ now denote child consumptions and $p_e=p_e^{ij}$. Write $z_e$ for the conditional mean of $z$ over parents of that type. Because child consumption increases in saving, $a_1\ge a_0$, and $p_0>p_1$, Section 2 gives $z_0\le z_1$.

Take $v_e=p_e(1-p_e)$ and $v=m_i v_0+(1-m_i)v_1$. The pooled note, Section 3, gives $a_1-a_0\ge d=D_j w(q)$ with $D_B=.0488,D_G=.0387$ and $w(q)=(q/36)^{9/25}$ at next capital $q$. The conditional arithmetic minus harmonic loss is
$$
 v_e\frac{(a_1-a_0)^2}{z+(2p_e-1)(a_1-a_0)}
 \ge v_e\frac{d^2}{z+(2p_e-1)d}.
$$
Indeed the denominator stays positive and the derivative of $x^2/(z+(2p_e-1)x)$ has sign $2z+(2p_e-1)x>0$ on the segment. By Cauchy–Schwarz the population loss is at least
$$
 \frac{v^2 d^2}{E[v_e z]+dE[v_e(2p_e-1)]}.
$$
The expectations here average over parents. Since $v_0>v_1$ and $z_0\le z_1$, $E[v_e z]\le v E[z]=vC'_j$. Also $E[v_e(2p_e-1)]\le-.48v$ for each transition by substitution. Use $C'_j\le U_G(q)$ from the pooled note. On each hundredth $[l,t]\subset[36,50.9]$ the verifier checks
$$
 \frac{w(l)^2}{U_G(t)-.48(.0387)w(l)}>.37 .
$$
Thus the loss is at least $.37vD_j^2$, giving the lower bounds $(54826,18563,63790,19292)$ billionths in order $BB,BG,GB,GG$.

## 4. Comparison with pooled saving

Apply Sections 4–5 of the pooled note with these new lower bounds $L_{ij}$ and $h=(.000610,.0005285)$. All children satisfy $C\le g_i(K)$ as in that proof. At a sequence approaching the infimum $\eta$ of $(g_i(K)-C)/h_i$, if $\eta\le1$, pass to a fixed current regime. The pooled derivative bound and superadditivity of the harmonic mean give
$$
 \eta h_i\ge\left[\sum_j\frac{Q_{ij}1.004}{\eta(h_j-.057h_i)+L_{ij}}\right]^{-1}.
$$
The right side exceeds the left at zero and also at one, with the latter margins exceeding 17 and 37 billionths respectively. Concavity gives a contradiction. Thus $K'-f_i^{\mathrm{pool}}(K)\ge h_i$. Equal stationary probabilities imply the stated level-error bounds.

Run `python3 verify.py` with ks_path beside this directory, using Python 3 and a C++17 g++ compiler. The script reuses the price and Euler code from that archive. The transcript is checked.txt. All decisions are integer or rational comparisons.
