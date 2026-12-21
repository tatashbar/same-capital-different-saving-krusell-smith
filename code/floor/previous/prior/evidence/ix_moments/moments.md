# A stationary mean bound and the high intercept case

Use the stationary quarterly log model of ks_path/forecast/forecast.md, including its bounds $36.23<K_t\le50.9$ and lower household consumption curves. No second moment of household assets is required.

**Results.** Write $X_t=\log K_t$. We prove
$$
 E X_t\le 3.73056,\qquad
 \limsup_{n\to\infty}n^{-1}\sum_{t<n}X_t\le 3.73056\quad\text{almost surely}.
$$
This is a geometric mean bound. For forecasts
$$
 \widehat X_{t+1}=X_t+d_{i_t}(z-X_t)-\Delta 1_{\{i_t=B\}},\quad
 .034\le d_B\le.036,\quad .037\le d_G\le.039,
$$
with any $\Delta$ and $z\ge3.824$, the stationary log RMSE and almost sure liminf of sample log RMSE are at least .000050, or .0050% in log percentage units. The sample result is uniform over these fixed-coefficient rules. This theorem alone leaves smaller $z$ open.

## 1. A potential for unbounded household wealth

Use the joint transition matrix $P$ in ks_path/forecast/common.py, in order $B0,B1,G0,G1$ with 1 denoting employment. Define $V_v$ for joint state $v=(i,e)$ by column $v$ of pot.txt in hundred-millionths, starting at zero assets with step $1/5$ through 200. Interpolate linearly and extend at slope 1. The differences are nonnegative, nondecreasing and at most $1/5$ in capital units. Thus each function is increasing, convex and 1-Lipschitz. The coefficients were found numerically. Only the exact checks below enter the proof.

Take $l=h/50$, $u=(h+1)/50$, $1811\le h\le2544$, and current $K\in[l,u]$. Round $R_i(l)$ and employed earnings $y_i(u)$ upward to multiples of $10^{-8}$, denoted $r,y$. For asset knot $a$ form
$$
 x=\lceil10^8(ra+ey)\rceil/10^8,\qquad
 s_v^+(a)=x-\lfloor10^8 L_v(l,x)\rfloor/10^8,
$$
using the lower cash consumption table of ks_path/forecast/forecast.md. Actual saving $s_v(a)$ is no greater because true saving increases in cash, actual cash is at most $x$, and true consumption at $x$ is at least $L_v(l,x)$. Put
$$
 \theta=1-.99r-10^{-6}\max(0,2000-h).
$$
Compute an upper bound $M_v$ on the maximum over the knots of
$$
 \sum_w P_{vw}V_w(s_v^+(a))-V_v(a)+\theta a.
$$
With true saving replacing $s_v^+$, the first term is convex by convexity of saving and monotone convex composition. The other terms are affine between knots. Thus $M_v$ bounds the expression with true saving throughout each segment. Above 200 the first term increases at slope at most $.99R_i(K)$ since consumption rises by at least .01 per unit of cash. The other terms have slope $\theta-1\le-.99R_i(K)$. This proves the bound up to infinity.

Let $m_B=.10,m_G=.04$ be unemployment fractions. Let $H_t$ be the population mean of $V_v(a)$. It is uniformly bounded by the unit slope bound and population mean wealth $K_t\le50.9$. Integrating the inequality using exact employment flows and mean assets $K_t$ gives
$$
 E_t H_{t+1}-H_t\le m_i M_{i0}+(1-m_i) M_{i1}-\min(\theta l,\theta u)=D_i(h).
$$

For every cell the verifier gives
$$
 \log u +D_i(h)/.86 \le c_i,\qquad c_B=3.677924,\quad c_G=3.783193.
$$
It uses the original integer cash engine with 1,250 iterations. Write $S=10^8$ and $D=11520$, so $DP$ is integral. In certify.py the mixed potential at rounded saving is rounded up to units $1/(DS)$, the variable theta represents $100S\theta$, and the knot expression uses units $1/(500DS)$. For $\log u=5\log 2+\log(u/32)$ use $b=(x-1)/(x+1)$ for each logarithm and
$$
 \log x\le2\sum_{j=0}^{11}\frac{b^{2j+1}}{2j+1}
             +\frac{2b^{25}}{25(1-b^2)}.
$$
Here $0\le b\le1/3$ and the geometric series bounds the remainder. Stationarity cancels expected drift. Regime frequencies of one half give $(c_B+c_G)/2=3.7305585$. Along a path $H_{t+1}-E_t H_{t+1}$ is a bounded martingale difference with almost sure average zero, so the telescoping sum gives the same bound for the limsup.

## 2. Conditional means and forecast intercepts

Let $\mu=EX_t$, $x_i=E[X_t\mid i_t=i]$, $e_i=E[\epsilon_t\mid i_t=i]$ with $\epsilon_t=X_{t+1}-\widehat X_{t+1}$. Let $m$ be expected log growth given expansion. By stationarity the recession mean growth is $-m$. The next stock is decided before the new regime, so $x_G=[7(x_G+m)+(x_B-m)]/8$. Hence $x_G=\mu+3m$ and $x_B=\mu-3m$. Substitution gives

$$
 m=\frac{d_G(z-\mu)+e_G}{1+3d_G},\qquad
 \Delta=\left(d_B+\kappa d_G\right)(z-\mu)+e_B+\kappa e_G,\qquad
 \kappa=\frac{1+3d_B}{1+3d_G}\le1.
$$
If RMSE is at most .000050, $|e_B+\kappa e_G|\le2(.000050)$ by Cauchy and conditional Jensen. The coefficient of $z-\mu$ is increasing in each $d_i$ and exceeds .0707. Thus for $z\ge3.73056$,
$$
 \Delta\ge.0707(z-3.73056)-.0001.
$$
In particular, taking $Z=3.824$, $p=.006505$, we obtain $\Delta>p+.0707(z-Z)$ whenever $z\ge Z$.

## 3. Recession Euler test

Use the notation of ks_path/history/paired.md, with reference parameters $Z,p$ above and the same slopes as the tested rule. Denote the reference forecast error by $\epsilon_t^*=\epsilon_t+(z-Z)d_{i_t}-(\Delta-p)1_{\{i_t=B\}}$. In particular $\epsilon_t^*\le\epsilon_t$ in recession and $\epsilon_t^*\ge\epsilon_t$ in expansion.

Using the aggregate Euler inequality and the concavity check below, the calculation of that note with multiplier $I_t=1_{\{i_t=B\}}$ yields
$$
 E[-I_t h_B(X_t)]\le E[B_t\epsilon_t^*],\qquad
 B_t=I_t a^*_t-I_{t-1}w_{i_t}(X_t).
$$
Here $a^*_t$ is the partial derivative of $A_B$ in next log stock at its reference prediction, and $h_B$ is $A_B$ evaluated there. For the reference rule we verify

$$
 h_B<-39\cdot10^{-6},\quad 1.012<a^*_t<1.097\ (i_t=B),\quad
 .98<w_i<1.02,\quad w_B<1.012
$$
at actual stock inputs. Hence $B_t\ge0$ in recession and $B_t\le0$ in expansion, so $B_t\epsilon_t^*\le B_t\epsilon_t$. The absolute coefficient for ordered regime pairs $BB,BG,GB,GG$ is bounded by $.117,1.02,1.097,0$ respectively. Their probabilities $7/16,1/16,1/16,7/16$ imply $\|B_t\|_2<.39$. The left side above exceeds $.000039/2$, while the right side is bounded by $.39(.000050)$. This contradiction proves the claim.

For a sample path, take any sequence of sample lengths tending to infinity and fitted rules with RMSE bounded by .000050. Eventual regime frequencies above $1/4$ and bounded actual stocks force the two fitted intercepts to stay bounded by the triangle inequality. Extract a subsequence with convergent coefficients and convergent empirical conditional moments of the bounded actual logs through order two. The displayed formulas for conditional means hold in this limit, since $X_{t+1}(1_{\{i_{t+1}=G\}}-Q_{i_tG})$ has vanishing average by the bounded martingale difference law and the endpoint terms vanish. The reference Euler inequality passes to empirical limits by the same bounded martingale argument as ks_path/history/paired.md, using a finite net over the compact slope rectangle. The coefficient signs apply at the limiting parameters and the empirical norms obey the same bounds by regime pair frequencies. This gives the same contradiction. No ergodicity of the wealth process is needed.

## 4. Rechecking the recession test

Run python3 certify.py and python3 high.py in this directory, with ks_path as its sibling. The latter uses the rational exponential bounds and upper residual formula in ks_path/history/paired.py. For $3.58\le x\le3.94$, write $u=d_B(Z-x)-p$. Then $-.011<u<.003$ and both $x+u$ and the realized next log stock belong to $[3.56,3.96]$. On the latter interval,
$$
 .078<s_i<.109,\quad .988<f_i<1.011,\quad .992<r_i<1.005.
$$
The first and second derivatives of $T=(.975+s-f)/r$ follow from $rT'=-.64s+d_i f-r'T$ and $rT''=.64^2s-d_i^2 f-r''T-2r'T'$. Substitution gives $0<T<.1$, $-.037<T'<0$, $|T''|<.054$. Consequently $A_{B,yy}\le-.975e^{3.58-3.96}+.054<0$ and at the forecast $|A_{B,yy}|<1.16$. Bounding $A_{B,y}$ by adding the weighted $T'$ terms to $N_B(x)e^{-u}$ gives the claimed derivative bounds. Use $w_i=f_i/r_i$, and $f_B\le e^{.003}$ on the actual stock interval for the sharper $w_B$ bound.


Use stock spacing $1/400$ and both slope endpoints. The pure second derivative of $h_B$ in $x$ has magnitude at most $(.975(.036)^2+.109(.64)^2)e^{.011}+.054<.11$. At fixed $y$ either slope has direct second derivative bounded by $1.02(.27)^2<.08$ since $|Z-y|<.27$. For $d_B$ the moving argument adds terms of magnitude at most $1.16(.27)^2+2(1.02+.07(.27))(.27)$, since $|w_i'|<.07$. The total bound for $d_B$ is .75. Add the pure interpolation errors $(.11/400^2+.83/500^2)/8$ to the largest grid upper bound. The resulting upper bound rounded up in billionths is $-39861$.

