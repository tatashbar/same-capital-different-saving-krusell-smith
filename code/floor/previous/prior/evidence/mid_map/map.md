# Lower bounds from past aggregate shocks

Use the stationary log benchmark and slopes in ix_paths/variance.md. Set $d_B=b,\ d_G=g$ and write the prediction as $f_i(x)=x+d_i(z-x)-p1_{i=B}$ in log capital. Here $p=\Delta$. The error is $\epsilon=X'-f_i(X)$ and $R$ denotes its unconditional RMS. The lower bounds apply to $R$ and almost sure sample liminfs.

For the illustrative forecasting rule with $b=.035,\ g=.037$, expansion fixed capital $42.46$ and recession fixed capital $36.61$, we obtain **$R\ge2.614$ ppm**. For the same expansion rule and slope pair with exact spread $.005190$ we obtain **$R\ge2.524$ ppm**. One ppm means $10^{-6}$ in log units. The proof permits disconnected stationary supports and uses full household optimality through the conditional loss floors of wh_paired/sharper.md.

## 1. A formula on the whole middle interval

For $.034\le b\le.036$, $.037\le g\le.039$, $3.740\le z\le3.800$ and any $p$, let $L,U$ be the spread functions of wh_paths/age.md. Two lower bounds in ppm are
$$
 \frac{31.3+10^6 r(p-U)}{.626},\qquad
 \frac{31.3+10^6 s(L-p)}{.626}.
$$
Take $r=.144$ for $p\ge U$ and $.191$ otherwise. Take $s=.116$ for $p\le L$ and $.133875$ otherwise. The upper spread proof gives $31.3\cdot10^{-6}\le2E[C\epsilon]-B(p-U)$ with $.144<B\le.191$. In the lower test $-.133875\le B\le-.116$, since $B$ is an off-target conditional coefficient and $1.007/8+.008=.133875$. Both norms are below .313. Cauchy gives the formulas even inside the previously unexcluded interval.

Take $c=(b+g+6bg)/(1+3g)$. By ix_moments/moments.md and wh_paired/transferred.md, $3.670900481\le\mu=EX\le3.73056$ and $|p-c(z-\mu)|\le2R$. Hence also
$$
 R\ge\frac12\max\{p-c(z-3.670900481),\ c(z-3.73056)-p\}.
$$
The program screen.py takes the maximum of these tests and the applicable one-regime tests from wh_paired/transferred.md, adding squared contributions from disjoint regimes. A zero entry means the test does not settle that case.

## 2. A local Euler test

For the history calculations assume also $.003\le p\le.0065$ and $z-p/b\ge3.58$. Thus actual and predicted input and output logs lie in $[3.58,3.94]$ when the inputs lie there. Write
$$
 N_i(x)=.975+A_i e^{-.64x},\quad A=(.99,1.01(16/15)^{.64}),
 \quad r_j(y)=.99(.975+.36A_j e^{-.64y}),\quad
 u_j(y)=\exp(f_j(y)-y),\quad T_j=(N_j-u_j)/r_j .
$$
Use the actual conditional loss floors $\ell_{ij}=10^{-9}(57224,19072,66715,19830)$ in row order from wh_paired/sharper.md. Set
$$
 t_{ij}=1+\delta(1-Q_{ij})(1_{j=B}-1_{j=G}),\qquad W_{ij}=Q_{ij}t_{ij}^2 .
$$
The weighted mean of $t$ in each row is one. Thus the harmonic mean of positive inputs $v_j$ under $Q_{ij}$ is at most $\sum_j W_{ij}v_j$ by Cauchy. Use $\delta=.006$ in tilt.py and zero in history.py. Define
$$
 A_i^*(x,y)=1-N_i(x)e^{x-y}+
 \sum_jW_{ij}\big(T_j(y)-\ell_{ij} e^{-y}/1.004\big).
$$
In history.py replace $e^{-y}$ in the loss term by the smaller constant $1/50.9$, valid at actual successor stock. The integrated harmonic Euler inequality uses child inputs $(C'_j-\ell_{ij})/r_j(y)$. Divide by actual successor stock $e^y$ and use $C'_j/e^y=N_j(y)-u_j(y)\exp(\epsilon')$, $r_j(y)\le1.004$, and $\exp(\epsilon')\ge1+\epsilon'$. This gives
$$
 A_i^*(x,y)\ge E_t[w_{ij}(y)\epsilon'],\qquad w_{ij}(y)=t_{ij}^2u_j(y)/r_j(y).
$$
Write $h_i(x)=A_i^*(x,f_i(x))$ and $a_i(x)=\partial_y A_i^*(x,f_i(x))$. Concavity in $y$ now gives
$$
 -h_i(X)\le a_i(X)\epsilon-E_t[w_{ij}(X')\epsilon'] .
$$

For $\delta=0$, ix_paths/verify.py gives $1.039349\le a_i\le1.055463$, $.992\le w_{ij}\le1.007$, $|T'_j|\le.125$, $|T_j''|\le.057$. With the tilt the sum of absolute weight changes times .125 is below .000349. The new exponential loss term and its first two derivatives have magnitude below .000003 since $\sum_jW_{ij}<1.001$, $\ell_{ij}<.000067$ and $e^y>35$. Thus $1.039\le a_i\le1.056$ in both versions. The tilted weights give $.981\le w_{ij}\le1.018$. The second derivative in $y$ is at most $-.975e^{-.36}+1.001(.057)<0$. Also
$$
 |h_i''|\le1.052\big(.975(.04)^2+.108(.64)^2\big)+1.001(.057)+.000003<.11
$$
by the stock derivative calculation of ix_paths/variance.md.

Enclose $h_i$ every .001 by the two directed exponential tests, using a 25th-power bracket for $A_G$ of width $10^{-12}$. The quotient $T$ rises with the productivity term at fixed $u$. An upper bound on the largest absolute secant slope plus .00011 bounds the Lipschitz constant $L_h$ by the mean value theorem. Interpolate the lower bounds on $-10^9 h_i$ after subtracting $10^9(.11)(.001)^2/8=13.75$. Round down at the endpoints and at the interpolation output. Use the positive part of the result as an integer weight $l_i(y)$. At every point receiving positive weight we have $-h_i(y)\ge10^{-9}l_i(y)$.

## 3. A stock index driven by the same shocks

Start an auxiliary index at $m/2$. At step $n$ in regime $i$ send index $k$ to the nearest integer to $(1-d_i)k+mb1_{i=B}$, breaking ties toward the even integer. Define $Y_n=z-pk/(bm)$ at the pre-update index. This is the forecast recursion up to a rounding error of at most $p/(2bm)$. Coupling to actual stock with the same aggregate shocks, Minkowski gives
$$
 \|X_n-Y_n\|_2\le D+R/b,\qquad D=.36(1-b)^T+p/(2b^2m)
$$
for $n\ge T=290$. Indeed the initial distance is at most .36 and the recursion contracts at rate at most $1-b$ before the forecast error and rounding error are added.

For $N=140$ successive terms choose one of two multiplier sequences. In score use $\lambda_n=l_{i_n}(Y_n)$ for $T\le n<T+N$. In switches use $T+1\le n\le T+N$, multiplying $l_{i_n}(Y_n)$ by 10 if the regime persisted and by a selected integer from 0 to 10 if it changed. Put $\lambda=0$ elsewhere. All multipliers are nonnegative and known at the decision date. Define
$$
 G=N^{-1}\sum_n E[\lambda_n l_{i_n}(Y_n)],\quad
 A=L_h\sqrt{N^{-1}\sum_n E\lambda_n^2},\quad
 B=\sqrt{(N+1)N^{-2}\sum_n E(\lambda_n a_{i_n}(X_n)-\lambda_{n-1}w_{i_{n-1},i_n}(X_n))^2}.
$$
There are $N+1$ terms for $B$, including an extra date after the last positive-weight opportunity. Multiply the Euler inequalities by $\lambda_n$, sum, shift the future term by one date, and divide by $N$. The left side is at least $10^{-9}G-A(D+R/b)$ by the Lipschitz inequality and Cauchy across histories and dates. Applying Cauchy to the right side gives at most $BR$. Therefore
$$
 R\ge\frac{10^{-9}G-AD}{B+A/b}
$$
whenever the denominator and numerator are positive. For certification we replace $G$ by a lower and $A,B$ by upper bounds.

## 4. Exact propagation and sample validity

Initialize mass $10^{16}/2$ in each regime. At each step move mass to successor indices, then divide in proportions $7/8,1/8$ for persistence and switching. Round both resulting masses down after summing each destination. These are lower bounds. For each step the deficit is exactly the initial total minus the sum of retained masses. The arrays start, hist, end contain the masses at $T$, the sum over $T$ through $T+N-2$, and masses at $T+N-1$. In switches these are distributions one date before the corresponding multiplier, so apply the next transition exactly, and one more for paired coefficients.

Use retained masses for $G$, add any missing mass times the largest squared multiplier for $A$, and for $B$ multiply the missing mass by $(1.056\max\lambda)^2$, valid since the coefficient is a difference of nonnegative terms. For retained mass take the larger squared coefficient at $(a,w)=(1.056,w_{\min})$ or $(1.039,w_{\max})$. The first and last terms use only the upper endpoint of $a$ and $w$, respectively. All square roots are rounded upward using integer square roots. For sample limits start a copy at every possible date and average over starts. Each of the finitely many offsets has the same limiting sample RMSE on a subsequence approaching the liminf, since logs are bounded for fixed coefficients. Each conditional Euler expectation can be replaced by the realization by the strong law for bounded martingale differences. The lower test quantities involving only the finite shock words converge by word frequencies. Thus the same inequality holds. This applies simultaneously to the finite tabulated coefficients.

## 5. Reproduction

Run python3 screen.py, table.py, history.py and tilt.py separately in this directory with assertions enabled, and compare to the same-stem text files. The public formula screen.py accepts optional rational inputs $b,g,z,p$ in that order. The large table reports integer **billionths** (ppb) rounded down. Its rows give $1000z$ and its columns $10^6 p$. It takes the larger of the formula screen and the history score at $m=5000$, skipping the latter when the screen alone reaches 50 ppm. No interpolation of the table is claimed.

For the fitted examples use $z_*=3.748562456275$ and $p_*=.005188436020$. The exponentials bound the errors of $z_*$ and $z_*-p_*/b$ relative to the two exact fixed logs by $10^{-12}$ and $10^{-12}/b$. Thus the two forecast intercept errors are below one ppb even when using exact spread .005190 instead. Subtract one ppb from the rounded-down maximum over switch weights. At $m=20000$ without tilt the results are 2293 and 2210 ppb. At $m=30000$ with tilt they are 2614 and 2524 ppb. In each case half weight on a switch attains the printed maximum. Searches for design choices used floating point. All acceptance calculations use integers or rational arithmetic.
