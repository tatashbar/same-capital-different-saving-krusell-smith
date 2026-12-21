# A forecast test using the length of the current run

Use the stationary log economy, support bounds, slopes and notation of ix_paths/variance.md. In particular $b=1-b_B$, $g=1-b_G$ are the slope deficits, and $z=a_G/g$, $\Delta=bz-a_B$. A unit of one ppm is $10^{-6}$ of natural log capital.

**Spread.** For $3.740\le z\le3.800$, a stationary log RMSE below 50 ppm requires $L(z)<\Delta<U(z)$, where
$$
\begin{aligned}
 U(Z)&=.005525+.0065(Z-3.740)+.074(b-.036)-.062(g-.037),\\
 L(Z)&=.004805-.0152(Z-3.740)+.040(b-.034)-.062(g-.039).
\end{aligned}
$$

**Mean.** For every $3.740\le Z\le3.800$, every forecast with $z\ge Z$ and any recession intercept has log RMSE at least 50 ppm if
$$
 EX_t\le m(Z)=3.66360+.91(Z-3.740).
$$
For example, at $Z=3.780$ this requires $EX_t\le3.70000$. Both statements hold along sample subsequences with convergent empirical mean and RMSE, uniformly for rules chosen from each sample, using the limiting mean in place of $EX_t$.

## Three weighted Euler tests

Use the reference forecast from variance.md with parameters $(Z,p)$ and the original slopes. Let $e_t^*$ denote its error. For the upper and lower spread endpoints take $Z=z$. The mean test can use any $Z$ as above. The table shows the target state $i$, reference spread $p$ and verified lower margin $m_0$ in ppm.

| Test | $i$ | $p$ | $m_0$ |
|---|---|---|---:|
| Upper spread | B | $U(Z)$ | 31.3 |
| Lower spread | G | $L(Z)$ | 31.3 |
| Mean | B | $.005400+.0063(Z-3.740)+.080(b-.034)$ | 35 |

Write $r=7/8$, $d=d_i$ and $a=1-d$. For target B use $(c,u)=(.2,.6)$ and for target G use $(.7,.85)$. At a target date let $n$ be the number of consecutive preceding quarters also in the target regime. Conditional on the current regime being $i$, $n$ has probabilities $(1-r)r^n$. Put
$$
 M=\frac{1-r}{1-ru},\qquad \lambda_n=1+c-cu^n/M.
$$
The weight $\Lambda_t$ equals $\lambda_n$ at target dates and zero otherwise. It starts below one after a switch and rises with the length of the run. The conditional mean of the weight on target dates is one. This reduces the contribution of the first target date, when the lagged Euler coefficient is zero.

Keep the symbols $h_i,a_t^*,w_j$ for the reference Euler residual and derivatives from variance.md. Write $D=b+g+6bg$,
$$
 H=-7cd(1-u)/(1-rau),\qquad J=7cg(1-u)/(1-rau),
$$
and set $F_B=1+6g+J$ for B tests and $F_G=1-J$ for the G test. Define
$$
 \widetilde M_i=Z-pF_i/D,\qquad
 q_B=-.00060+.20(.036-b)+.12(g-.037),\qquad
 q_G=-.00051+.20(.039-g)+.12(b-.034).
$$
The scalar certificate below gives
$$
 h_i(x)\le-m_0\,10^{-6}+q_i(x-\widetilde M_i)
 \quad(3.58\le x\le3.94).
$$
By variance.md the true Euler inequality implies, on target dates,
$$
 m_0\,10^{-6}\le q_i(X_t-\widetilde M_i)+a_t^*e_t^*
 -E_t[w_{i_{t+1}}(X_{t+1})e^*_{t+1}].
$$

## Accounting for the age of a run

Let $E_i$ denote conditioning on current regime $i$, $\mu_i=E_iX_t$, $\eta_i=E_i e_t^*$ and $x_i=Z-p1_{i=B}/d_i$. Define
$$
 A_n=c\left(\frac1{1-ra}-\frac{u^n}{M(1-rau)}\right).
$$
Then $A_n-raA_{n+1}=\lambda_n-1$ and $(1-ra)A_0=H$. At a continuing target date, $X_t-x_i=a(X_{t-1}-x_i)+e^*_{t-1}$. Conditional on a target regime the probability of continuation next quarter is $r$, independently of current quantities. Shifting the continuing terms one date therefore gives
$$
 E_i[(\lambda_n-1)(X_t-x_i)]
 =(1-r)A_0 E_i[X_t-x_i\mid n=0]+rE_i[A_{n+1}e_t^*].
$$
Indeed $E_i[A_n(X_t-x_i)]$ splits into the entry term and $rE_i[A_{n+1}(a(X_t-x_i)+e_t^*)]$. The entry mean multiplied by $1-r$ equals $(1-ra)(\mu_i-x_i)-r\eta_i$ by the same split without weights. Thus
$$
 E_i[\lambda_n X_t]=\mu_i+H(\mu_i-x_i)+rE_i[(A_{n+1}-A_0)e_t^*].
$$
From variance.md let $R=D^{-1}\begin{pmatrix}1+6g&1\\1&1+6b\end{pmatrix}$ and $M_i^0=Z-pR_{iB}$. We have $\mu_i-M_i^0=(R\eta)_i$. Substitution gives $\widetilde M_i=M_i^0+H(M_i^0-x_i)$ and
$$
 E_i[\lambda_n(X_t-\widetilde M_i)]=(1+H)(R\eta)_i+rE_i[(A_{n+1}-A_0)e_t^*].
$$

Multiply the Euler inequality by $\Lambda_t$, average and shift the future term. Using the identity just proved gives
$$
 \tfrac12m_0\,10^{-6}\le E[C_t e_t^*],\qquad
 C_t=\Lambda_t a_t^*-\Lambda_{t-1}w_{i_t}(X_t)+P_t,
$$
where
$$
 P_t=q_i\{(1+H)R_{i,i_t}+1_{i_t=i}r(A_{n+1}-A_0)\}.
$$
The last term involving $n$ is zero off target.

## Norm estimates and intercepts

By direct substitution $0<1+H<1$, $0\le r(A_{n+1}-A_0)<5$ and $-.00060\le q_i\le.00013$. Thus $-.013<P_t<.003$ everywhere and $|P_t|<.008$ off target. We have $1.039\le a_t^*\le1.056$ and $.992\le w_j\le1.007$ by the directed checks in variance.md. On entry $\lambda_0\ge.265$. On continuation $1.039\lambda_{n+1}-1.007\lambda_n>.013$, since for $\lambda_n\ge1$ the difference is at least .032, and below one the increment is at least $(1-u)c\ge.08$. So $C_t$ is positive on target dates.

Let $E_n$ denote expectation in the geometric age law. Conditioning on entry, continuation, exit and two successive off-target dates yields
$$
 2E C_t^2\le (1-r)(1.056\lambda_0+.003)^2+
 rE_n(1.056\lambda_{n+1}-.992\lambda_n+.003)^2
 +(1-r)E_n(1.007\lambda_n+.008)^2+r(.008)^2 .
$$
Each square is integrated using $E_nu^n=M$, $E_nu^{2n}=(1-r)/(1-ru^2)$. Bounds on $EC_t^2$ are .095945 for B and .097377 for G, both below $.313^2$.

Set $B=2E[C_t1_{i_t=B}]$. For B tests $.144<B\le.191$ using $1.039-r(1.007)-.013$ and $1.056-r(.992)+.003$. For the G test $B\le-.992/8+.008<0$. Since $e_t^*=e_t+d_{i_t}(z-Z)-(\Delta-p)1_{i_t=B}$, the two spread tests with $Z=z$ give $E[C_t e_t^*]\le E[C_t e_t]$ if the specified endpoint is violated or attained. Cauchy gives the 50 ppm bound.

For the mean test use $k=(1+3b)/(1+3g)$ as in ix_paths/combined.md. The inequality $p(1+3g)<(Z-m(Z))D$ holds at the corners in $b,g,Z$ and hence throughout by separate affinity. The conditional mean identity then gives $\eta_B+k\eta_G<0$. Put
$$
 W_t=C_t-B(1_{i_t=B}+k1_{i_t=G}).
$$
Then $E[W_t e_t^*]\ge E[C_t e_t^*]$, $E[W_t1_{i_t=B}]=0$ and $E[W_t1_{i_t=G}]<0$ since $2E[C_t1_{i_t=G}]\le-.992/8+.008$. Thus $E[W_t e_t]\ge E[W_t e_t^*]$ for $z\ge Z$. Expanding the square and using $0<k<1$ gives
$$
 E W_t^2= E C_t^2+\tfrac12(k^2-1)B^2-2kBE[C_t1_{i_t=G}]
 \le .095945+.191(1.007/8+.008)<.35^2 .
$$
Cauchy gives the result with 35 ppm in the table.

## Samples

The history weights and their geometric moments obey the exogenous chain law of large numbers. For instance truncate the age at an integer, use finite word frequencies, then let the integer grow since $u^n$ vanishes uniformly in the tail. The age before the start of the sample affects only the first run. The shifted identities use the martingale difference law for the next regime indicator minus its transition probability multiplied by bounded current quantities (including $A_{n+1}$, current error and successor log stock). Use the same law for the weighted conditional Euler term. The reference parameters form a compact set. All these functions are uniformly Lipschitz in the parameters, including $A_n$ since $u$ is fixed. Finite nets give uniform vanishing remainders as in variance.md. In the mean test use the empirical conditional average of $C_t$ in recession for $B$ so cancellation of the unrestricted bad intercept is exact. All strict signs and the norm bounds used with Cauchy persist in the limit. For a bounded sample RMSE the actual intercepts are bounded by the stock bounds and regime frequencies. Hence one can also pass to a convergent subsequence of coefficients to apply any of the three tests, with equality at a limiting endpoint allowed.

## Exact arithmetic

Run python3 age.py with ix_paths as a sibling directory. The program imports its directed exponential and Euler evaluations. All checks use integers and fractions. The weight and coefficient choices were explored in floating point.

Check the upper bound of $h_i(x)-q_i(x-\widetilde M_i)$ on spacings $1/400$ in $x$, $.001$ in $b,g$, $.01$ in $Z$. The inherited stock curvature bound is .11. For either slope derivative the moving argument of $A_i$ and the direct log forecast derivative at fixed argument both have absolute value at most .34, since $|p_r|\le.09$ and $|Z-y|,|Z-x|\le.24$. From the quotient derivatives of variance.md, the pure slope curvature of $h_i$ is bounded by
$$
 (1.2+1.05)(.34)^2+2(.34)(1.05+.07(.34))<1.1 .
$$
For the $Z$ derivative both argument and direct log derivatives are at most .055 and are independent of the stock argument. Hence the pure curvature bound is $(1.2+1.05+.14)(.055)^2<.008$.

For either slope variable $s$, the formula for $F_i$ gives $|F_i|<1.35, |F_{i,s}|<9, |F_{i,ss}|<21$ by differentiating the linear numerator over $1-rau$, which is at least .475 for B and .256 for G. Since $D>.078$, $D_s\le1.24$, $p<.0065$, differentiate $D(Z-\widetilde M_i)=pF_i$ once and twice. This gives
$$
 |\widetilde M_{i,s}|\le(.09(1.35)+.0065(9))/.078+
 .0065(1.35)(1.24)/.078^2<4.2,
$$
$$
 |\widetilde M_{i,ss}|\le(2(.09)(9)+.0065(21)+2(1.24)(4.2))/.078<157 .
$$
Thus the correction adds at most $.4(4.2)+.0006(157)<1.8$ to each slope curvature and zero to stock and reference-capital curvature. Iterated linear interpolation costs at most
$$
 \frac18\left(.11/400^2+5.8/1000^2+.008/100^2\right).
$$
The three post-interpolation lower margins rounded down in billionths are 31,313, 31,865 and 35,075.
