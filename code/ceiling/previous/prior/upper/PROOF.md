# A lower bound on next capital from seven successive employment spreads

## Theorem and inputs

At each date of every strictly stationary sequential equilibrium of the quarterly benchmark, almost surely,
$$
  K'\ge F_i(K)-H_i(K),\qquad H_i(k)=10^{-12}\sum_{n=0}^6 h_{in}((k-45)/9)^n,
$$
with the following rows in order of increasing power, recession first.

~~~text
3086013111157 386462955034 -11666000028 1115238079 -136642453 19624663 -2806286
3108043644709 387238776252 -11726297006 1122507176 -137475591 19862921 -2990139
~~~

This increases the preceding stock floor from `wh_paired/transferred.md` by more than .000010 throughout the support. At capital 40 the increases exceed .000019117 and .000017691. This improvement is under one part per million of current capital at that point.

Use the household and flow assumptions of the archive's `ks_path/pool/pool.md`. There is unit mass, finite-value optimal household choice with log utility, discount factor $\beta=.99$, zero benefits, nonnegative saving, and no additional aggregate shocks. The public state includes regime, the asset and job distribution and the continuation tree. Each finite continuation has positive probability. Exact employment flows apply conditionally on household histories. Strict stationarity suffices. The proof works on a common probability-one set of histories, including all their finite continuations. Previous-date identities can be applied after one date and transferred to date zero by stationarity.

In recession and expansion order let $Q$ have diagonal $7/8$, jobless masses $m=(.10,.04)$, $Y_i=z_i k^{9/25}\ell_i^{16/25}$ with $z=(.99,1.01)$ and $\ell=(1,16/15)$. Write $F_i=.975k+Y_i$, $R_i=F_i'$, $\rho_i=\beta R_i$, $y_i=(32/45)Y_i/\ell_i$, $w(k)=(k/36)^{9/25}$. In transition $ij$, the probabilities $p_0,p_1$ of child unemployment given unemployed and employed parents respectively are
$$
 (3/5,2/45),\ (1/4,1/60),\ (3/4,7/96),\ (1/3,1/36)
$$
in order BB, BG, GB, GG. Integrals use population mass. At a node let $k=K$, $q=K'$, $c_e$ be cash consumption given employment $e$, $s_e(a)=R_i a+e y_i-c_e(R_i a+e y_i)$, $C=F_i(k)-q$, and $\Delta_i(a)=c_1(R_i a+y_i)-c_0(R_i a)$.

Use these archived inputs as premises.

* `ks_path/forecast` gives $36.23<K\le50.9$. Cash consumption is increasing, has slope at least .01 and obeys the household Euler equality as in `ks_path/pool`.
* `ix_households/households.md` gives an ordered coupling in which employed savings exceed unemployed savings by at least .17.
* `wh_paired/sharper.md` gives $\Delta_i(a)\ge D_i^0 w(k)$, $D^0=(.04940,.03902)$. The old polynomial $H^o$ in `wh_paired/transferred.md` bounds $C$ above. Its slope lies between .039 and .048. The proof below does not identify its effective losses with actual one-period losses.

## 1. Wealth and prices

For job states BU, BE, GU, GE respectively, let $h=(577.972,580.952,576.433,578.154)$. At every node,
$$
 c_v(x)\le .01(x+h_v).
$$
Indeed the joint transition probabilities $P_{vu}$ obtained from $Q,p_e$ satisfy
$\sum_u P_{vu}(e_u y_{j(u)}+h_u)/R_{j(u)}\le h_v$ even with wages maximized and returns minimized at 50.9. Start with $c\le x+h_v$. If all child policies satisfy $c_u(x)\le t(x+h_u)$, bound the harmonic mean in Euler by the arithmetic mean to obtain $c_v(x)\le t(s+h_v)/\beta$. Since $s=x-c$, the coefficient improves to $t/(\beta+t)$, which tends to .01 by iteration.

Put
$$
 W=(2.55765,2.54939),\quad
 r=\begin{pmatrix}.999&.9968\\1.001&.999\end{pmatrix},\quad
 \eta=10^{-6}\begin{pmatrix}77&43\\38&49\end{pmatrix}.
$$
We have $y_i\ge W_i w(k)$, $1<R_i$, $\rho_i<1.004$, $s_0(a)\le1.004a$, and $w(q)/\rho_j(q)\ge r_{ij}w(k)$. The saving inequality follows from the .01 slope floor. For the last inequality, in a stock cell $[l,u]$ of width .01 use $q\ge F_i(l)-H^o_i(l)$, since this lower curve increases, and use $k\le u$.

## 2. Tangents to the harmonic mean

Define comparison losses $L_{ij}(x)=10^{-9}(A_{ij}+B_{ij}(x-36))$ with
$$
 A=\begin{pmatrix}62440&20630\\72810&21450\end{pmatrix},
 \qquad B=\begin{pmatrix}136&46\\157&48\end{pmatrix}.
$$
Use $V_j(x)=(H_j(x)-L_{ij}(x))/\rho_j(x)$ and $J_i(x)=(\sum_j Q_{ij}/V_j(x))^{-1}$. The tangent coefficients at $q$ are $\theta_j=Q_{ij}(J_i(q)/V_j(q))^2$. Let $h_{ej}(a)$ denote the harmonic mean over child employment outcomes at saving $s_e(a)$, divided by $\rho_j(q)$. Suppress the public node from arguments. By concavity and homogeneity of the harmonic mean and Euler,
$$
 \gamma_e(a)=\sum_j\theta_j h_{ej}(a)-c_e(R_i a+e y_i)\ge0.
$$
Write $\Gamma=\int\gamma_e(a)\,d\mu$. At zero cash use continuity.

On $[36,53]$, $2<H_i<4$, $.039<H_i'<.048$, $.015<H_G-H_B<.03$, $.992<\rho_j<1.004$, $0<\rho_G-\rho_B<.003$. The numerators of $V_G,V_B$ exceed $1.999$ and differ by .0149 to .0301, with expansion larger. Thus $V_G>V_B$ and $V_G/V_B<1.04$. The tangent sum lies in $[1,1+.04^2]$ since it equals the ratio of the second moment of $1/V$ to its squared first moment. Also $\theta_B/Q_{iB}\ge\theta_G/Q_{iG}$. Consequently the tangent average of any $b_B\ge b_G\ge0$ dominates the ordinary $Q$ average by nonnegative covariance.

## 3. Propagation of a spread with asset dependence

Set $b=.00000035$. For $n=1,\ldots,7$, let
$$
 t_j=(p_0-p_1) r_{ij}D_j^{n-1}+\eta_{ij},\qquad
 D_i^n<\frac{W_i+99\sum_j Q_{ij}t_j}{100}.
$$
Take the right side rounded down to billionths and subtract one more billionth. Values appear in the certificate output. Define
$$
 \delta_n(a)=\big[(D_i^n-ba)w(k)-\Delta_i(a)\big]_+,
 \qquad T_n=\int 1_{e=0}\delta_n(a)\,d\mu,
$$
so $T_0=0$. Primes denote child values. We prove
$$
 T_n\le3\Gamma+\sum_j \frac{\theta_j}{\rho_j(q)}
         \frac{p_0-p_1}{p_0}T'_{n-1,j}. \tag{1}
$$

Consider a positive shortfall. With $x=(W_i-D_i^n)/99$ we have $s_1-s_0\ge(W_i-D_i^n)w(k)$. The increase from $s_0$ to $s_1$ raises both child consumptions in units divided by $\rho_j(q)$ by at least $xw(k)$ by the slope floor. Write $u$ for divided child unemployed consumption at $s_0$, and $d_*$ for the corresponding divided employment spread. Put
$$
 d=\max\left\{ r_{ij}D_j^0 w(k),\,
    r_{ij}(D_j^{n-1}-1.004ba)w(k)-\delta'_{n-1,j}(s_0)/\rho_j(q)\right\}.
$$
Then $d\le d_*$ by the price and saving estimates and the base spread. If the parenthesized coefficient in the second entry is negative, that entry is immaterial. Also $d\le .053w(k)$.

For $H_p$ the two-outcome harmonic mean, the function
$H_{p_1}(u+X,u+X+d)-H_{p_0}(u,u+d)$ increases in $d$ for $X\ge0$: its derivative is
$(1-p_1)((u+X)/(u+X+p_1 d))^2-(1-p_0)(u/(u+p_0 d))^2\ge0$.
Take $X=xw(k)$. Monotonicity and direct subtraction give
$$
 h_{1j}-h_{0j}\ge X+(p_0-p_1)d+
 \frac{d^2}{u+p_0d}\left[v_0-v_1\frac{u+p_0d}{u+X+p_1d}\right],
 \qquad v_e=p_e(1-p_e).
$$
By Section 1, $u+p_0d\le(1.004a+578)/99+.75(.053)(1.14)\le6(1+a/550)$. The square bracket is at least
$$
 f=v_0-v_1\max\{1,p_0(.053)/((W_i-.053)/99+p_1(.053))\}.
$$
The script checks $f(r_{ij}D_j^0)^2>6\eta_{ij}$. As $w(k)\ge1$, this proves a correction of at least $\eta_{ij}w(k)(1-a/550)$, using $1/(1+z)\ge1-z$. The check
$1.004 b(p_0-p_1)r_{ij}+\eta_{ij}/550<b$ therefore yields
$$
 h_{1j}-h_{0j}\ge (x+t_j-ba)w(k)-
       (p_0-p_1)\delta'_{n-1,j}(s_0)/\rho_j(q).
$$
At a shortfall $ba<D_i^n-D_i^0$. The two terms $x+t_j-ba$ are positive and larger in B. Apply the tangent comparison in Section 2 and subtract the two Euler equalities in tangent form. Dropping $\gamma_0\ge0$ gives
$$
 \delta_n(a)\le\gamma_1(a)+
 \sum_j\frac{\theta_j(p_0-p_1)}{\rho_j(q)}\delta'_{n-1,j}(s_0).
$$
This also holds when the shortfall is zero. At the previous transition, the odds of unemployment given each saving and parent type were at most three. Hence the integral of $\gamma_1(a)$ among current unemployed households with population weights is at most $3\Gamma$. Exact flows give the child unemployed population at least the contribution with probability $p_0$ from current unemployed parents. Integrating proves (1).

## 4. Conditional losses

Fix $ij$. Let $z$ and $d_*$ denote the arithmetic mean and employment spread of child consumption at an actual parent's saving $s$ in undivided units. With $t_e=2p_e-1$, the arithmetic minus harmonic loss is at least
$$
 v_e\frac{d_*^2}{z+t_ed_*}\ge v_e[(2\lambda-\lambda^2t_e)d_*-\lambda^2 z]
$$
for $0<\lambda<1$ by completing a square, with the continuous interpretation at zero. For a successor stock cell $[l,u]$ of width .01 use $w_-$ rounded down from $w(l)$. We have
$$
 d_*\ge (D_j^7-bs)w_- -\delta'_{7,j}(s).
$$
A negative coefficient of $w_-$ makes the bound automatic.

Write $f=m_i$, $v=fv_0+(1-f)v_1$, $t=fv_0 t_0+(1-f)v_1t_1$. By the ordered coupling, $E[v_e s]\le v q$ since $v_0>v_1$. The means of $z$ conditional on parent employment differ by at least
$g=.0017+(p_0-p_1)D_j^0 w_-$, employed higher, using the saving separation, .01 slope, returns above one and the base spread. Thus
$$
 E[v_e z]\le v H^o_j(u)-f(1-f)(v_0-v_1)g .
$$
Take
$$
 N=vH^o_j(u)+tD_j^7 w_- -f(1-f)(v_0-v_1)g+vbu w_-,
 \quad M=v(D_j^7-bu)w_-,\quad \lambda=M/N .
$$
In the asset correction use $|t_e|\le1$ and the preceding bound on $E[v_e s]$. In the shortfall term use $v_e\le p_e$ and exact flows to child unemployment. The script verifies $N>M>0$, $2\lambda+\lambda^2<.04$ and $M^2/N>L_{ij}(u)$. Hence the integrated conditional loss is at least
$$
 2\lambda M-\lambda^2 N-.04T'_{7,j}\ge L_{ij}(q)-.04 T'_{7,j}.
$$
The comparison uses the shortfall payment. It does not assert a bare conditional loss of $L_{ij}(q)$.

## 5. Comparing aggregate consumption

Define $S=.04\sum_{n=1}^7 T_n$ and $U=.04\sum_{n=1}^6 T_n$. Since $1.06(.04)7(3)<1$ and $1.06(p_0-p_1)<p_0$, (1) gives
$$
 1.06S\le\Gamma+\sum_j(\theta_j/\rho_j)U'_j .
$$
Combining the conditional bound and the integrated tangent identity gives
$$
 C+1.06S\le\sum_j\frac{\theta_j}{\rho_j(q)}
                (C'_j+S'_j-L_{ij}(q)).
$$
The numerical lemma below shows $v=F_i(k)-H_i(k)\in[36,53]$, $J_i(v)\le H_i(k)$, and $.038<J_i'<.06$ on the comparison interval. Suppose the essential supremum $M$ of $C+S-H_i(k)$ is positive. It is finite by the resource bound and bounded shortfalls. At a node with $e=C+S-H_i(k)>0$ we have $q=v+S-e$ and
$$
 C+1.06S\le J_i(q)+1.011M
 \le H_i(k)+.06S-.038e+1.011M,
$$
using $\sum_j\theta_j/\rho_j\le1.0016/.992<1.011$ and the derivative bounds between $v$ and $q$. This gives $1.038e\le1.011M$, a contradiction upon taking essential suprema. Thus $C+S\le H_i(k)$.

## 6. Numerical lemma and replication

Run `python3 exact.py` with assertions enabled and compare with `output.txt`. The standard library suffices. All tests use exact fractions and integer power comparisons. A 25th root is rounded down at scale $10^{15}$ with both sides tested. An upward output bound adds $2\cdot10^{-15}$ to the lower value after multiplication by productivity. The coefficients are fixed rational candidates. Their selection is immaterial to verification.

For $36\le x\le53$ the polynomial argument has absolute value at most one. Summing absolute nonconstant coefficients proves the bounds in Section 2, $|H_i''|<.0005$, and the uniform improvement over $H^o$ by applying the same test to the difference. The power formulas give $|R'|,|\rho'|<.0007$ and $|\rho''|<.00004$. Thus $0<v'<1$ and $|v''|<.0013$. The code verifies the endpoint range. Since $0<L_{ij}'<.0000002$, the quotient rule gives $1.99<V_j<4.04$, $.038<V'_j<.052$, $|V_j''|<.0008$. The tangent sum proves $.038<J_i'<.06$. For the second derivative use
$$
 J_i''=\sum_j\theta_j V_j''-2 J_i\operatorname{Var}_{\pi}(V_j'/V_j),
 \qquad \pi_j=Q_{ij}J_i/V_j,
$$
where the tangents are now at the evaluation point. The variance is at most $(.052/1.99)^2/4$ by the range bound. Thus $|(H_i-J_i\circ v)''|<.004$. On the grid of step .005 from 36.23 to 50.9, evaluate $v$ upward and bound each $\rho_j(v)$ downward there. This gives a lower bound on $H_i(k)-J_i(v)$ by monotonicity. Subtract $.004(.005)^2/8$ for interpolation over the whole continuum.

### Margins to retain

* Each target in Section 3 was rounded down and reduced a further $10^{-9}$. Keep all nine places in the recursion.
* The smallest human wealth inequality slack exceeds .04012. The wage floors are deliberately tight, especially 2.55765. The smallest verified price ratio slack exceeds .0001568.
* The conditional loss tests have minimum slack greater than $10.9\cdot10^{-9}$ in consumption units. The largest rounded-up penalty coefficient is .039302 against .04.
* The interpolation allowance is $12.5\cdot10^{-9}$. Remaining verified Euler slacks exceed $16.03\cdot10^{-9}$ and $15.91\cdot10^{-9}$. The comparison proof uses these signs without reducing the errors by numerical optimization.
* The inherited inputs retain their own margins and review status. No new independent verification of the entire older archive is claimed.
