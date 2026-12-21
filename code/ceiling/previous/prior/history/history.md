# Lemma C. Three bounds on dependence on history

**Scope.** Take any strictly stationary sequential equilibrium of the quarterly zero-benefit model in the supplied notes. The population and contingent continuation tree may be part of the public state. Employment transitions are exact conditional flows independent of assets within the parent type. Regimes are the only new aggregate shocks. Require positive finite aggregate capital and finite-value household optimization. There is no assumption that capital identifies the population or the continuation tree. The first estimate holds at almost every date along the stationary path. The second controls both stationary RMS and almost sure upper time RMS. The last applies to any two price trees in the specified price range.

The **job-label component** of consumption can be recovered using the last 20 quarters of public policies, regimes and unlabelled asset laws to within **0.079 ppm** in next log capital. Recovering the **whole distribution's contribution**, with the linear wealth term evaluated at the actual capital, has a separate bound of **82.876 ppm** after 500,000 quarters or **6.780 ppm** after one million. This latter estimate needs public policies, prices and regimes over the replay interval but no earlier distribution. An additional 2,000 quarters of contingent price depth at every evaluation can replace infinite-horizon policies for an added **0.145 ppm**. These estimates concern truncation. None is an error guarantee for a forecast based only on current capital and regime.

## Assumptions imported from the notes

Use the model and exact transition table in `ks_path/pool/pool.md`, Section 1. The notation is $i,j=B,G$, $Q_{ii}=7/8$, unemployment masses $m_B=.10,m_G=.04$, and $p_e^{ij}$ the probability of child unemployment given current status $e=0,1$ (unemployed, employed). Write $K$ for capital, $q$ for next capital, $C$ for aggregate consumption, $F_i(K)=.975K+Y_i(K)$ with $Y_i=z_i K^{.36}L_i^{.64}$, $z=(.99,1.01)$, $L=(1,16/15)$, $R_i=.975+.36Y_i/K$, $y_i=(32/45)Y_i/L_i$, $\beta=.99$ and $\rho=\beta R$. Market clearing gives $C=F_i(K)-q$.

* From the household results summarized in that section and the tails appendix, on each fixed continuation tree the cash policy $c_e$ is concave, through zero, with all slopes in $[.01,1]$, and $c_1(x)\ge c_0(x)$. At saving $s=x-c_e(x)$ the Euler equality is $c_e(x)=J_e(s)$, where $J_e$ is the harmonic mean over child states of $c'_{e'}(R's+e'y')/\rho'$. Use the continuous extension of harmonic means at zero.
* From `ks_path/forecast/forecast.md`, $36.23<K\le 50.9$, $C\le V_i(K)$ for its stated increasing polynomial, and $|f_i(K)/q-1|\le r_i$ for its affine rules $f=(1.32703+.967818K,1.46314+.969074K)$ and $r=(.004431,.003716)$. No lower error bound, mean-capital estimate or stochastic ordering is used. We rederive the spread comparison used in the pooled proof, with the sharper constants of `wh_paired/spread.py`.

All ingredients are evaluated on a full-probability set including every finite descendant, permissible because regime transitions are positive. One may use a two-sided stationary extension. On one-sided paths a fixed number of initial quarters can be dropped in all sample limits.

## C1. The transient employment-label contribution

Write $s_e(a)=Ra+ey-c_e(Ra+ey)$ and let $B_t,E_t$ denote the two pushforward operators on signed asset measures for $s_0,s_1$. Let $\Pi_t$ be the unlabelled law and $d_t$ the conditional asset law of unemployed households minus that of employed households, each normalized separately. With $m=m_i$ the two conditional laws are $\Pi_t+(1-m)d_t,\Pi_t-md_t$. Exact flows give
$$
 d_{t+1}=\theta_{ij}\{(B_t-E_t)\Pi_t+[(1-m)B_t+mE_t]d_t\},
 \qquad
 \theta_{ij}=\frac{m(1-m)(p_0^{ij}-p_1^{ij})}{m_j(1-m_j)}.
$$
Indeed the fractions of unemployed parents within the two successor groups differ by $mp_0^{ij}/m_j-m(1-p_0^{ij})/(1-m_j)=\theta_{ij}$. In order $BB,BG,GB,GG$ the numerators are $1/20,21/1000,13/500,22/1875$ and the coefficients are $5/9,35/64,13/45,11/36$. Thus $0<\theta_{ij}\le5/9$.

Use the norm $\|d\|=\sup_{\operatorname{Lip}(f)\le1}|\int f\,dd|$ on zero-mass differences of finite first moment. Both saving maps have Lipschitz constant at most $\rho<1.004$. The consumption difference $\Delta(a)=c_1(Ra+y)-c_0(Ra)$ is nonnegative and also $1.004$-Lipschitz, since the slopes of each asset consumption curve are in $[.01R,R]$.

The verifier checks $1.0038<R<1.014$ and $2.549<y<2.9$. Put $r_*=1.0038$. For every $T\ge1$,
$$
 c_e(x)\le k_T\left(x+2.9\sum_{v=1}^{T-1}r_*^{-v}\right),
 \qquad k_T=\frac{.01}{1-.99^T}.
$$
This starts at $c_e(x)\le x$. Apply the child estimate in the Euler ordinate to bound it above by $k_T(s+2.9\sum_{v=1}^{T}r_*^{-v})/\beta$ and substitute $s=x-c_e(x)$. At $T=280$, subtracting $.01Ra$ for unemployed consumption gives $\Delta(a)\le5.332+.000647a$. Hence $|s_1(a)-s_0(a)|=|y-\Delta(a)|\le 2.9+.000647 a$.

Consequently, with $b=(5/9)1.004$,
$$
 \|d_{t+1}\|\le (5/9)(2.9+.000647\cdot 50.9)+b\|d_t\|.
$$
The norm is initially bounded by $50.9/.04$ by the conditional first moments. Iteration over arbitrarily many predecessors gives $\|d_t\|<3.7$. Replace $d_{t-n}$ by zero in the affine recursion and keep the intervening $\Pi$, prices and maps fixed. The norm of the final difference is at most $3.7b^n$. The employment-label term in $C_t$ is $-m(1-m)\int \Delta(a)\,d d_t(a)$. Thus the error in $q_t$ is bounded by $.09\cdot1.004\cdot3.7b^n$. Divide by $36.23$ to obtain $x_n$, then bound absolute log error by $x_n/(1-x_n)$. At $n=12,16,20$ this gives respectively $8.369,.811,.079$ ppm. Unlabelled wealth has its own memory.

## C2. Strict contraction of a publicly weighted wealth difference

### Employment spread

Write $w(k)=(k/36)^{.36}$, $D=(.04940,.03902)$ and $W=(2.557,2.549)$. We prove $\Delta(a)\ge D_i w(K)$ uniformly. The verifier checks $y_i(K)\ge W_i w(K)$ and $w(q)/[w(K)\rho_j(q)]\ge .9968$ from the polynomial consumption ceiling. Put $x_i=(W_i-D_i)/99$, $d_j=.9968D_j$.

For $p_0>p_1$ from the transition table, $u\ge0$, $d\ge d_0\ge0$, and $x\ge p_1(p_0-p_1)d_0/(1-p_0)$,
$$
 H_{p_1}(u+x,u+x+d)-H_{p_0}(u,u+d)\ge x+(p_0-p_1)d_0,
$$
where $H_p$ gives weight $p$ to the first input. The left side increases with $d$, since the derivative of $H_p(v,v+d)$ is $(1-p)(v/(v+pd))^2$ and $v$ is larger and $p$ smaller in the first term. At $d=d_0$ expand $H_p(v,v+d)=v+(1-p)d-p(1-p)d^2/(v+pd)$. The required ordering of corrections follows from $p_0(1-p_0)\ge p_1(1-p_1)$ for the coefficient of $u$ and the hypothesis on $x$ for the constant part. Use continuity at zero.

Let $\alpha$ be the infimum of $\Delta/(D_i w(K))$ over all assets and nodes. If $\alpha<1$, consider a sequence tending to the infimum with ratios below one. Here the employed saving exceeds the unemployed saving by at least $(W_i-D_i)w(K)$. At the latter saving, the two child consumptions divided by $\rho_j$ differ by at least $\alpha d_j w(K)$. At the higher saving both child inputs are raised by at least $x_i w(K)$. The two-outcome comparison applies, since the verifier checks $x_i>p_1(p_0-p_1)d_j/(1-p_0)$. By monotonicity and superadditivity of the harmonic mean across regimes, the current spread divided by $w(K)$ is at least
$$
 H_{Q_i}\big((x_i+(p_0^{ij}-p_1^{ij})\alpha d_j)_j\big).
$$
Superadditivity follows from concavity and positive homogeneity. For instance a weighted harmonic mean is the infimum of $\sum p_i z_i^2 v_i$ over $\sum p_i z_i=1$, by Cauchy–Schwarz. At $\alpha=0$ this lower bound is positive. At one it exceeds $D_i$ by directed comparison. By concavity the lower bound strictly exceeds $\alpha D_i$ for fixed $\alpha\in[0,1]$, contradicting the infimum.

### Relative loss in each child and a weighted Euler inequality

Fix a parent and regime transition $ij$. Let $a_0,a_1$ denote its child consumptions, $p=p_e^{ij}$, $z=pa_0+(1-p)a_1$, $d_*=a_1-a_0\ge d=D_jw(q)$. The difference between arithmetic and harmonic child means equals
$$
 p(1-p)\frac{d_*^2}{z+(2p-1)d_*}
 \ \ge\ p(1-p)\frac{d^2}{z+(2p-1)d}.
$$
The function of the spread increases since $z\ge(1-p)d_*$ and the denominator is positive. Average over parents, using exact flows and Cauchy–Schwarz. The denominator averages to $C'_j+(2m_j-1)d$, with its **negative** correction retained. Thus the loss as a fraction of $C'_j$ is at least
$$
 \ell_{ij}(q)=
 \frac{[m_i\sqrt{p_0(1-p_0)}+(1-m_i)\sqrt{p_1(1-p_1)}]^2 d^2}
 {C'_j(C'_j+(2m_j-1)d)}.
$$
Let $\ell_{ij}$ denote the constant lower bounds computed in the script. Jensen across parents for the remaining harmonic mean across regimes gives
$$
 \sum_j\frac{P_j}{1-\ell_{ij}}\le1,\qquad
 P_j=Q_{ij}\rho_j(q)C/C'_j.
$$
The verifier checks $P_G/P_B\le 1.13Q_{iG}/Q_{iB}$ using the common successor capital and the consumption envelopes. Put $h_B=1$, $h_G=1.000028$, $\lambda=.99999$. It checks
$$
 \frac{h_B+h_G z}{(1-\ell_{iB})^{-1}+z(1-\ell_{iG})^{-1}}\le \lambda h_i
$$
at both ends of $0\le z\le1.13Q_{iG}/Q_{iB}$. Cross multiplication gives an affine inequality, valid throughout. We obtain
$$
 \mathbb E_t\left[\frac{h_{i_{t+1}}\rho_{t+1}}{C_{t+1}}\right]
 \le\lambda\frac{h_{i_t}}{C_t}. \tag{1}
$$
In particular $\rho$ need not be below one on every path.

### Replay from zero and the nonlinear residual

Reset assets to zero at date $t-n$ with the actual employment masses and propagate through dates $t-n,\ldots,t-1$ using the actual public policies and prices and the given exact job transitions. The resulting law at $t$ is a finite mixture over job histories. Equivalently couple its assets $A_t^n$ with actual assets $A_t$ by using the same employment path. Write $\langle\cdot\rangle_t$ for population means given the public history. Monotone saving gives $0\le A_t^n\le A_t^{n+1}\le A_t$. Define
$$
 D_t^n=\langle A_t-A_t^n\rangle_t,\qquad
 g_{te}(a)=c_{te}(R_t a+ey_t)-.01R_ta,\qquad
 H_t^n=\langle g_{te}(A_t)-g_{te}(A_t^n)\rangle_t.
$$
The nondecreasing residual $g$ gives $0\le H_t^{n+1}\le H_t^n\le C_t$. The replay consumption is $.01R_t K_t+\langle g_{te}(A_t^n)\rangle_t=C_t-H_t^n$. The actual capital term is retained exactly. Pathwise,
$$
 D_{t+1}^{n+1}=\rho_t D_t^n-H_t^n\ge0,
$$
a quantity known before the next regime. Multiply by $h_{i_{t+1}}\rho_{t+1}/C_{t+1}$, take conditional expectations and apply (1). For stationary means $P_n=\mathbb E[h_i\rho D^n/C]$, $U_n=\mathbb E[h_i H^n/C]$ this gives
$$
 P_{n+1}\le\lambda(P_n-U_n),\qquad
 P_0\le18,\qquad
 U_n\le \frac{18(1-\lambda)\lambda^n}{1-\lambda^{n+1}}.
$$
Indeed $D^0=K$, the initial bound is checked cellwise, and iteration after dividing by $\lambda^{n+1}$ uses $U_0\ge\cdots\ge U_n$. The same estimates apply to almost sure limiting time means. All variables are bounded for fixed $n$, so the conditional replacement has vanishing average by the bounded martingale difference law, time shifts cost vanishing endpoints, and one can pass to a common converging subsequence for all moments through $n$. No ergodicity assumption is needed.

The capital recovered by replay is $q_t+H_t^n$. Its squared log discrepancy is at most $(H_t^n/q_t)^2\le .075^2 h_i H_t^n/C_t$ since $C_t/q_t\le .075$. Thus in both senses the RMS discrepancy is bounded by
$$
 .075\sqrt{\frac{18(1-\lambda)\lambda^n}{1-\lambda^{n+1}}}. \tag{2}
$$
For example the upper bounds are $767.622,230.326,82.876,30.399,6.780$ ppm at $n=100000,300000,500000,700000,1000000$.

This is a bound on the inherited-wealth remainder. In particular it proves that, given the public price history and continuation trees, the cross section can be reconstructed in stationary first mean by replay, using $P_n\le18\lambda^n$ and the lower bound on $h_i\rho/C$.

## C3. Price-tree dependence and finite truncation

For any child inputs as above, $J_e(s)$ increases with slope at least $1/99$ by the minimum MPC, division by $\rho'$ and superadditivity. Suppose $J_1(s)\le e^d J_2(s)$ at every $s$, $d\ge0$, for two problems (the subscripts now identify problems). Their consumptions at the same cash obey
$$
 c_1/c_2\le \frac{100 e^d}{99+e^d}\le e^{\beta d}.
$$
Indeed if $c_1>c_2$, then $s_1<s_2$ and $c_1\le e^d(c_2-(c_1-c_2)/99)$. The log of the middle ratio has derivative at most $.99$ for $d\ge0$. Compare at positive cash and extend at zero.

A finite-depth policy is obtained by starting at depth $M$ with $.01x$ and updating the Euler equation backwards. The slope and monotonicity properties needed for the comparison are preserved, since $J$ has slope at least $1/99$ and $x=s+J(s)$. At the terminal level the same-cash ratio differs by at most a factor 100. A harmonic mean preserves a multiplicative bound, so each backward step contracts the log error by $\beta$. The approximating policies are below the true policies by monotonicity. At $t-j$ approximate using $M+j$ levels of the actual contingent tree there, including off-path branches. This requires only finite-depth continuation information through the calendar date $t+M$ at every node used. The log discrepancy there is at most $5\beta^{M+j}$ since $\log100<5$.

In the zero-asset replay compare approximate and true policy updates at the true-policy replay assets first. Their mean discrepancy in consumption or saving is bounded by $5\beta^{M+j}C_{t-j}$, using $1-e^{-x}\le x$ and monotonicity relative to actual assets. Propagate inherited asset errors in absolute first mean by $1.004$ per saving step and by $1.014$ at the last consumption residual. The additional absolute error in recovered capital is at most
$$
 \epsilon_M=5\beta^M\,3.36\left(1+\frac{1.014\beta}{1-1.004\beta}\right).
$$
Therefore add $\epsilon_M/(36.23-\epsilon_M)$ to (2) when the denominator is positive. For $M=2000$ this adds at most $.145$ ppm. The computation certifies the bound, without enumerating this very large finite tree.

### Comparing histories with different public prices

Suppose two public trees have identical regime branching and job probabilities. Let $a_k$ be the largest absolute log stock discrepancy over matching nodes at depth $k$, and $b_k=\max_{1\le l\le k}a_l$, $b_0=0$. At the same current cash and job, the log discrepancy between their consumption policies is at most
$$
 \sum_{k\ge1}\beta^k\big[.36(b_k-b_{k-1})+.025a_k\big]. \tag{3}
$$
For a proof, put $G_k=.36b_k$. At depth $k$ bound the first cash policy by $e^{G_k+D_k} c_2(x e^{-G_k})$ where $c_2$ denotes the other policy. At a terminal comparison depth $N$, $D_N=\log100$ suffices by the minimum MPC. At a child, $y_1/y_2\le e^{G_k}$ and $|\log(R_1/R_2)|\le .025a_k$ by the price derivative. The ratio $c_2(Rs+y)/R$ decreases weakly with $R$ by concavity through zero and increases with $y$. It follows termwise that
$$
 J_1(s)\le e^{G_k+D_k+.025a_k}J_2(se^{-G_{k-1}}).
$$
Indeed after scaling the cash by $e^{-G_k}$, the asset argument shrinks to $se^{-G_k}\le se^{-G_{k-1}}$. When the first return is lower, bound its denominator by the return ratio while raising cash to the second return. When it is higher use the preceding monotonicity. Apply the same-cash comparison with the second problem rescaled by $e^{G_{k-1}}$. This gives $D_{k-1}=\beta(D_k+G_k-G_{k-1}+.025a_k)$. Let $N\to\infty$ and exchange the two trees to obtain (3).

At common $K,i$, the linear term $.01RK$ cancels. The policy variation on a given population is at most $C(e^d-1)$ with $d$ from (3) and $C$ its own mean consumption. For the remaining distribution term use any coupling with the same current jobs. For a common residual function $g_e$, split the interval between the two assets at any threshold $a_0$. Above $a_0$ its slope lies in $[0,R(\overline m-.01)]$ if $\overline m$ is a cash MPC ceiling there. Below $a_0$ the discrepancy is at most the integral of the residual increments along that part, or $.99R$ times its length. Thus a distributional comparison still needs a bound on the movement of wealth and on public price differences. Fast mixing of job labels alone gives neither. The estimates do not establish that the public price tree is determined by the current capital and regime.

### What remains for a capital-only rule

Let $Z=(K_t,i_t)$ and $Y=\log q_t$. Let $Y^{n,M}$ be the log of the replay capital with finite policy depth. Denote the right side of (2) plus the additional log error by $r_{n,M}$. For any fixed square-integrable log forecast $f(Z)$, the triangle inequality gives
$$
 \|Y-f(Z)\|_2
 \le r_{n,M}+
 \sqrt{\tfrac12\mathbb E[(Y^{n,M}-\widetilde Y^{n,M})^2]
 +\mathbb E[(\mathbb E[Y^{n,M}\mid Z]-f(Z))^2]}.
$$
Here the tilde is an independent draw from the conditional law given the same $Z$. This follows by expanding the conditional variance and squared bias. In particular $r_{1000000,2000}\le6.925$ ppm, yet neither term under the square root is controlled to this accuracy. The contingent prices used in replay include next capital itself. The formula isolates dependence on inherited assets and does not permit a forecast to observe such prices.

## Exact checks and margins

Run `python3 check.py` and compare with `checked.txt`. The standard-library verifier uses fractions, integer square roots and 25th-power bracketing at scale $10^{13}$. For the support cells $[l,u]$ of width $.01$ on $[36,50.9]$, use $C^-_j=F_j(l)-f_j(u)/(1-r_j)$ and $C^+_j=V_j(u)$, with the production input rounded down. For the spread scaling check use $q_-=F_j(l)-V_j(u)$ for cells from 36.23 upward and $\rho_G(q_-)$ rounded up. The check is $(q_-/u)^9>(.9968\rho_G(q_-))^{25}$. The relative harmonic loss increases with $d/C'_j$ for the positive denominators used, so substitute $D_jw(l)$ rounded down and $V_j(u)$ above. The two square roots in the Cauchy numerator are rounded down at $10^{12}$. The upper odds correction uses $R_G(l)V_B(u)/(R_B(u)C^-_G)$ with directed price bounds. The finite-horizon powers use repeated squaring rounded upward at $10^{22}$ and the RMS ceilings use an exact upward integer square root.

Small check margins, rounded down, include $1.023\cdot10^{-6}$ for the expansion spread, $1.6306\cdot10^{-5}$ for the lower return, and $2.18503\cdot10^{-7}$ and $2.78000\cdot10^{-7}$ for the two contraction tests. The maximum computed $C/q$ is bounded by $.074813$ against $.075$, maximum normalized wealth by $17.578093$ against $18$, and the unrounded employment-law distance bound by $3.684574$ against $3.7$. The full transcript records the margins and upward-rounded horizons. These tests inherit the earlier support, polynomial and affine forecast certificates.
