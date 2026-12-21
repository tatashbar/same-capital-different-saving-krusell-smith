# Four dates of household losses in a saving bound

Use the stationary zero-benefit log assumptions of ix_households/households.md. Take the employment order, the .17 saving separation and the initial employment spread of wh_paired/spread.py. That spread, in the notation of ks_path/pool/pool.md, is
$$
 \Delta_i(a)=c_1(R_i a+y_i)-c_0(R_i a)\ge D_i^0w(K),
 \qquad w(K)=(K/36)^{.36},\qquad D^0=(.04940,.03902).
$$
The first subscript on a household policy is employment, where 0 denotes unemployment. Suppress the public history in functions. All claims below hold on a full-probability set including all finite descendants and a previous date with exact employment flows. A stationary extension allows these statements at any date.

## Result

In regime order recession, expansion, put
$$
 L=10^{-9}\begin{pmatrix}61643&20461\\71877&21275\end{pmatrix}.
$$
Let $H_i$ be differentiable on $[36,53]$, with $2\le H_i\le4$, $.039\le H_i'\le .048$, and $.015\le H_G-H_B\le.03$. For each $K\in[36.23,50.9]$ suppose $v=F_i(K)-H_i(K)\in[36,53]$ and
$$
 H_i(K)\ge J_i(v),\qquad
 J_i(x)=\left(\sum_j Q_{ij}\frac{\rho_j(x)}{H_j(x)-L_{ij}}\right)^{-1}.
$$
Then $C\le H_i(K)$, equivalently $K'\ge v$. The entries of $L$ apply to this comparison. Individual conditional losses can fall short of these entries, and the argument pays for such shortfalls explicitly. The polynomial application is checked in wh_paired/transfer_poly.py.

## 1. The employment spread across dates

Write $s_e(a)$ for current saving, $k=K$, $q=K'$, and $p_0,p_1$ for conditional unemployment probabilities in transition $ij$. For each parent define $h_{ej}(a)$ as the harmonic mean over the two child employment outcomes of child consumption at inherited assets $s_e(a)$, divided by $\rho_j(q)$. Let $\mathcal H_i$ denote harmonic mean over child regimes with probabilities $Q_{ij}$. Euler gives current consumption $\mathcal H_i(h_{ej}(a))$, with the continuous extension at zero. Define
$$
 V_j(x)=\frac{H_j(x)-L_{ij}}{\rho_j(x)},\qquad
 \theta_j=Q_{ij}(J_i(q)/V_j(q))^2.
$$
These are the tangent weights of the harmonic mean at the two inputs $V_j(q)$. They are common to every parent and both employment statuses at this node. Set
$$
 \gamma_e(a)=\sum_j\theta_j h_{ej}(a)-\mathcal H_i(h_{ej}(a))\ge0,
 \qquad \Gamma=\int\gamma_e(a)\,d\mu(a,e),
$$
where $\mu$ is the actual population measure at this history. The sign follows by concavity and homogeneity of the harmonic mean. In particular $\sum_j\theta_j V_j(q)=J_i(q)$.

Here are bounds used throughout. On $[36,53]$, $.992<\rho_j<1.004$, $-.0007<\rho'_j<0$ and $0<\rho_G-\rho_B<.003$ by monotone endpoint tests. The two numerators in $V$ differ by at most $.0301$ and are above $1.999$. The expansion numerator exceeds the recession numerator by at least $.0149>4(.003)/.992$. Consequently $V_B<V_G$ and $\max V/\min V<1.04$. Thus
$$
 1/1.04^2\le\theta_j/Q_{ij}\le1.04^2,\qquad
 1\le \sum_j\theta_j\le1+.04^2.
$$
Indeed the sum is the ratio of the second moment of $1/V$ to its squared mean under $Q$, and its variance is bounded by its squared range. Also $\theta_B/Q_{iB}>\theta_G/Q_{iG}$. Hence for any $b_B\ge b_G\ge0$ the sum $\sum_j\theta_j b_j$ dominates $\sum_j Q_{ij}b_j$, by nonnegative covariance.

Use the following targets, in millionths, in successive rows $n=1,2,3,4$.

| $n$ | $D_B^n$ | $D_G^n$ |
|---|---:|---:|
|1|50390|39910|
|2|50891|40228|
|3|51140|40354|
|4|51263|40408|

Set $\delta^n(a)=(D_i^n w(k)-\Delta_i(a))_+$ and $T_n=\int 1_{e=0}\delta^n(a)\,d\mu(a,e)$, so $T_0=0$. Primes denote the corresponding objects at the child. We prove
$$
 T_n\le 3\Gamma+1.03\sum_j Q_{ij}T'_{n-1,j}.
 \tag{1}
$$
The entries use $r=.9968\le w(q)/(w(k)\rho_j(q))$, wages $y_i(k)\ge W_iw(k)$ with $W=(2.557,2.549)$, and
$$
 x_i=(W_i-D_i^n)/99,\qquad
 D_i^n < x_i+\sum_j Q_{ij}(p_0-p_1)rD_j^{n-1}.
$$
Consider an asset with positive shortfall. Then $s_1-s_0\ge (W_i-D_i^n)w(k)$. In the child, shifting from $s_0$ to $s_1$ increases either consumption divided by $\rho_j(q)$ by at least $x_iw(k)$ by the .01 slope bound. At $s_0$ the spread divided by $\rho_j(q)$ is at least
$$
 d_0=\big(r D_j^{n-1} w(k)-\delta'^{n-1}_j(s_0)/\rho_j(q)\big)_+ .
$$
The two-outcome inequality of ks_path/pool/pool.md Section 3 gives $h_{1j}-h_{0j}\ge x_iw(k)+(p_0-p_1)d_0$, since $x_i\ge p_1(p_0-p_1)rD_j^{n-1}/(1-p_0)$. This also holds at $d_0=0$ by monotonicity and superadditivity. The values $b_j=x_i+(p_0-p_1)rD_j^{n-1}$ are larger for $j=B$ than for $j=G$, by the transition table and $.04940\le D_B^{n-1}$, $D_G^{n-1}<.041$. Thus their tangent-weighted sum is at least their ordinary mean. Subtract the Euler equalities in their tangent-minus-loss form, discard the nonnegative $\gamma_0$ and use the bound on $d_0$ to obtain
$$
 \delta^n(a)\le \gamma_1(a)+\sum_j \theta_j\frac{p_0-p_1}{\rho_j(q)}\delta'^{n-1}_j(s_0(a)).
$$
It holds also at zero shortfall.

For any nonnegative test function of assets the integral among current unemployed, using population weights, is at most three times its integral among current employed. Indeed, at each previous saving the odds are at most $.75/.25=3$ by exact employment flows. Applying this to $\gamma_1$ bounds the first term after integration by $3\Gamma$. The child unemployed population includes a fraction $p_0$ of the current unemployed at their realized saving, so $T'_{n-1,j}$ is at least $p_0$ times the integral of the corresponding child shortfall among current unemployed. Since $(p_0-p_1)/(p_0\rho_j(q))<.95$ and $.95(1.04)^2<1.03$, (1) follows.

## 2. The conditional harmonic loss

Fix transition $ij$. For each actual parent denote child consumption spread by $d_*$ and arithmetic mean by $z$, averaging over child employment only. Write $b_e=p_e(1-p_e)$, $t_e=2p_e-1$. The arithmetic minus harmonic loss in child consumption units equals $b_e d_*^2/(z+t_ed_*)$. For any $0<\lambda<1$ this is at least
$$
 b_e\big[(2\lambda-\lambda^2t_e)d_*-\lambda^2 z\big]
$$
by completing a square, including zero by continuity. Use a cell $[l,u]$ of width .01 containing $q$. Let $w_-$ be $w(l)$ rounded down at scale $10^{10}$, and $d=D_j^4w_-$. Then $d_*\ge d-\delta'^4_j(s_e(a))$.

Put $f=m_i$ for the current unemployed mass, $b=fb_0+(1-f)b_1$, $t=fb_0t_0+(1-f)b_1t_1$. Conditional means of $z$ for employed minus unemployed parents differ by at least
$$
 g=.0017+(p_0-p_1)D_j^0 w_- .
$$
Indeed the ordered coupling in ix_households/households.md separates savings by at least .17 and the child consumption slopes are at least .01 with returns above one. Changing child employment weights adds the second term. Thus $E[b_e z]\le b C'_j-f(1-f)(b_0-b_1)g$. Use the original polynomial upper bound $C'_j\le C^+$ evaluated at $u$ from ks_path/poly/polynomial.md. Define
$$
 N=b C^+ +td-f(1-f)(b_0-b_1)g,\qquad \lambda=bd/N .
$$
The checks give $N>0$, $0<2\lambda+\lambda^2<.05$ and $b^2d^2/N\ge L_{ij}$. Since $b_e\le p_e$, the loss integrated over the actual parents is at least
$$
 2\lambda bd-\lambda^2N-.05T'_{4,j}=b^2d^2/N-.05T'_{4,j}.
$$
The last term uses exact flows from both parent types into child unemployment. Integrating the tangent-weighted Euler identity now gives
$$
 C+\Gamma\le\sum_j\theta_j\frac{C'_j-L_{ij}+.05 T'_{4,j}}{\rho_j(q)}.
 \tag{2}
$$

## 3. Absorbing the shortfalls

Take $b_n=.05(1.25)^{4-n}$, $S=\sum_{n=1}^4 b_n T_n$ and $U=\sum_{n=1}^3 b_n T_n$. The targets and the bound on unemployment mass ensure $0\le U\le S<.002$. By (1),
$$
 1.06S\le 1.06(3\sum_n b_n)\Gamma+
 (1.06)(1.03)\sum_j Q_{ij}U'_j/1.25
 \le \Gamma+.90\sum_j Q_{ij}U'_j .
 \tag{3}
$$

Suppose the supremum $M$ of $C+S-H_i(k)$ over nodes is positive. It is finite by the stock and resource bounds. Consider any node with $e=C+S-H_i(k)>0$. The actual next stock is $q=v+S-e$. At each child $C'_j+.05T'_{4,j}\le H_j(q)+M-U'_j$. By (2) and the tangent identity,
$$
 C+\Gamma\le J_i(q)+1.011 M-.90\sum_jQ_{ij}U'_j,
$$
since $\sum\theta_j/\rho_j\le(1+.04^2)/.992<1.011$ and $\theta_j/\rho_j\ge Q_{ij}/(1.04^2\cdot1.004)>.90 Q_{ij}$.

At any $x$ between $q$ and $v$, $J_i'(x)$ is a sum of $V_j'(x)$ with the corresponding tangent weights there. Each $V_j'$ is at least $.039/1.004>.038$ and at most $.048/.992+4(.0007)/.992^2$. Multiplying the latter by $1.04^2$ gives less than $.06$. Therefore
$$
 J_i(q)\le J_i(v)+.06S-.038e\le H_i(k)+.06S-.038e.
$$
Substitution and (3) give $1.038e\le1.011 M$. Taking the supremum contradicts $M>0$. This proves the stronger conclusion $C+S\le H_i(k)$.

## Verification

Run `python3 transfer.py` with wh_paired, ix_paired, ix_households and ks_path as sibling directories. The script imports initial constants from wh_paired/spread.py. Its cell checks use integer 25th powers for $x^{9/25}$ and exact fractions. It verifies the four target updates, tangent comparisons, transition coefficients, loss calculations and absorption constants. The separate polynomial, initial employment spread and saving-order certificates are prerequisites. The argument uses no sampled households or simulated paths.
