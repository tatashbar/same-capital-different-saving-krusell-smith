# The variance that a small-error rule permits

Assume the benchmark and slope ranges of wh_paths/age.md. Write $b=1-b_B$, $g=1-b_G$, $D=b+g+6bg$ and $\sigma=.00005$. Suppose that pooled log RMSE is below $\sigma$ and that $3.740\le z\le Z\le3.800$. The following bounds use the new upper spread $U$ from the run-length argument. They apply to any stationary equilibrium, and to the limiting empirical moments on a subsequence with these properties.

| Maximum $Z$ | Upper $m_0$ | Upper $\operatorname{Var}(X)$ |
|---:|---:|---:|
| 3.800 | .002719 | .000859 |
| 3.780 | .002657 | .000821 |
| 3.775 | .002641 | .000812 |
| 3.770 | .002626 | .000803 |
| 3.765 | .002611 | .000794 |

## Conditional means and variances

Put $\mu=E X$, $m=E[X'-X\mid G]$ and $e_i=E[\epsilon\mid i]$. The recession mean change is $-m$. The stock $X'$ is chosen before the next aggregate shock. Conditional on the new regime, the previous regime is the same with probability $7/8$, and the new shock is independent of $X'$ given the old regime. Solving the two conditional mean equations gives
$$
 E[X\mid i]=\mu\pm3m,\qquad E[X'\mid i]=\mu\pm4m
$$
where the plus and minus signs denote conditioning on G and B respectively. Hence
$$
 m=\frac{g\Delta+b e_G-g e_B}{D},\qquad
 \Delta=\frac{D}{1+3g}(z-\mu)+e_B+\frac{1+3b}{1+3g}e_G.
$$
The second identity and the earlier spread bound $\Delta>.00378$ on this range give $\mu<3.755$, since $D/(1+3g)<.075$ and the last two terms together have magnitude at most $.0001$.

Let $v_i=\operatorname{Var}(X\mid i)$ and $v'_i=\operatorname{Var}(X'\mid i)$ with both conditioned on the **current** regime. Write $s_i^2=\operatorname{Var}(\epsilon\mid i)$, $R^2=(s_B^2+s_G^2)/2$. The exact flow into each next regime gives
$$
 v=Qv'+7m^2\mathbf 1,\qquad V=\operatorname{Var}(X)=(v_B+v_G)/2+9m^2 .
$$
Indeed the between-group term is $(7/8)(1/8)(8m)^2$. In the order B,G define $B_*=\operatorname{diag}(.966,.963)$. Center the forecast conditional on its regime and apply Cauchy to obtain
$$
 v'_i\le (B_*^2 v)_i+2(.966)\sqrt{v_i}s_i+s_i^2.
$$

## Keep the two uses of the error budget separate

Define
$$
 \ell=(1/2,1/2)(I-QB_*^2)^{-1},\qquad
 c=9+7\ell\mathbf1,\quad w=\max_i(\ell Q)_i.
$$
The inverse is nonnegative by the geometric series, since each row sum of $Q B_*^2$ is below one. Multiply the vector inequality by $\ell$ and use $\sum_i\sqrt{v_i}s_i\le2\sqrt V R$. This gives
$$
 V\le c m^2+4(.966)w\sqrt V R+2wR^2 .
$$
The part of the error budget left for the conditional means satisfies $(e_B^2+e_G^2)/2\le\sigma^2-R^2$. Therefore
$$
 |m|\le m_0+t\sqrt{\sigma^2-R^2},\qquad t=.91 .
$$
Here $m_0$ in the table bounds $gU(Z,b,g)/D$. To check this, minimize $m_0 D-gU$ at the two endpoints in $b$ and the clipped quadratic vertex in $g$. Also $tD\ge\sqrt{2(b^2+g^2)}$ by checking all corners. The difference of the left and right sides is concave separately in each variable.

Expanding the square for $m$, bounding both squared errors by $\sigma^2$ and applying Cauchy to the two linear error terms gives
$$
 V\le A+\sigma\sqrt{B^2+C^2 V},\quad
 A=c m_0^2+(ct^2+2w)\sigma^2,\quad
 B=2c m_0t,\quad C=4(.966)w.
$$
Each table entry $v_*$ obeys $v_*>A$ and $(v_*-A)^2>\sigma^2(B^2+C^2v_*)$. The quotient $(x-A)^2/(B^2+C^2x)$ increases for $x>A$, proving the claim. Run python3 variance.py. No square roots are approximated.

For empirical moments, take a converging subsequence of bounded coefficients and first and second conditional moments. Apply the bounded martingale difference law to $1_{\{i_t=i\}}(1_{\{i_{t+1}=j\}}-Q_{ij})X_{t+1}^k$ for $k=0,1,2$. Shifting dates loses only bounded endpoints, so the same mixture identities hold exactly in this limit. The estimates require no assumption that the cross-section of household assets has a second moment.
