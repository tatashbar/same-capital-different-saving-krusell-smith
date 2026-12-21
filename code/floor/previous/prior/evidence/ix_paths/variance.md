# A two-sided restriction on the spread for arbitrary intercepts

Use the assumptions and notation of history/paired.md, including its slope ranges. Use the stock ceiling 50.9 from forecast/forecast.md. Let $b=d_B$, $g=d_G$ (the complements of regression slopes), $z=a_G/g$ and $\Delta=bz-a_B$. No intercept restrictions are imposed at the outset.

For **each** row, if either
$$
 \Delta\le L-.026(z-Z)_+\qquad\text{or}\qquad
 \Delta\ge U+.022(z-Z)_+,
$$
the stationary log RMSE is at least 50 ppm and the mean absolute log error is at least 20 ppm. These bounds also hold uniformly for the almost sure sample liminf. Thus all rows are necessary tests for a rule with RMSE below 50 ppm.

| $Z$ | $L$ | $U$ |
|---:|---:|---:|
|3.740|.004620|.005610|
|3.750|.004480|.005670|
|3.760|.004340|.005740|
|3.770|.004200|.005800|
|3.780|.004050|.005860|
|3.800|.003780|.005980|
|3.818|.003500|.006080|

In particular if an independent mean bound gives $\Delta\ge .0707(z-3.73056)-.0001$ for RMSE below 50 ppm and $z\ge3.818$, the last row excludes that entire region. At $3.818$ the right-hand side is .006082008 and its slope exceeds .022.

## Reference errors and conditional means

Test the lower endpoint with target regime $i=G$ and $p=L$, or the upper endpoint with $i=B$ and $p=U$. Use the reference rule with $(Z,p)$ replacing $(z,\Delta)$. Let $e^*_t$ denote its error. As in paired.md,
$$
 e^*_t=e_t+d_{i_t}(z-Z)-(\Delta-p)1_{i_t=B}.
$$
Let $D=b+g+6bg$, and define a matrix $R$ and vector $M$ in order $B,G$ by
$$
 R=\frac1D\begin{pmatrix}1+6g&1\\1&1+6b\end{pmatrix},
 \qquad M_j=Z-pR_{jB}.
$$
Write $\mu_j=E[X_t\mid i_t=j]$ and $\eta_j=E[e_t^*\mid i_t=j]$. Then $\mu-M=R\eta$. Indeed the next log stock is known before the next regime is drawn. Reversibility of the two-state chain gives
$$
 \mu=Q\{\mu+\operatorname{diag}(b,g)(Z\mathbf1-\mu)-p(1,0)^T+\eta\}.
$$
Subtract $Z\mathbf1$ and multiply by $Q^{-1}$. The resulting matrix on the left is $Q^{-1}-I+\operatorname{diag}(b,g)$ with diagonal $1/6+b,1/6+g$ and off-diagonal $-1/6$. Its inverse is $R$.

## Correcting the Euler test

Use $A_i,h_i,a_t^*,w_j$ of paired.md at the reference rule, with $a_t^*$ the derivative in the successor log stock. Set
$$
 q_B=-.000650+.20(.036-b)+.12(g-.037),\qquad
 q_G=-.000650+.20(.039-g)+.12(b-.034).
$$
The checks below give, on $3.58\le x\le3.94$,
$$
 h_i(x)\le -44\cdot10^{-6}+q_i(x-M_i),\qquad
 1.039\le a_t^*\le1.056,\qquad .992\le w_j(x)\le1.007.
$$
The Euler argument of paired.md and concavity in the successor imply
$$
 44\cdot10^{-6}\le q_i(X_t-M_i)+a_t^*e_t^*-E_t[w_{i_{t+1}}(X_{t+1})e_{t+1}^*]
 \quad(i_t=i).
$$
Multiply by $1_{i_t=i}$, average, insert the conditional mean formula and shift dates. We obtain
$$
 22\cdot10^{-6}\le E[C_t e_t^*],\quad
 C_t=1_{i_t=i}a_t^*-1_{i_{t-1}=i}w_{i_t}(X_t)+q_iR_{i,i_t}.
$$
In particular $-.011<q_iR_{ij}<0$, so $C_t$ is positive in the target regime and negative otherwise. For previous/current pairs $(i,i),(j,i),(i,j),(j,j)$ with $j\ne i$, absolute bounds are $.064,1.056,1.018,.011$. Probabilities $7/16,1/16,1/16,7/16$ yield $\|C_t\|_2<.38$.

To remove the reference substitution set $A=2E[C_t d_{i_t}]$, $B=2E[C_t1_{i_t=B}]$. The identity $R(b,g)^T=\mathbf1$ yields
$$
 0<1.039d_i-1.007(7d_i+d_j)/8+q_i\le A\le
 .064(.039)+.992(.005)/8=.003116.
$$
The strict lower inequality is affine and checked at all four slope corners. For target $B$ we have $B\ge1.039-7(1.007)/8-.011>.146$, so $A/B<.022$. For target $G$ we have $B\le-.992/8=-.124$, so $A/|B|<.026$. Thus the endpoint condition in the theorem gives $A(z-Z)-B(\Delta-p)\le0$. It follows that $22\cdot10^{-6}\le E[C_t e_t]$. Divide by $1.056$ for absolute error and by $.38$ for RMS.

For samples, use bounded martingale differences as in history.md for the Euler expectation and also for each $1_{i_t=j}X_{t+1}(1_{i_{t+1}=k}-Q_{jk})$. The latter replaces the conditional mean calculation above by its empirical version up to $o(1)$, with twice the per-date sums restricted to each regime in place of the conditional means. The finite number of reference rows, continuity on the compact slope rectangle and bounded reference errors give uniform remainders by finite nets. Ordered pair frequencies converge. All strict sign and ratio tests therefore hold eventually uniformly. This applies the comparison to the actual intercepts without multiplying any uncontrolled intercept by an $o(1)$ term.

## Arithmetic details

Run python3 verify.py. The exponential, interpolation and directed derivative calculations follow history/paired.py. For the references $3.740\le Z\le3.818$ and $.003\le p\le.0065$, both successor logs lie in $[3.57,3.94]$, and $-.05\le d_j(Z-y)-p1_{j=B}\le.0099$ there. Thus the elementary bounds in paired.md apply, with $A_{yy}\le-.975 e^{-.36}+.057<0$. The two pure slope second derivatives of $h_i$ have absolute bounds 5.3 and 1.3, and the stock second derivative has bound .11. The derivative checks on .01 cells enclose the reference coefficients directly.

For either slope variable $r$, $D>.078$, $D_r\le1.24$ and $M_i=Z-p f/D$ with $f\le1.24$, $|f_r|\le6$. Thus
$$
 |M_{i,r}|\le .0065(6/.078+1.24^2/.078^2)<2.2,\qquad
 |M_{i,rr}|\le 2(1.24)(2.2)/.078<70.
$$
The correction $-q_i(x-M_i)$ adds at most $2(.20)(2.2)+.00065(70)<1$ to either slope curvature and has zero stock curvature. Linear interpolation on the stock grid of spacing $1/400$ and the two slope grids of spacing $.001$ therefore costs at most
$$
 .11/(8\cdot400^2)+8.6/(8\cdot1000^2).
$$
The smallest verified post-interpolation margin is 44,391 billionths. Coefficient choices were explored using floating point. Verification uses only integers and exact fractions.

## A continuous restriction on the spread

Every row between adjacent rows of the table, formed by linear interpolation of $L,U$ in $Z$, gives the same theorem. In particular for $3.740\le z\le3.818$, a log RMSE below 50 ppm requires
$$
 .004620-.0144(z-3.740)<\Delta<.005610+.0065(z-3.740).
$$
These weaker straight lines enclose all seven endpoints, hence all their interpolants. The same necessary condition holds for mean absolute error below 20 ppm.

To justify interpolation fix $x,b,g$, and choose the same endpoint type throughout an interval. Here $|p'|\le.016$. The correction $q_i(x-M_i)$ is affine in $Z$. The moving forecast argument has derivative $d_i-p'1_{i=B}$, of magnitude at most .055, and second derivative zero. At fixed argument the direct $Z$ derivative of $T_j$ is $-w_j(d_j-p'1_{j=B})$. Its argument derivative has magnitude at most $.07(.055)$, and its second $Z$ derivative magnitude is at most $1.05(.055)^2$. Thus the second derivative of $h_i$ along the interval has magnitude at most $(1.2+2(.07)+1.05)(.055)^2$. The additional interpolation loss for a spacing up to .020 is at most 362 billionths, smaller than the remaining 391 billionths. The compact reference set and finite-net argument cover the interpolated parameters as well.
