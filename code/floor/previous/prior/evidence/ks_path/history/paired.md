# A two-regime test with an unrestricted bad intercept

**Result.** In the stationary benchmark of history.md consider any pair of rules
$$
 \widehat X_{t+1}=a_i+b_i X_t,\quad
 .964\le b_B\le.966,\quad .961\le b_G\le.963,\quad
 a_G\le3.725(1-b_G).
$$
There is no restriction on $a_B$ and no lower bound on $a_G$. Then
$$
 \mathbb E|\epsilon_t|\ge.000020,\qquad
 (\mathbb E\epsilon_t^2)^{1/2}\ge.000050 .
$$
These are .0020% and .0050% in log percentage units. They also hold for the almost-sure liminf of the sample statistics, uniformly over this family. The conclusion permits disconnected stationary supports. It concerns a class of rules with good fixed capital at most $\exp(3.725)$. It gives no bound on the best unrestricted forecast.

## 1. Compare to a reference pair

Use the notation of history.md. Let $z=a_G/d_G,\Delta=d_Bz-a_B$. Take $Z=3.725$, and let $p$ be $\Delta$ clipped to $[.0045,.0065]$. The reference rule replaces $z,\Delta$ by $Z,p$ without changing $d_i$. Its error is
$$
 \epsilon_t^*=\epsilon_t+(z-Z)d_{i_t}-(\Delta-p)1_{\{i_t=B\}} .
$$
For each regime define $A_i(x,y)$ by using $N_i(x)$ and $Q_{ij}$ in place of $N_G(x)$ and $Q_{Gj}$ in history.md. Use reference coefficients for $f_j,w_j,T_j$. Write $y_i=x+d_i(Z-x)-p1_{\{i=B\}}$ and $h_i(x)=A_i(x,y_i)$. At $x=X_t$ let $a_t^*=\partial_y A_{i_t}(x,y_{i_t})$. The numerical bounds of Section 3 are
$$
 1.04\le a_t^*\le1.08,\quad .96\le w_j(X_t)\le1.02,\quad
 \partial_{yy} A_i(x,y)<0
$$
throughout the segment between the forecast and the actual successor. The same Euler argument gives
$$
 -h_{i_t}(X_t)\le a_t^*\epsilon_t^*-\mathbb E_t[w_{i_{t+1}}(X_{t+1})\epsilon_{t+1}^*].
$$
Multiply by $\lambda_{i_t}$ using the following table. The number $m$ bounds $-\sum_i\lambda_i\sup_x h_i(x)$ from below, for every reference pair in that row. Each supremum is over $[3.58,4.80]$, with the same coefficients used in the two regimes.

| Actual spread | $\lambda_B$ | $\lambda_G$ | $m$ in ppm |
|---|---:|---:|---:|
| $\Delta<.0045$ | 0 | 1 | 80 |
| $.0045\le\Delta\le.0065$ | .72 | 1 | 16 |
| $\Delta>.0065$ | 1 | 0 | 195 |

## 2. Use the signs of the intercept changes

Averaging and shifting one date gives $m/2\le\mathbb E[B_t\epsilon_t^*]$, where
$$
 B_t=\lambda_{i_t}a_t^*-\lambda_{i_{t-1}}w_{i_t}(X_t).
$$
We claim $\mathbb E[B_t\epsilon_t^*]\le\mathbb E[B_t\epsilon_t]$. First,
$$
 \mathbb E[B_td_{i_t}]\ge
 \tfrac12\sum_i\lambda_i[1.04d_i-1.02(7d_i+d_{\text{other}})/8]>0
$$
because $1.04\cdot34>1.02(7\cdot34+39)/8$ and $z-Z\le0$ multiplies this expectation in the error comparison. In the first table row $B_t\le0$ when the current regime is bad. In the last row $B_t\ge0$ in that case. Thus the spread correction also has nonpositive average.

In the middle row, for previous and current regimes $BB,BG,GB,GG$, the absolute coefficients are at most $.72\cdot.12,.389,.272,.12$ respectively. The probabilities $7/16,1/16,1/16,7/16$ imply $\|B_t\|_2<.16$. In the outer rows $\|B_t\|_\infty\le1.08$ and $\|B_t\|_2<.39$. Dividing $m/2$ by the corresponding norm gives the two claimed bounds.

For a single path the bounded martingale difference and uniform finite-net argument in history.md applies to reference parameters, which belong to a compact box. Regime frequencies and ordered pair frequencies converge almost surely. In particular the empirical average of $B_t d_{i_t}$ is eventually positive uniformly, by the same strict inequality above. The sign of the spread correction holds term by term. No bound on the actual intercepts is needed. Boundary terms from shifting dates involve only the bounded reference errors.

## 3. Rechecking the bounds with rational arithmetic

Run python3 paired.py. Its exponential calculation uses the common denominator for the degree-38 Taylor polynomial and the positive bound $5^{39}/(39! (1-5/40))<10^{-14}$ on the absolute remainder for arguments in $[-5,5]$. Rounding the polynomial down at scale $10^{14}$ and subtracting one unit gives the lower value. Add three units to that lower value for the upper one. All other operations use fractions.

Take $x\in[3.58,4.80]$. The reference forecast $y_i$ lies in $[3.57,4.80]$. On that larger interval, $s_j\le.108$, $.95<f_j<1.01$, $r_j>.965$, $|r_j'|<.025$, $w_j<1.05$. From the displayed quotient derivatives in history.md we get
$$
 |T_j|<.15,\qquad |T_j'|<.125,\qquad |T_j''|<.057 .
$$
Thus $\partial_{yy}A_i\le-.975e^{-1.22}+.057<0$ on the full forecast-to-successor segment. At the reference forecast $|y_i-x|\le.05$ and $|\partial_{yy}A_i|<1.2$. The code checks $a_t^*$ and $w_j$ on cells $[l,t]$ of width .01 over $[3.58,4.80]$. For $a_t^*$ bound the increments $u=y_i-x$ by all corner choices of $x,d_i,p$, giving $l+u_{\min}\le y_i\le t+u_{\max}$. Use the decreasing bounds for $s_j$ and all corner choices for the exponential in $f_j$. Evaluate $T_j$ and $T_j'$ by directed interval arithmetic and add the weighted derivatives to $N_i(x)e^{-u}$. For $w_j$ use the actual argument cell directly.

For the table evaluate upper bounds on $h_i$ at spacing $1/400$ in $x$ and .001 in each of $d_G,d_B,p$. The code rounds the negative resource term downward in magnitude and chooses the upper bound for $s_j(y_i)$ in $T_j$, which increases in $s_j$ at fixed $f_j$. To extend between nodes, use the following pure second derivative bounds. No mixed derivatives between grid coordinates are needed.

1. In $x$, the negative term is $-N_i(x)e^{d_i(x-Z)+p1_{\{i=B\}}}$. Its second derivative in magnitude is at most $1.052(.975\cdot.04^2+.108\cdot.64^2)$. Adding .057 for the future terms gives less than .11.
2. In either slope at fixed $y$, the direct second derivative of $A_i$ has magnitude at most $1.05(1.1)^2<1.3$, since $|Z-y|\le1.1$. For the current slope the moving argument introduces an additional $A_{yy}(Z-x)^2+2A_{y d_i}(Z-x)$. Here $|w_j'|\le1.05(.04+.025/.965)<.07$ so $|A_{y d_i}|\le1.05+1.1\cdot.07$. The total second derivative for the current slope has magnitude below 5.3.
3. In $p$, the same calculation with moving-argument derivative zero or $-1$ gives at most $1.2+2(.07)+1.05<2.4$.

The linear interpolation error is at most the second derivative bound times the squared spacing divided by eight. Iterating one coordinate at a time adds the errors because the interpolation operator uses convex weights. For each regime the sum is at most
$$
 E=.11/(8\cdot400^2)+(5.3+1.3+2.4)/(8\cdot1000^2).
$$
For a pair of possibly different current stocks, the interpolation weights on $d_G,d_B,p$ are **the same**. At each parameter vertex first maximize the two residuals separately on their stock grids, then form the weighted sum. Its largest value plus $(\lambda_B+\lambda_G)E$ bounds the sum of the two suprema at every parameter. The upper bounds rounded up in billionths are $-80401,-16940,-196337$ in table order. These imply the three conservative margins used in the proof.
