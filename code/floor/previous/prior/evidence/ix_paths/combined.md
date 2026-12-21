# Removing the recession intercept from the high expansion test

For $z\ge3.814$ and any $\Delta$, stationary and almost sure sample log RMSE have lower bound 50 ppm under the assumptions of variance.md. Use only the mean result of moments.md, namely $E X_t\le3.73056$ and the same upper bound for the sample limsup.

Take the $i=B$ test from variance.md with
$$
 Z=3.814,\qquad p=.005899+.09(b-.034).
$$
Keep $R,M,q_B,e^*,C_t,A,B$ as in that note. The new numbers at these reference parameters are checked below. In particular
$$
 21.5\cdot10^{-6}\le E[C_t e_t^*],\quad .146<B\le .188,\quad A/B<.022.
$$
The upper bound on $B$ uses $1.056-7(.992)/8=.188$.

Put $k=(1+3b)/(1+3g)\in(0,1)$. Averaging the two components of $\mu=M+R\eta$ gives
$$
 E X_t=Z+\frac{1+3g}{D}(-p+\eta_B+k\eta_G).
$$
Since $p(1+3g)<(Z-3.73056)D$ at the four slope corners, the same holds throughout by separate affinity. Thus $\eta_B+k\eta_G<0$. Define
$$
 W_t=C_t-B(1_{i_t=B}+k1_{i_t=G}).
$$
Then $E[W_t e_t^*]\ge E[C_t e_t^*]$. We have $2E[W_t1_{i_t=B}]=0$ and $2E[W_t d_{i_t}]=A-B(b+kg)<0$. Consequently
$$
 21.5\cdot10^{-6}\le E[W_t e_t^*]\le E[W_t e_t]
$$
for every $z\ge Z$, with no restriction on $\Delta$.

For previous/current pairs $BB,GB,BG,GG$, absolute bounds on $W_t$ are $.167,.910,1.206,.199$. Indeed in the $BB$ case $C_t\in[.021,.064]$, and the other three bounds follow from the signs and intervals in variance.md. This gives $\|W_t\|_2<.42$ and hence RMSE at least 50 ppm.

For the uniform sample result replace $B$ in $W_t$ by the empirical conditional average of $C_t$ in recession. The cancellation of the bad intercept remains exact. Empirical pair frequencies converge and the two strict signs involving $A-B(b+kg)$ and $\eta_B+k\eta_G$ continue to hold eventually, uniformly, by the conditional mean identity and the uniform martingale argument in variance.md. The upper bound for the empirical norm holds in the limit. This avoids any compactness assumption on actual intercepts.

## Checking the new slope dependence

Run python3 combined.py after verifying variance.md. The numerical test replaces 44 by 43 ppm in the affine upper bound on $h_B$. The dependence of $p$ on $b$ replaces $Z-y$ and $Z-x$ in the direct slope derivatives by $Z-y-.09$ and $Z-x-.09$. Both have absolute value at most 1.1, so the bounds 5.3 and 1.3 on the original pure slope second derivatives continue to apply. In $M_B$, the numerator $p(1+6g)$ is affine in either individual variable. For its quotient by $D$, the first derivative bound rises to $2.2+.09(1.24)/.078<3.7$ and the second to $2(1.24)(3.7)/.078<118$. The correction now adds at most $.4(3.7)+.00065(118)<1.6$ to each slope curvature. The verified margin after interpolation is 43,558 billionths.

## A second row if the mean bound is tighter

Exactly the same proof works for $Z=3.800$ whenever the stationary mean of log capital is at most $3.71741$, and likewise for the sample result when the sample upper limit obeys that bound. For a proof by contradiction the corresponding mean bound need only hold under the assumption of log RMSE less than 50 ppm, along the tested subsequence in the sample case. Use $p=.005838+.09(b-.034)$. The second row of combined.py verifies the four corners with $3.71741$ replacing $3.73056$ and gives a margin of 46,698 billionths.

For example, it suffices to prove this tighter mean bound for candidate rules with $3.800\le z<3.814$, $\Delta<.006080$ and RMSE below 50 ppm. The first row already excludes $z\ge3.814$ and variance.md excludes $\Delta\ge.006080$ throughout the remaining interval.
