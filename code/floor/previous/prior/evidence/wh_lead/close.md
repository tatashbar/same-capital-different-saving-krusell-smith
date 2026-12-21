# Combining the population drift, the forecast and the variance

All statements here concern the same stationary quarterly benchmark and the slope rectangle in the main report. Take a candidate with RMSE strictly below 50 ppm. The prior theorem restricts $3.74031<z<3.800$. Use the strict spread bounds of wh_paths/age.md. Put $\mu=E X$, $V=\operatorname{Var}X$, $F=4.42984$, and $M(z)=3.66360+.91(z-3.740)$. The mean test in that appendix gives $\mu>M(z)$ by taking the reference point equal to $z$. In particular $M$ is increasing.

## A direct exclusion down to 3.768

If $z\ge3.768$, the run-length spread inequality implies the coupled forecast bound required by row 768 of wh_upper. Its correction has RMS at most .00415. The population drift proof in wh_moments gives
$$
 \mu\le A+F[V+(\mu-3.693)^2],\qquad
 A=(3.600952+3.766319)/2+84(.00415)^2.
$$
The variance proof gives $\mu<3.755$ and $V\le.000859$. Define $\psi(y)=y-F(y-3.693)^2$. Its derivative is positive on $y\le3.755$, since $2F(.062)<1$. But
$$
 \psi(\mu)\le A+F(.000859)<\psi(3.68908)=\psi(M(3.768)).
$$
This contradicts the necessary mean. Hence $z<3.768$.

## Reusing the same household comparison just below the reference

Now assume $3.76789\le z<3.768$. Write $Z=3.768$. The fixed label update in wh_upper still satisfies
$$
 \log J_i(n)\le \log n+d_i(z-\log n)-\Delta1_{i=B} + .039(.00011)
$$
whenever $J_i(n)>36$. Indeed in expansion the loss in forecast growth from using the lower $z$ is at most $.039(Z-z)$. In recession the slope-dependent upper spread is affine in $z$ and its slope is .0065. Thus the loss is at most $(b-.0065)(Z-z)$. The choice of the smaller slope-endpoint value at the label and the Taylor and logarithm enclosures give the same one-sided bound at the computed update. A label equal to 36 cannot exceed actual capital.

The invariant $T_t\le1.05K_t$ uses only the unconditional stock floor and the fixed label maps. All pointwise policy and drift checks therefore remain valid. Only the RMS of the stock discrepancy changes. Denote it by $d_*$ and the RMS of the policy correction by $a$. We have
$$
 d_*\le\frac{.00005+.039(.00011)}{.034},\qquad
 (a-3\cdot10^{-10})_+^2\le.991a^2+d_*^2/14 .
$$
Substituting $a=.00450$ strictly violates this inequality, and division by $a^2$ excludes every larger value. The drift proof consequently holds with .00450 replacing .00415 in $A$. Since $z<3.770$, the sharper variance ceiling .000803 now applies. The same $\psi$ comparison at $M(3.76789)=3.6889799$ has positive margin exceeding .000014646. Hence $z<3.76789$.

## Using the particular slopes

Suppose $3.765\le z<3.76789$. Row 765 gives the same household comparison with RMS at most .00415. Run the same population drift calculation on its table with the same potential and penalty. The rounded caps are $3.601038,3.768426$. At $y=3.689783$ the $\psi$ comparison with variance ceiling .000803 has positive margin exceeding .000001303, so $\mu<3.689783$.

Use the upper spread row in the age proof at $Z=z,p=U(z,b,g)$. Recall the coefficient $C_t$, the number $B=2E[C_t1_{\{i_t=B\}}]$ and the reference errors $e_t^*$. Put $k=(1+3b)/(1+3g)$ and $\lambda=b+kg$. Apply the same centering as in the mean row, $W_t=C_t-B(1_{\{i_t=B\}}+k1_{\{i_t=G\}})$. The bounds $B>.144,\ \|W_t\|_2<.35$ still hold, since both B tests use the same weight and coefficient bounds. The conditional mean identity now reads $\eta_B+k\eta_G=p-\lambda(z-\mu)$. The recession intercept cancels exactly and $z=Z$, so
$$
 2E[W_t\epsilon_t]=2E[W_te_t^*]\ge31.3\cdot10^{-6}-B[p-\lambda(z-\mu)] .
$$
If $\mu\le z-(p+.000026)/\lambda$, the right side exceeds $35\cdot10^{-6}$, contrary to Cauchy. Thus a necessary additional test in this range is
$$
 z-\frac{U(z,b,g)+.000026}{b+kg}<3.689783.
$$
The left side increases with $z$ because $\lambda>.0065$. At fixed $z,g$, it is a ratio of affine functions of $b$ with positive denominator. Checking the endpoints of $b$ is sufficient when $g=.039$. This excludes $z\ge3.765$ for $b_G=.961$. For $(b_B,b_G)=(.965,.962)$ direct substitution excludes $z\ge3.76666$.

All steps apply to limiting empirical moments by the subsequence arguments in the other appendices. Run close.py for these rational comparisons.
