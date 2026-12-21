# A second two-sided forecast with matched bounds

All errors in this section are in natural-log ppm. Start from the fixed two-line rule with slopes .965 and .963 and level centers 36.61 and 42.46. Add $s=850$ ppm in recession and $ks$ ppm in expansion, where $k=1105/1111$. This is a change in the two log intercepts, with predicted capital multiplied by the corresponding exponential. No one-sided inequality on forecast errors is used. We do not claim that both signs occur in every equilibrium.

Write $e$ for the original signed error in ppm, actual less predicted, and $p$ for the added amount. Write $x=E\log K$, $z_B=\log36.61$, $z_G=\log42.46$, $b=.035$, $g=.037$. If the mean log change in expansion is $h$, it is $-h$ in recession. The stationary conditional stock means are $x-3h,x+3h$ by the two regime transitions and predetermination, as in mid_ratio. The same identities hold at every joint sample limit. Hence
$$
 2E(pe)=10^6s[(b+kg)x-bz_B-kgz_G]=T(x).
$$
The term in $h$ cancels because $k(1+3g)=1+3b$. Set $V=E p^2=s^2(1+k^2)/2$. The ceiling and floor follow from
$$
 E(e-p)^2=E e^2+V-T(x),\qquad E(e-p)^2\ge [V-T(x)/2]^2/V.
$$
The second inequality is Cauchy against $p$. For its application $V-T(x)/2$ is positive even at $x=3.698149057834$, the maximum allowed by mid_bridge/alt.md. This proves a floor of 61 ppm. The floor comes from systematic error in the direction of the intercept shift. It says nothing about a lower bound on noise after recentering.

For the upper bound combine now_ceiling with the earlier mid_ratio certificate *before* substituting a log-mean ceiling. Its positive multiplier is 284.501078. Thus
$$
 E e^2\le\min\{7800000,11560000+284501078(x-3.710060)\}.
$$
Since the slope of $T$ is strictly between the two slopes, the upper envelope after subtracting $T$ is maximized at their crossing. Substituting it and adding $V$ gives a squared-error ceiling below $2696^2$. The ratio is less than $2696/61<44.2$. This narrower ratio depends on the introduced bias. The upper bound alone does not show the adjusted rule performs better in the economy.

The check in offset.py uses the crossing and a positive series for the logarithms. The independent arithmetic check offset2.py uses exponential bracketing and a convex mixture of the two inequalities with weight $(35000s+37000ks)/284501078$ on the increasing line. This cancels the mean exactly. Both verify the final implications of the stated inputs.
