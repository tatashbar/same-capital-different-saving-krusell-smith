# Sharper mean bound with piecewise linear potentials

Under the stationary assumptions of mid_mean/mean.md,
$$
 E\log K_t\le3.698436.
$$
The same bound holds almost surely for the limsup of the sample mean. Use the unconditional mid_bridge/cash.dat curves and the proof in the Euler correction and polygon check sections of mid_mean/mean.md. There are two changes.

1. Use the local pot.txt, with the same units, knots and tail conventions. The four functions $V_v$ are increasing and 1-Lipschitz. Their slopes need not be ordered. Convexity of **true saving** still bounds the feasible polygon by the upper chord between asset knots. On each cut polygon each $V_v$ is evaluated on a single affine piece, so the boundary proof uses no convexity of the potentials. Above asset 100, monotonicity and the unit slope bound suffice. This relaxation applies to the Euler polygon proof only. The earlier argument bounding a convex composition directly at asset knots still requires convexity.
2. Use the local curve.txt for the quadratic stock correction. The first entry divided by $10^9$ is the multiplier $1.227683002$ for the unscaled conditional household drift. The remaining 24 entries divided by $10^9$ give coefficients of $(j-k)_+^2$ in the stock potential for $j=37,\ldots,48$, first for recession, then for expansion. All are nonnegative. The same decreasing-potential test gives regime upper bounds 3.642870097 and 3.754001503. Their mean is 3.698435800.

Numerical linear programming selected the potential entries. Their acceptance uses integer and rational arithmetic. First generate mid_bridge/cash.dat, then run sh run.sh here and compare with checked.txt. The earlier lines show the consequences of the multiplier in pot.txt before the quadratic correction. The final line gives the stronger test. Keep the local out file for any subsequent drift comparisons.
