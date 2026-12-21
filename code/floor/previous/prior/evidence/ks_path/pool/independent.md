# Alternate check of the eight good-regime forecast residuals

Run **python3 independent.py** for independent.txt. This check targets the eight final residual comparisons from the stationary log-error calculation. It does not replace that paper's geometric argument reducing the slope boxes to corners, or its proof converting residuals to error moments.

Write $x=\log K$, $y=x+g(z-x)$ and
$$
 H=1-(.975+A_G e^{-.64x})e^{x-y}
       +\sum_j Q_{Gj}\frac{.975+s_j-f_j}{r_j},\qquad
 s_j=A_j e^{-.64 y},\quad
 f_j=e^{d_j(z-y)-\tau_j},\quad
 r_j=.99(.975+.36s_j).
$$
Use $A_B=.99$, $A_G=1.01(16/15)^{16/25}$, $d_B=b,d_G=g$ and $\tau_B=p,\tau_G=0$. The check evaluates an upper bound at nodes from 3.58 through 4.8 spaced .005. Each exponential is enclosed using the degree-29 Taylor polynomial evaluated as an exact rational with a common denominator. The absolute remainder at arguments of magnitude at most 4 is bounded by $4^{30}/30!$ divided by $1-4/31$, less than $10^{-13}$. After rounding the polynomial down in units $10^{-13}$, use endpoints one unit lower and two units higher. The fraction in the sum increases in $s_j$ (its derivative has numerator proportional to $.64\cdot.975+.36 f_j$) and decreases in $f_j$. This gives a node bound using only exact rational operations.

For interpolation we bound $H''$ with respect to $x$ along the forecast line. For a term $t=(.975+s-f)/r$, let $\gamma=.64(1-g)$ and $\xi=d_j(1-g)$. Then
$$
 t'=\frac{-\gamma s+\xi f-t r'}r,\quad
 t''=\frac{\gamma^2s-\xi^2 f-t\cdot.99\cdot.36\gamma^2s-2t'r'}r,
 \qquad r'=-.99\cdot.36\gamma s.
$$
Throughout the domain $3.58\le x\le4.8$, $3.58\le z\le3.8$, $.037\le g\le.039$, $.034\le b\le.036$, $0\le p\le.005$, we have $3.58\le y\le4.8$, $s<.107$, $.94<f<1.02$, $r>.965$, $|t|<.15$ and $|t'|<.13$. For the negative term preceding the sum use $e^{x-y}<1.052$ and bound its absolute second derivative by $1.052(.975(.04)^2+.107(.64)^2)$. Dropping the nonnegative first term in the numerator of $t''$ gives $H''\ge-.07$ by these bounds. Thus $H$ lies below its endpoint chord plus $.07(.005)^2/8$ on every cell. The eight resulting strict negative margins all pass the original thresholds.
