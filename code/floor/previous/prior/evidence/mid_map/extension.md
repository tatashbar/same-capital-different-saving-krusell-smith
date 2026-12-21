# Filling seven more entries with long runs

Use the tilted residual $h_i$ of map.md with tilt .006 and its global Lipschitz bound $L_i$ from tilt.py. The loss correction here divides by the upper return bound 1.004. Take an event consisting of at least $n$ immediately preceding shocks in the other regime followed by a current shock $i$. The probability is $P_n=(7/8)^{n-1}/16$. The other regime has slope complement $d$ and log rest point $x_*=z-i\Delta/b$. When both rest points lie in the log support box, iterating the definition of forecast error on that event gives
$$
 |X_t-x_*|\le .36(1-d)^n+\sum_{j=1}^n(1-d)^{j-1}|\epsilon_{t-j}|.
$$
Multiply the Euler inequality from map.md by the event indicator. Replace the residual at $X_t$ by its value at $x_*$ with the Lipschitz allowance above. Each error times the indicator has absolute mean at most $\sqrt{P_n}R$ by Cauchy. The two current and future coefficients are bounded by 1.056 and 1.018. Divide by $\sqrt{P_n}$ to get
$$
 R\ge\frac{\sqrt{P_n}[-h_i(x_*)-.36L_i(1-d)^n]}{2.074+L_i/d}.
$$
For sample limits the event has the same frequency by the ergodic finite shock process. Shift each squared error by its fixed lag and use the bounded martingale difference law for the future term. The same proof applies. The proof uses no assertion about the frequency of an endogenous stock value.

The program rare.py rounds the Lipschitz bound up and the square root down, and includes zero in the maximum. It checks run lengths 5 through 250 by fives. The program combined.py takes the largest of the broad lower bounds, the previous 50 ppm exclusions, a sharpened unconditional mean test using 3.698149057834, and the precomputed history bounds. It calls the run test if these tests give zero. The full table is map.csv, with lower bounds stored as integers in units of $10^{-12}$ ppm. The ten rows per slope pair are sampled points. For arbitrary inputs use the command below.

~~~text
python3 combined.py .035 .037 3.748562456275 .005188436020
~~~

For an off-table request it also takes the maximum of the transferred table bounds and the two bounds of mid_lead. If a reference rule has floor $A$ ppm, subtract $10^6$ times the maximum absolute difference between predictions, evaluated at 3.58 and 3.94 in both regimes. This covers the whole interval by affinity. The reverse triangle inequality in RMS proves validity. For the two fixed references allow an additional .000001 ppm for rounding the parameters. The directed log brackets from mid_lead give this tolerance. The formula is pointwise in the coefficients, with no interpolation assumption. Zero means no positive lower bound from the test.
