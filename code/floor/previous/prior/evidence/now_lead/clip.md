# A forecast with both signs guaranteed

Use offset.md with $s=1100$ instead of 850 and call this the raw prediction. Set $T=42.20$. In expansion only, when current stock is at most $T$, replace the raw predicted level by its minimum with $T$. Make no other change. All errors below use ppm of natural log. This explicit forecast has stationary RMSE between **50 and 2930 ppm**, a ratio at most 58.6. It is a different forecast from the fitted pair.

## Both signs occur

Let $m$ be the lower endpoint of stationary stock support. The enclosed wide test of ks_path/runs.md gives $m<37.385$. Starting below $T$, a sufficiently long expansion forces stock strictly above $T$ by the increasing lower map $p_G(k)=.95475F_G(k)-.9485$ of now_free. Raising the positive output comparison to power 25 gives $p_G(T)>T+.00068$. The cap applies at equality as well. The first strict crossing then gives positive signed error. Starting below $T$ has positive probability, as does the needed finite word. For negative error, the raw recession fixed level is above 37.385 and the expansion fixed level is higher. On all current stocks at least $m$, both raw predictions exceed $m$ by a common positive amount by monotonicity. The cap also exceeds $m$. Successors arbitrarily close to $m$ have positive probability.

## Ceiling

Let $e_c$ be the new signed error, $p$ the raw intercept shift and $D$ the log reduction of the prediction in ppm. Then $e_c=e-p+D$. The cap can bind only at $X>3.741$ (so $K>42.14$) and $D\le1330$ by clipping at $T$. A positive increase of squared error requires $K'>T$ when the cap binds. This can happen at most once per expansion run since $p_G(T)>T$ and $p_G$ is increasing. Its frequency is at most $1/16$, the frequency of entries into expansion. On that crossing $e_c\le7400$ by the stock increments in ks_path/forecast/forecast.csv and $\log(1+x)\le x$. Thus
$$
 E e_c^2\le E(e-p)^2+1330(14800-1330)/16<2930^2 .
$$
The raw bound is below 7,420,000 by offset.md with this new $s$. The same argument works in sample limits.

## Floor

Suppose RMSE is at most 50 ppm. Start a comparison log stock $Y$ at 3.94 exactly 220 dates in the past. Apply the raw rule on the actual regime word and round up on a grid of step .0001. The probability of current expansion and $Y\ge3.735$ is below .112 by exact propagation of regime probabilities, starting with equal masses. The true stock never enters this grid calculation. Since the cap only reduces the prediction, iteration gives
$$
 (X_t-Y_t)_+\le10^{-6}\sum_{j=1}^{220}.965^{j-1}|e_{c,t-j}|.
$$
The right side has RMS at most $.000050/.035$. Therefore the cap binds with probability at most $.112+(50/210)^2$, by the .006 separation in log stock. The same bound holds along subsequences of sample averages by finite-word frequencies and the triangle inequality. The raw projection bound yields
$$
 -E[p e_c]/1100\ge 307-1330(.112+(50/210)^2)>50.
$$
This contradicts Cauchy since $0<p\le1100$. The ratio uses a systematic component and does not measure only conditional variation.

Run clip.py and clip2.py. The two programs use forward mass propagation and backward event probabilities on separate meshes (.0001 and .00008), together with the two proofs of the raw ceiling. Each uses only integer or rational bounds.
