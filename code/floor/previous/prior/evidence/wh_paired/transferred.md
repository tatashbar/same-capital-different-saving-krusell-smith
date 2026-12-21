# Applying the four-date comparison

This refinement uses the separate proof of wh_households/transfer.md. The comparison there permits the following new polynomials in place of the ones in sharper.md, with the same scaling and normalization.

~~~text
3086039386405 386476108944 -11665537651 1115200847 -136638177 19624045 -2806123
3108067579326 387250267245 -11725861499 1122473200 -137471681 19862327 -2990069
~~~

Use transfer_poly.py for the exact coefficients and checks. On $[36,53]$ the argument of the powers has magnitude at most one. Subtracting the sum of the absolute nonconstant coefficient differences from the constant difference bounds $H_G-H_B$ from below. Adding gives an upper bound. The code verifies $.015\le H_G-H_B\le.03$ and the same range and derivative conditions as sharper.md. The Euler residual margins at the effective losses in wh_households/transfer.md exceed 16 and 17 billionths. Here the comparison in that note is essential. One cannot directly use its effective losses as lower bounds on individual conditional losses.

Applying the same 300-transition proof of sharper.md gives the table below. The mean log stock and its sample liminf are at least $3.670900481$. All rounding is downward for final lower bounds. As before, the polynomial coefficients were explored numerically and all acceptance tests use integers or fractions.

|Regime|$d_0$|$d_1$|$Z$|Unconditional MAE floor, ppm|Unconditional MSE floor, ppm squared|
|---|---:|---:|---:|---:|---:|
|G|.037|.039|3.74052|22|2500|
|G|.037|.038|3.74154|27|2514|
|G|.037|.037|3.74289|33|2501|
|B|.034|.036|3.58929|33|2513|
|B|.035|.036|3.59177|27|2510|
|B|.036|.036|3.59443|22|2510|

Run **python3 transfer_poly.py** with assertions enabled and compare with transfer.txt.
