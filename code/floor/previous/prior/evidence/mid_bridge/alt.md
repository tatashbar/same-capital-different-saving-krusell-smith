# Tighter unconditional ceilings

Use the second population potential in mid_mean/alt and the same two one-quarter predictors as in bridge.md. No fitted forecast assumption enters. The following are upper bounds on stationary expectations and on the almost sure limsup of sample means.

| Quantity | Upper bound |
|---|---:|
| Mean capital | 40.456720625749 |
| Mean log capital | 3.698149057834 |
| Updated rule mean absolute log error, ppm | 932.265251 |
| Updated rule mean absolute relative error, ppm | 931.831 |
| Original rule mean absolute log error, ppm | 960.506915 |
| Original rule mean absolute relative error, ppm | 960.046 |

As a first calculation, use only the bound $E\log K\le3.698436$ from mid_mean/alt. The witnesses in bridge.md then give $EK\le40.509470$. Feeding the unrounded stock ceiling into the older formula of ks_path/forecast/mean.md and the updated formula of mid_formula/mean.md gives upper log errors of 1141.475 and 1062.545 ppm, respectively. The log-mean witnesses in bridge.md give 979.783 and 951.550 ppm. The corresponding relative ceilings are 979.304 and 951.098 ppm. This calculation is in report.py and checked.txt.

The table above uses cell-specific information retained in the population proof. Apply the proof of joint.md unchanged with the following substitutions.

* Use the household potential in mid_mean/alt and its unscaled drift bound $r_{hi}/10^{10}$ from mid_mean/alt/out. The population proof bounds this conditional drift for each cell before choosing its positive multiplier or adding any stock potential.
* Use the four files below in place of the original files containing the multiplier and stock potentials. The file format and units are identical. In particular the first number after the objective letter scales the population drift by $f$. The potentials are independent for the four objectives.

| File | $10^{12}f$ | $10^{12}$ times the upper mean bound |
|---|---:|---:|
| altK.txt | 52208713119395 | 40456720625749 |
| altX.txt | 1229784452541 | 3698149057834 |
| altN.txt | 41650821737 | 932265251 |
| altO.txt | 41631718230 | 960506915 |

The proof checks the 56,524 vertices separately for each file. The potential search used numerical optimization. The checks on the saved integers use exact arithmetic. The relative mean absolute error bound follows by applying $a-a^2/2+a^3/6$ to each upper log error $a$ in log units. These are mean absolute errors, including bias. They do not control root mean square error at the same scale.

After generating cash.dat with **python3 floor.py**, run **sh run.sh** in mid_mean/alt and retain its output file out. Return here and run **python3 alt.py**. Compare the printed numbers with alt.txt.
