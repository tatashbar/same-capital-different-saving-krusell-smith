# A second integer implementation of the error bound

Use the same allocation and witness as loss.md. The alternative program checks the stationary squared-error calculation. It shares the offset file, the harmonic argument and the log brackets. It does not repeat the household or harmonic checks.

In now_loss run

~~~sh
python3 -c 'from header import z; print([(v.l,v.u) for v in z])'
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all bellman.cpp -o bellman
./bellman
~~~

The reference brackets, in units of $10^{-14}$, are $[360032142713211,360032142714212]$ and $[374856245627507,374856245628508]$. The program uses their left endpoints and checks the effect of the width 1001.

Take 80 subdivisions per offset segment, so the step is $1/40000$ and one grid index is represented by $H=2000000$ integer units. For node $k$ of the full grid and offset numerator $w$ (the sum of the two adjoining offset integers times nonnegative weights summing to 80), the contribution of the offset to the successor index, in those units, is exactly $w$. For $d=35$ or $37$, the slope term is the integer $k(1000-d)H/1000$. The remaining intercept term, rounded down from the left bracket, places the successor index within two integer units of the true unperturbed one. The squared offset in squared ppm is $w^2/(80^2 10^6)$. Round costs and continuation values up in units of $10^{-5}$ squared ppm.

On a current cell whose approximate successor crosses knot $j$, let $c,d$ now denote the two lengths on opposite sides of that knot in units of $1/H$ grid steps. The maximum excess of the broken line over its chord equals the positive slope drop times $cd/[H(c+d)]$. With $w$ now the integer mixture of child potentials before division by 8, this gives an allowance
$$
 \left\lceil \frac{cd(2w_j-w_{j-1}-w_{j+1})_+}{8H(c+d)}\right\rceil
$$
at both current endpoints. Take the larger allowance shared at a node. The proof of loss.md otherwise applies directly.

The program takes 480 uncentered, nonnegative updates starting at zero. The next application gives maximal excess 1503928 units. The greatest adjacent difference is 3904325 units. Adding the ceiling of twice this difference divided by $H$ gives 1503932 units, or 15.03932 squared ppm. The program checks a conservative ceiling of 15.04640 and a greatest adjacent difference below 10000000 units. The rare perturbation adds less than $10^{-7}$ squared ppm by the same calculation as in loss.md, using Lipschitz constant at most $40000(10000000)/10^5$. These checks suffice for RMSE below 3.879 ppm. No centering, stochastic simulation or floating-point computation is used.

## Separate check of the aggregate harmonic comparison

The additional script harmonic.py does not import either of the existing interval libraries. It reads the same witness offsets. It reuses the analytic monotonicity in $b$ and the curvature bound $.06$ proved in loss.md. It checks the full continuum at $b=0$ by a different mesh, inverse calculation and exponential enclosure.

Replace both log centers by decimals within $\epsilon=10^{-11}$, certified by exponentiating their brackets. For any argument of absolute value below 4, evaluate the positive degree-ten Taylor sum at its absolute value divided by 256, then square eight times with outward rounding at scale $10^{21}$. The omitted tail before squaring is below $2/(64^{11}11!)<10^{-21}$. For a negative argument reciprocate with the order reversed. This gives separate lower and upper scalar bounds.

Use a regular mesh of step $.0004$ containing every parent knot. Find each relevant child knot in the ordered image of the parent knots and invert by linear interpolation. Under the center perturbation the successor function moves by at most $.037\epsilon$ uniformly. Its slope is at least $.959$, so each true preimage lies within $\epsilon$ of this computed point, or within $\epsilon$ of the corresponding endpoint if the perturbed image no longer contains the target. Both endpoints are tested. This argument remains valid at changes in the active parent segment.

At either a regular or inverse point the true growth differs from computed growth by at most $(.041+.037)\epsilon$, so the child stock in logs moves by less than $2\epsilon$. Child growth at the prescribed perturbation differs by at most $(2(.041)+.037)\epsilon<\epsilon$. Apply these allowances separately to the negative front term, the numerator of each child comparison and the positive gross return. For lower enclosures $v_0,v_1$ of the child ratios take $8v_0v_1/(7v_{1-i}+v_i)$ as the lower harmonic contribution. This uses monotonicity in both arguments.

The 5,520 tests give an endpoint lower bound of $283163/10^{14}$. Subtracting $.06(.0004)^2/8$ leaves $163163/10^{14}>0$. Only the numerical harmonic test is duplicated here. The surrounding allocation restrictions and analytic derivative bounds remain common to the two checks.
