# A uniform positive bound and three special forecasts

Assume the stationary equilibrium and exact conditional employment flows of ks_path/runs.md. Write the log rule as $X+d_i(z-X)-p1_{i=B}$, with $X=\log K$, $b=d_B\in[.034,.036]$, $g=d_G\in[.037,.039]$. Centers in levels are $u_B=\exp(x)$ for $x=z-p/b$, and $u_G=\exp(z)$. These results apply to population log RMSE and almost sure sample liminf, uniformly in the indicated sets.

* For arbitrary intercepts, RMSE is at least $10^{-8}\sqrt{(7/8)^{2640000}8^{-2002}/2640000}>10^{-77476}$.
* At $b=.035,g=.038$ and $(z,p)=(3.755,.0051),(3.760,.0050),(3.760,.0051)$, RMSE is at least $10^{-6}\sqrt{(7/8)^{2990}8^{-301}/3290}>10^{-231}$. In fact this covers the whole closed rectangle in these two intercept coordinates.

The bounds establish strict separation but convey essentially no economic magnitude. For the first result only, use the prior 50 ppm exclusions in ks_histories (lower centers, spread and upper expansion center) to restrict to $3.74052<z<3.76789$, $x>3.58929$, $.003<p<.0065$. The second result needs no prior 50 ppm tests.

## Finite trees

From almost any history test the next $H$ decisions along the indicated homogeneous runs and every continuation of length at most $J$. For the general test use $H=2640000,J=2000$ and tolerance $\gamma=10^{-8}$. For the special test use $3290,300,10^{-6}$. Suppose all tested errors are at most $\gamma$ in absolute value. As $36.23<K\le50.9$ gives $3.58<X<3.94$, after $n$ consecutive decisions in regime $i$ the distance to its log center is at most $.36(.966)^n+\gamma/.034$. Use $n=400,v=.0000007$ in general and $n=350,v=.000032$ in the special case, so this is below $v$. This holds independently of the next regime. Each decision maps $K$ between $K^{1-d_i}(u_i e^{\pm v})^{d_i}$, as $.034v>\gamma$.

A contradiction gives a violating node with conditional probability at least the numerator inside the corresponding square root, by charging $1/8$ for the first regime and each arbitrary letter and $7/8$ for repeats. The general allowance includes a spare switch. Conditional expected counts are therefore at least that numerator. Use stationarity or the bounded martingale differences on disjoint blocks in ix_finite/proof.md, followed by finite nets since the error norm is uniformly Lipschitz on bounded stock support. Nets may be taken in the closure of the remaining region. Exterior tests already apply uniformly. This needs no positive probability for any infinite run.

## Expansion test

Use $n$ initial G decisions followed by $T$ further G decisions, testing up to $j$ arbitrary letters after each prefix. Throughout these $T$ decisions, including their terminal stock, $M\le K\le C$. The following rows give $m\le u_B e^{-v}, M\le u_G e^{-v}, C\ge u_G e^v$.

| Case | $m$ | $M$ | $C$ | $B,G$ | $T,j$ | Terminal mean upper | Margin |
|---|---:|---:|---:|---|---|---:|---:|
| Special |36.93|42.73|42.95|.035,.038|2640,300|42.70161175|.02838825|
| General if $u_B\ge37.104,z\ge3.7507$ |37.10|42.54|43.32|.036,.037|5500,800|42.25365896|.28634104|

At a lower stock label $k\in[m,M]$ successor floors are $k^{1-B}m^B,k^{1-G}M^G$, respectively. Use monotonicity in the stock, $b\le B$ and $g\ge G$. Round down to the cent by integer powers. Apply the consumption lower curves of ks_path/runs.md, starting at .01 times cash, with the same trial savings. First use 900 updates with unconditional label 36 and no forecast assumption, then $j$ updates with these successor labels. Thus forecasts are needed only on the tested branches. Higher returns and lower earnings at the destination lower the harmonic consumption bound by true consumption concavity through zero. At trial saving $a$, a lower harmonic ordinate $w$ gives a valid lower point $(a+w,w)$. Chords and a final ray of slope .01 preserve it.

At $M$ use the resulting G curves. At asset knots $0,.25,\ldots,400$ evaluate saving at upper cash from return at $M$ and earnings at $C$, subtracting the lower consumption there. Use the terminal recursion of runs.md with G-to-G unemployment probabilities $1/3,1/36$. True expected terminal wealth is increasing and convex by composition, and its slope bound updates by multiplication by $.99R_G(M)$. Interpolate upper values by chords and extend the last knot using this slope bound. If the two initial zero-asset bounds are $V_e$ and slope bound $D$, integrating gives at most $\max_e V_e+DC$ even with unbounded wealth. In millionths the primary triples are $(37809258,37809392,113905)$ and $(41432614,41432615,18953)$. Both contradict $K\ge M$.

## General case with $u_B\ge37.104,z\le3.7507$

Test 400 B decisions followed by G and both possible next letters. Use the aggregate Euler inequality from ks_path/history/paired.md and ix_paths/variance.md at G, with the rule itself as reference. It implies $-h_G(X)\le2.1\gamma$ since the current and both next errors are small (coefficients bounded by 1.056 and 1.007). Here $|X-x|<v$. At $x\ge3.6137$, set $u=g(z-x)$, $s_i(t)=A_i e^{-.64t}$ with $A_B=.99,A_G=1.01(16/15)^{.64}$, $N_i=.975+s_i$, $r_i=.99(.975+.36s_i)$. Then
$$
 h_G(x)=1-N_G(x)e^{-u}+\frac{N_B(x+u)-e^{-bu}}{8r_B(x+u)}
 +\frac{7[N_G(x+u)-e^{(1-g)u}]}{8r_G(x+u)}.
$$
For fixed $x,u$ increase $b,g$ to .036,.039. Over $0\le u\le.039(3.7507-x)<.006$ the quotients are positive, $.078<s_i<.108$ and $r_i>.99$. The resulting derivative in $u$ is at least $1.053e^{-.006}-(.07+.875(.961)1.007)/.99>0$, discarding positive denominator contributions. Use the upper endpoint of $u$.

The resulting function is checked on $[3.6137,3.7507]$ at step .0001. Its absolute second derivative is below .2. Indeed each quotient before weights is below .15, with denominator derivatives bounded by .025 and .016, and numerator derivatives bounded by $.07+.04(1.01)$ and $.045+.04^2(1.01)$, using affine exponential arguments and $|(x+u)'|\le1$. Differentiating numerator equals denominator times quotient gives bounds .125 and .06. The front term contributes at most $(.975(.04)^2+.108(.64)^2)1.01$. The original $h_G$ as a function of actual $X$ with fixed coefficients has derivative bounded by .4 by the same first derivative estimates, as child log forecast growth has derivative at most .04 in absolute value. Allow $.2(.0001)^2/8+.4v+2.1\gamma$. The remaining contradiction exceeds .0000024.

## General case with $u_B\le37.104$

After 400 B decisions, split the center range at 36.60 and 36.90. The ensuing stocks while B persists lie in $[36.23,36.61],[36.59,36.91],[36.89,37.11]$ respectively. Call the applicable upper bound $l$. Given a stock ceiling $k\in[l,43.31]$, arithmetic-geometric mean gives successor ceilings $.96608k+.03392l$ and $.961k+.039(43.31)$. Apply ks_path/endpoint/pv.py as in ix_finite for the first 2,000 future earnings. The residual tail is at most $2000/1.006^{2000}<.02$ by the unconditional bounds beyond those letters. On the .001 mesh, maximum payroll before this allowance is below 273, and the three minimum gaps from 99 times employed wages are 9.596016, 7.479299 and 6.193120 or more. By the household budget bound and $.99R_B(37.11)>1+\eta$, $\eta=.00017$, saving is at least $(1+\eta)a+.06$ when employed and $(1+\eta)a-3$ otherwise.

Keep a cohort employed through 9,600 B decisions. Its mass exceeds $.9\,2^{-640}$ since $(43/45)^{15}>1/2$. Its wealth per person reaches at least $.06((1+\eta)^{9600}-1)/\eta>.246/\eta+4$. Follow **all** its descendants for another $644\cdot4080$ B decisions. At every date the unemployment fraction is at most .1, since the update $q\mapsto.6q+(2/45)(1-q)$ preserves this bound. Thus mean wealth in the cohort updates from $A$ to at least $(1+\eta)A-.246$. The excess over $.246/\eta$ more than doubles every 4,080 decisions. This cohort alone contributes more than $.9\cdot4\cdot2^4=57.6$ to the terminal stock, contradicting the unconditional ceiling 50.9. Including the arbitrary letters takes at most 2,639,520 decisions.

## Verification

Run python3 on bridge.py, primary.py and second.py, with sibling directories ix_paths, ks_path and now_review. Transcripts are bridge.txt, terminal.txt and second.txt. The alternative uses now_review/cash.cpp with all knots, initial ordinates rounded down from $a/99$, explicit conditional transitions and inverse scale $10^{13}$. It computes prices independently and interpolates children before mixing at scale $10^8$. Its mean bounds are 42.6762344085 and 42.2191578316. Terminal integer products fit signed 64 bits, since in the second calculation chord products are below $1000(10^8)^2/4$, tails below $10(10^8)^2$, and the first uses smaller scales with checked cash interpolation products. The C++ programs use widened integer products and undefined-behavior checks. The independent payroll and cohort check is now_review/short.py. No floating-point acceptance is used.
