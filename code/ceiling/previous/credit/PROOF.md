# A lower consumption bound from future excess saving

## Statement

Take a strictly stationary sequential equilibrium of the quarterly benchmark. Assume log utility, discount factor $\beta=.99$, finite household values, nonnegative assets, zero benefits, positive finite capital, market clearing, the prescribed aggregate Markov transitions as the only new public shocks and exact employment flows after each personal history. The public history may include both population and contingent continuation tree. Work at almost every public history together with all finite descendants.

Use the model notation, cash policy properties, Euler inversion, stock predictors and stock support from the earlier lower-policy proof. In particular $36.23<K\le50.30$, $p_j=F_j-H_j$ from wh_paired/transferred is the lower stock predictor, and improved.csv bounds increments. Cash policies are increasing and concave through zero with slopes in $[.01,1]$. The optional truncated-asset correction uses $\mathbb E_\mu(a-18)_+\le37.1$. In regime $j=0,1$ define the excess $d=q-p_j(k)$ for realized successor stock $q$ at stock $k$. Define
$$
 Z_0=0,\quad Z_{n+1}=d+.84(Z_n)'_j+.10(Z_n)'_{1-j},\quad Z=\lim_n Z_n,
$$
where primes denote successor histories. The coefficients are transition probabilities times $.96$ on a repeat and $.80$ on a switch. By monotonicity of $k-p_j(k)$ the stock cells give
$$
 0\le d\le.36218790<D=.366,\qquad 0\le Z-Z_n\le M(.94)^n,\qquad M=6.1=D/.06.
$$
For each row $h,j,b,r$ of either credit.csv or tilt.csv on $k\in[h/50,(h+1)/50]$,
$$
 d+\gamma Z\le B,\qquad \gamma=r/10^8,\quad B=b/10^8. \tag{1}
$$
The second file uses the additional truncated-asset premise. At 40 using the right cell the recession values are $B=.28353836$, $\gamma=.01678389$. The continuation variable $Z$ is for proof only. There is no need to observe it to apply a capital-only rule.

## 1. Fixed excess trees

Fix arbitrary excesses in $[0,D]$ on a finite regime tree of height $n$. At a hypothetical stock $k\in[36,51]$ propagate $q=\min(51,p_j(k)+d)$. Use the earlier exact 1,350-step lower comparison policy at the leaves with predictor $p$. At earlier nodes define recursively $g(k,x)=J(s)$ at $x=s+J(s)$, where $J(s)$ is the harmonic mean under the parent row of the benchmark joint transition of
$$
 g_{v,e}'(q,R_v(q)s+e y_v(q))/(\beta R_v(q)).
$$
Here $v,e$ denote child regime and job. When the tree carries the actual excesses, clipping is inactive and comparison by Euler inversion bounds actual consumption below by $g$.

For each fixed excess tree these policies are nondecreasing and jointly concave in $(k^8-36^8,x)$ with cash slopes in $[.01,1]$. To verify the extension of the earlier shape proof, put $r=1/R_v$. The perspective of a child policy in transformed stock and cash is evaluated at
$$
 r(q),\quad r(q)(q^8-36^8),\quad s+e r(q)y_v(q).
$$
It is concave and nondecreasing in these arguments by concavity through the origin. In interpolation one can first increase the scale $r$ then the other coordinates within the domain. The three functions $r$, $r(q)(q^8-36^8)$ and $ry_v$ are increasing with second derivative divided by first at most $7/q+.0016$ as in the earlier proof. Before clipping $q'=p'_j$, $q''=p''_j$, and $q-kq'=p_j-kp'_j+d$ is at least as large as there. The same inequalities thus prove concavity in transformed stock. Clipping to a constant preserves concavity for increasing compositions. The same harmonic mean and Euler hypograph arguments prove the remaining assertions. The excess tree, hence $Z_n$, stays fixed in this stock interpolation.

## 2. Present excess interpolation

Fix present saving, stock and both child trees. Put $q_0=p_j(k)$, $q_1=\min(51,p_j(k)+D)$. Each of the three functions just considered at $q=\min(51,p_j(k)+d)$ is bounded below by the chord with weight $\theta=.95d/D$ on the high endpoint. Indeed put $A=7/36+.0016$, $U=AD$. For each function $f$ above, $f'(q)e^{-Aq}$ is nonincreasing. Its fractional rise at fraction $t>0$ of the interval is therefore at least
$$
 \frac{e^{At(q_1-q_0)}-1}{e^{A(q_1-q_0)}-1}
 \ge\frac{t}{1+U/[2(1-U)]}>.95t.
$$
The exponential series with $1/m!\le1/2$ for $m\ge2$ gives the middle estimate. The stock fraction is at least $d/D$. Perspective and harmonic concavity now give the same chord lower bound for the Euler ordinate $J(s)$.

## 3. Exact affine lower estimates

On stock knots $36,36.1,\ldots,51$ keep triples $(x_i,y_i,u_i)$ at scale $S=10^8$, representing lower values $y_i+u_i z$ at cash $x_i$ for $z=Z_n/M$. Interpolate linearly in cash and extend beyond the last cash knot with slope $.01$ holding the bonus fixed. Initialize with cash.dat and zero bonuses. These data bound the exact finite leaf iterates below. At each step use trial savings as in the earlier lower-policy proof through the first grid point at or above 100. The grid only chooses trial points.

For each trial saving and present excess endpoint $0,D$, evaluate the affine child estimates in the respective normalized continuations $z_v$. Round successor stock down using the directed production calculation. This is safe by monotonicity of the perspective expression at fixed child tree. Use return rounded up and wage down, since consumption divided by return decreases weakly in the return by concavity through zero. Round child cash down. Interpolate in transformed stock, rounding the weight toward the upper knot down. This is valid by comparing the estimates first with the true finite comparison values at both endpoints and applying monotonicity. Both constant and bonus round down separately at each interpolation.

At each endpoint the harmonic mean of the lower affine expressions after division by $\beta R$ is concave in $(z_B,z_G)$. Thus it exceeds or equals the product-weight mixture of the four corner values. No feasibility of fictitious corner policies is required. Only the affine estimate at the actual continuation enters the comparison. In the first step both continuation coordinates equal zero. At each corner round reciprocals upward at $10^{11}$ then the Euler ordinate downward at $S$.

Let $h_0$ be the computed ordinate at present excess zero and both continuation bonuses zero. It is a lower bound throughout by nonnegative bonuses and monotonicity of the exact Euler ordinate in present excess on fixed child trees. For each other corner set
$$
 W=.064\,1_{\text{high present excess}}+.84\,1_{\text{high repeat}}+.10\,1_{\text{high switch}}.
$$
Use as bonus $u$ the minimum of 1 and all rounded-down values $(h_{\rm corner}-h_0)_+/W$. If a difference is negative then $u=0$ and the unconditional estimate applies. Otherwise the two mixtures prove $J(s)\ge h_0+u Z_{n+1}/M$ since $.064\theta\ge d/M$. At trial saving $s_i$ this gives the lower cash point $(x_i+u_i z,y_i+u_i z)$ with $y_i=h_0(s_i)$, $x_i=s_i+y_i$, now writing $z=Z_{n+1}/M$. Skipping trial points is valid. Keep the origin throughout.

To return to fixed cash $x_i$ choose a preceding knot $k$ with $x_k+u_k\le x_i$, taking the origin if necessary. The chord between these two shifted points at $x_i$ yields at least
$$
 y_i+z u_i\frac{s_i-s_k}{x_i-x_k+(u_i-u_k)_+}.
$$
Round this smaller bonus down. The kernel corrects in descending order, so both bonuses in this formula are the uncorrected ones. This proves the induction.

## 4. Aggregate calculation

Take $n=120$. Use the earlier conditional asset CDF proof with global ceiling 50.30, improved.csv, 750 global and 160 local upper-policy steps, 500 global and 140 local distribution steps and labels $m=\min(4000,\lfloor200a\rfloor)$. Use the smallest covering ceiling and round CDFs up at $10^{-8}$. By quantile coupling each actual asset exceeds or equals its assigned label divided by 200. At cell $[l,r]$ the residual
$$
 c_e(R_j(k)a+e y_j(k))-.01R_j(k)a
$$
is nondecreasing and concave in $a$. Evaluate the table at $l$ and label asset $m/200$ using capital income $R_j(r)m/200$ rounded downward and wage $y_j(l)$ rounded downward. Subtract $.01$ times lower capital income rounded up. The cash slope floor justifies lower substitution. This gives an affine estimate valid at every actual asset above the label.

In tilt.csv for $l>43$ additionally try $t=.005,.007,\ldots,.039$. Subtract $t\min(m/200,18)$ from the constant. For labels below 18 take the componentwise minimum with the two coefficients at 18. This bounds the residual less $t\min(a,18)$ below by concavity up to 18 and monotonicity thereafter. Add $t(l-37.1)$ to the integrated lower bound from the truncated-asset premise. Any tested choice is valid. The program chooses the strongest at $z=1/2$, including the zero-tilt candidate.

Finally $H_j(k)-.01R_j(r)k$ increases, so bound above by the right endpoint with a lower return. Subtracting the population estimate gives $d\le A-b Z_{120}/M$ for $b\ge0$. Round $B=A+b(.94)^{120}$ up and $\gamma=b/M$ down at scale $10^8$. This proves (1).

## Replication and margins

Pass the earlier lower-policy directory and optionally its regenerated cash.dat path to the local run.sh. Without the second argument the script recomputes the cash table. It compares both complete output tables and the transcript. Products for the harmonic mean, slopes and interpolation in gain.cpp use signed 128-bit intermediates with undefined-behavior trapping. Vector interpolation widths are below $8S$ and queried values below $6S$, so products and sums are below $48S^2$. The CDF weights add to $S$.

The stock allowance $.366$ clears the verified maximum by at least $.00381210$. The interpolation test $.95(.064)=.0608$ clears $.06$ by $.0008$. The truncation is charged explicitly, with $.94^{120}<.000597$. The minimum rounded coefficient is $.01300233$. All cash chord, corner selection and CDF comparisons allow equality. Earlier policy and support results retain their own assumptions and margins.

## Corollary for household saving

Each line of cashbound.txt contains $h,j,e$, then 101 integers $a_0,\ldots,a_{100}$ and 101 integers $b_0,\ldots,b_{100}$. At any integer asset $n\le100$ and current type $(j,e)$ on this stock cell,
$$
 s(n)\le (a_n-b_n Z)/10^8.
$$
Indeed evaluate the comparison table lower at the upper cash $x^+=R_j(l)n+e y_j(r)$ with both prices rounded up at scale $10^8$. The true saving at the actual cash is at most true saving at $x^+$ by monotonicity. Subtract the lower policy from upper cash and round the allowance $u(.94)^{120}$ up after rounding the power up at $10^8$. Round $u/6.1$ down. Above the last cash knot add the lower slope $.01$. Convexity of true saving in assets allows interpolation between successive integer assets with the same $Z$. A third optional path argument to run.sh exports gain.dat, the final integer cash and bonus table.
