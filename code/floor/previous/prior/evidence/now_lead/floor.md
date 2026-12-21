# A lower bound with weights carried from one quarter to the next

Use the model of mid_lead/lead.md. The fixed rule has log rest points $z_i=\log(36.61),\log(42.46)$ in recession and expansion order, $f_i(x)=x+d_i(z_i-x)$ with $d=(.035,.037)$. Let $X=\log K$, $e=10^6(X'-f_i(X))$ in ppm and $R=\|e\|_2$. We prove **$R>3.480$ ppm** in the stationary population and the corresponding sample liminf bound.

## An employment comparison that can cross a shock

Use the direct and depth-one loss matrices $L^0,L^1$ from now_groups/groups.md with tilts .0055 in recession and .0075 in expansion. The depth-one argument subtracts the two Euler equations at equal assets. It integrates the shortfall against unemployed assets, controls the employed comparison at those same assets using previous job histories and keeps separate job-specific means. We can dispense with the tiny median correction in mid_lead.

Use $r_i(x)$, $a_i(x)$ and $w_i(x)$ as in mid_lead sections 2–3 with the above tilts and $L^1$ throughout. For nonnegative adapted weights $\lambda,\lambda'$ in $[0,120]$ pay the following charge in weighted ppm
$$
 J_{ij}=10^6(.029)(L^1_{ij}-L^0_{ij})(\lambda-\lambda'/c_{ij})_+,\qquad
 c=10^{-3}\begin{pmatrix}79&18\\157&27\end{pmatrix}.
$$
This is section 3 of now_groups with $t_{ij}^2/(K'\rho_j)\le1.016/(36.23\cdot.992)<.029$. The clipping is essential to using the stronger matrix.

## A test that remembers the previous weight

At auxiliary state $s=(i,k,h)$ use $0\le k\le360$, $0\le h\le240$. The table dynamic.txt is ordered by those three indices with the last index moving fastest. The columns, divided by 2, $10^{10}$ and $10^6$, give $\lambda,\eta,V$. Let $Y=z_0+(z_1-z_0)k/360$. Move to the actual next regime, take $h'=2\lambda$, and round the following value to its neighbors with probabilities preserving its mean, using an independent coin:
$$
 k^*=(1-d_i)k+360i d_i.
$$
Thus the current test weight can respond to the previous weight rather than only to a run length. The true economy never undergoes rounding. Let $P$ average the four possible auxiliary successors, $u=10^6(Y'-f_i(Y))$, $b=10^6(X-Y)$. We have $b'=(1-d_i)b+e-u$.

Let brackets denote time averages along a convergent subsequence, refining it to make all bounded moments used below converge. Replace conditional expectations by realizations by the bounded martingale difference law. This is valid because the economy ignores the coins. Bounded endpoint terms vanish. The same calculations work in averaged expectations. Put $R^2=\langle e^2\rangle$, $D^2=\langle b^2\rangle$. Centered rounding noise gives
$$
 D^2\le(.965D+R)^2+(149000/720)^2.
$$
Since $.965^2+.26^2<1$, this implies $D\le R/.035+149000/(720\cdot.26)$, by substituting the right side into the quadratic. Hence $D<900$ if $R\le3.48$.

## A single inequality on each row

Define
$$
 \begin{aligned}
 E(s)&=\eta(s)-(1-d_i)P\eta(s)-\lambda(s)r_i'(Y),\\
 B(s,s')&=a_j(Y')\lambda(s')-t_{ij}^2w_j(Y')\lambda(s)-P\eta(s').
 \end{aligned}
$$
The notation $P\eta(s')$ refers to the next conditional mean evaluated at the destination. Taking the average change in $\eta b$ shows
$$
 \langle\lambda r_i'(Y)b\rangle=\langle (P\eta)e-\eta'u-E b\rangle .
$$
The two tangent inequalities in mid_lead follow here from convexity of $r_i$ and concavity of $A_i^*$ in the actual next log stock. Use the charge above and shift the current error forward by one date in the average. If $B_X$ is $B$ evaluated with $a_j,w_j$ at actual $X'$,
$$
 \left\langle10^6\lambda r_i(Y)-J_{ij}-\eta'u\right\rangle
 \le\langle B_X e'+E b\rangle .
$$

The price checks give $|a_j'|\le.02$, $|w_j'|\le.03$. Consequently $|B_X-B|\le6.0576\cdot10^{-6}|b'|$. The row verifiers bound $\|E\|_\infty\le10^{-10}$ and check
$$
 10^6\lambda r_i(Y)+PV(s)-V(s)
 -\mathbb E_s[J_{ij}+\eta'u+B^2/2]\ge G=6.078259.
$$
The conditional expectation averages over the regime and both possible roundings. The inequality $B e'\le(B^2+(e')^2)/2$ and Cauchy now give
$$
 G\le R^2/2+6.0576\cdot10^{-6}D R+10^{-10}D.
$$
At $R=3.480$ and $D=900$ the right side is too small by more than .004. The bound holds for every subsequential limit. Fatou's lemma under stationarity gives the population conclusion.

## Checking the loss from the final comparison

The checkers bound an expression that still discards the square $(e'-B)^2/2$ and several household and tangent slacks. With the displayed $G$ alone, even zero rounding and coefficient penalties give $\sqrt{2G}$ between 3.486 and 3.487 ppm. More generally, if the row lower estimate plus the recovered average nonnegative slacks is $G+W$, replace $G$ by $G+W$ above. At $R\le30$ one has $D<1660$. Thus $W\ge444.23$ would suffice to prove 30 ppm. No such slack has been established. The companion allocation in now_loss shows why one cannot obtain this conclusion from the aggregate restrictions alone.

## Independent implementations

Run python3 check.py and python3 alt.py here. The first program uses core.py and the older directed exponential interval operations, with analytic derivatives. The second uses scaled integers at $10^{19}$, Taylor coefficients through degree two to differentiate the residual automatically, and a separate stock and edge loop. It bounds the exponential at one eighth of each argument by a degree-26 sum with tail at most $2/27!$, then squares three times. It rechecks the log brackets by bisection. Both use the same submitted integer table, including all 174,002 rows. The state count is $2(361)(241)$. Each edge probability is a multiple of $1/8000$. The two tests report slightly different conservative gains due to outward rounding. In core.py the two-dimensional second derivative test uses the lower bound $.975e^{-.36}$ for the positive resource term. The auxiliary table was designed by floating point value iteration. Only the exact checks count.

The lower bound also applies to a relaxation retaining the state interval, regime law and the full regime harmonic upper inequality with the four-date loss matrix used by now_loss. Its four entries dominate the depth-one entries here, so the same weighted inequality holds even without charging $J$. This explains why the example in now_loss puts the optimal floor for those aggregate restrictions in $[3.480,3.879)$ ppm. It does not show a household equilibrium inside that range.

The two preceding comparisons also apply to any admissible initial equilibrium path for the long-run sample bounds by the compactness proof in now_review/existence.md. For continuous predictions the loss is continuous in the stock labels. For the discontinuous capped forecast in clip.md use the direct frequency argument there, retaining the continuous raw error tests and the bound on limiting log mean. Stock increment bounds used at the crossing continue to hold at sample limits by the closed stationary support enclosures, allowing arbitrarily small outward enlargements before taking limits.
