# Why no ordering of the forecasts is needed

Take the assumptions of the endpoint appendix except ordering. In particular, each forecast is increasing, its secant slopes in levels or in logarithms are in $[.961,.966]$, and the realized successor is always within the multiplicative factor $h=1.00004$ outside a null set. Set $r=.966$ and $v=1.0024$. The unconditional stationary capital bounds give $36.23<m$, $42.20<M\le120$.

**Claim.** The small-error hypothesis forces $f_B(m)<f_G(m)$ and $f_B(M)<f_G(M)$. These two endpoint comparisons suffice for every argument in the endpoint appendix. The forecasts may cross elsewhere.

Let regime $i$ attain the maximum forecast at $M$. By taking essential suprema and using the common support, $f_i(M)\ge M/h$. The expansion lower comparison of the endpoint appendix applies to that regime, giving
$$
 f_i(K)/h\ge (M/v)^{1-r}K^r .
$$
Only the upper secant limit $r$ of this one forecast enters that comparison. It applies even when the maximizing regime is recession.

Choose consecutive $a,b$ with $a<M/v\le b$ from the list
$$
 42,43,44,46,49,55,65,85,115,120 .
$$
Such a pair exists since $42v<42.20$ and $M\le120$. If recession attains the maximum at $M$, sufficiently long recession runs satisfy $K\ge a$ thereafter by the lower comparison and iteration in logarithms. If expansion attains both maximum at $M$ and minimum at $m$, then $f_G(m)\le hm$ follows by taking essential infima. The same lower comparison evaluated at $m$ gives $m\ge M/v$, so again recession runs stay above $a$. In both cases the stock stays in $[a,bv]$ from some date on a continued recession. These two cases cover all failures of the strict endpoint comparisons, including ties.

To exclude both possibilities, the verifier free.py uses ordinary capital floors only, with neither forecast assumed ordered. Use 1,050 cash updates as in the endpoint appendix, downward rounding of $\max(36.23,p_i(k))$ on the stock grid in grid(), and no special indices. For cash at any current stock in $[a,bv]$, combine the upper return at $a$ with the upper employed income at $bv$. Use the recession consumption lower curve for the stock floor $a$. The actual recession saving functions are increasing and convex, with slopes through assets bounded above by $.99R_B(a)<1$. Thus we may again take chords at the verified saving upper bounds every $1/8$ through 200, followed by a line of slope one.

For the continuation in recession the conditional employment matrix has joblessness column $(3/5,2/45)$. The quadratic potentials of the endpoint appendix have coefficients $B,l_0,l_1,w$ in millionths on successive rows of freecoef. The check adds $B/256$ to the knot bounds and verifies a strictly negative drift slope after 200. All nine drift upper bounds in checked.txt are at most $30.221506$. The same clipping and averaging proof as in the endpoint appendix therefore bounds the limiting upper time average of mean assets by $30.221506$, whereas every date from the start under consideration has mean at least $42$. This contradiction proves the claim.

Run **sh run.sh** to verify the nine quadratic certificates with exact arithmetic. Floating point was used to find candidate coefficients only.
