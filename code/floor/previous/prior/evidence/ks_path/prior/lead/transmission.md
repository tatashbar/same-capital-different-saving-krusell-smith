# Forced rises and reversals

Assume exact continuous forecasts on interval support $[m,M]$ in the stationary log benchmark. A word $w$ denotes successive application of the two forecasts in a specified order. We prove two necessary conditions.

1. Some regime and stocks $x<y$ satisfy
$$
 f_i(y)-f_i(x)>\max(.40,y-x)+.00030. \tag{A}
$$
2. For some $x<y$ and $1\le |w|\le621$, one has $f_w(x)>f_w(y)+.40$. For $M\le43.65$ the gap must exceed .45. For $M>43.65$ a single regime suffices for .40.

The first test allows arbitrarily steep decreases and even rises of .40 over arbitrarily small distances in the excluded class. The second compares distinct stocks and does not measure forecast error.

## 1. Bounds independent of slope

Use $W=.64Y$ and $R$ for gross return. R as a source denotes the earlier reversals paper. For the least bad and greatest good fixed stocks $b,g$, the critical, near-critical and good-stock appendices give
$$
36.23<m\le b<37.397,\qquad 42.2<g<43.25 .
$$
In particular $\beta R_B(b)>1$. R p. 6 at the bad predecessor of $m$ gives $v_i=f_i(m)-m$ bounded above by .0104 and .226 respectively when retaining the bad displacement term. See the loss appendix. All bad fixed points are below 42.2, hence $f_B(x)<x$ at and above 42.2 by continuity and the endpoint sign. Also $f_G(x)<x$ for $x>g$.

## 2. A forced difference in future wages

Suppose $M\le43.65$. Write $H_i(k)$ for discounted future payroll, with recursion at $q=f_i(k)$
$$
 H_i(k)=\sum_j Q_{ij}\frac{W_j(q)+H_j(q)}{R_j(q)} .
$$
R p. 10 gives ceiling 330 and the polynomial comparison in the good-stock appendix gives floors 230 and 232. We claim
$$
 H_i(x)-H_i(g)>13.5\quad\text{for some }x\in S,\ i\in\{B,G\}. \tag{B}
$$
Suppose all such differences are at most 13.5. The new household tests under ceiling 330 imply $H_G(g)<295$. Otherwise the invariant good population would have mean at most 40.327949, below 42.2. Solve its fixed-stock recursion for the other wage value,
$$
 H_B(g)=R_B(g)\left[8H_G(g)-7\frac{H_G(g)+W_G(g)}{R_G(g)}\right]-W_B(g).
$$
Substitute 295 by monotonicity, use upper returns and lower payrolls at the left endpoint of each .01 cell from 42.2 to 43.5, take the larger of the resulting bound and 295 and add 13.5. This gives a ceiling below 310. Repeat with ceiling 310, good threshold 285 and drift upper bound 40.104567, obtaining a ceiling below 300. The brackets are positive at both cutoffs since $R_G>1$ and $W_G<4$. The exact checks are in pricecheck.py.

Under ceiling 300 the V300 certificate bounds the invariant bad mean by 35.608253, contradicting $b>36.23$. See the household appendix for the invariant populations, high-asset argument and drift tests. This proves (B).

## 3. Comparing two trees under the same shocks

Start at $x$ and $g$ with initial regime $i$. Write $X_t,G_t$ for their stocks after $t$ forecasts along the same regimes, $d_t=(X_t-G_t)_+$ and $r=1.0067$. In child regime $j$ put $a_t=1/R_j(G_t)\le1/r$. At the previous node, the difference of contributions from this child is at most
$$
 26(1-a_t)d_t+a_t\,[H_j(X_t)-H_j(G_t)]. \tag{C}
$$
First hold $H_j(X_t)$ fixed in the price comparison. For $X_t\le G_t$ the price term is nonpositive. Otherwise R p. 11 gives $\partial_k[(W_j(k)+h)/R_j(k)]\le26(1-1/R_j(k))$ for $0\le h\le330$. The right side decreases in $k$, so the endpoint $G_t$ supplies the bound. The remaining difference is multiplied by $a_t$. No forecast derivative appears.

Set $P_0=1$, $P_t=\prod_{s=1}^t a_s$. Take conditional expectations of (C) and substitute at every child. The remaining wage difference at depth $T$ is at most 100. Hence
$$
 H_i(x)-H_i(g)\le26\,\mathbb E_i\sum_{t=1}^T(P_{t-1}-P_t)d_t+100r^{-T}. \tag{D}
$$
The nonnegative weights sum to $1-P_T$ and $P_T\le r^{-T}$.

## 4. A forced reversal

When $M>g$, choose a stock $z$ and regime $j$ with $f_j(z)=M$. Necessarily $z<g$ by Section 1 and $f_j(g)\le g$. If $M>43.65$ this proves the one-step reversal.

For $M\le43.65$, if $d_t\le.45$ on every word through depth 620 from the pair in (B), (D) gives at most $26(.45)+100r^{-620}<13.5$, impossible. Thus some word through depth 620 has $X_t-G_t>.45$. If $x<g$ we are done, and $x=g$ is impossible. For $x>g$, on $[z,g]$ the function $f_j$ takes first the value $x$ and subsequently $g$, since it starts at $M\ge x>g$ and ends at or below $g$. Prepend that one regime to the word using these two ordered starting stocks. This proves conclusion 2.

## 5. Upward moves cannot all be small

Suppose (A) fails everywhere. Denote $.00030$ by $\eta$. Comparing any stock $x$ with $m$ gives
$$
 f_i(x)\le m+v_i+\max(.40,x-m)+\eta .
$$
If $M>g$, its predecessor $z<g$ satisfies $M\le\max(m+.40,g)+.226+\eta$. Since $g>42.2$, in every case $M-g<.227$ and $M<43.65$.

For $x<y$, any one-step reversal is bounded by .46. Indeed if $x-m\le.40$, the preceding estimate and $f_i(y)\ge p_i(m)$ give at most $.40+\eta+v_i+m-p_i(m)<.46$. If $x-m>.40$ use $f_i(y)\ge p_i(x)$ to get at most $\eta+v_i+x-p_i(x)<.29$. The function $x-p_i(x)$ is convex. Check endpoints of $[36.23,37.398]$ in the first case and $[36.23,43.65]$ in the second.

Compare $x$ and $g$ under any common word. Initially $d_0<.227$. When the first stock is smaller the next positive gap is at most .46. When larger it is at most $\max(.40,d_t)+\eta$ by failure of (A). Thus $d_t\le.46+t\eta$ by induction. The sum of the weights in (D) tends to one and
$$
 \sum_{t=1}^T t(P_{t-1}-P_t)=\sum_{t=0}^{T-1} P_t-TP_T\le r/(r-1).
$$
Sending $T$ to infinity gives $H_i(x)-H_i(g)\le26(.46+\eta r/(r-1))<13.5$, contradicting (B). This proves (A).
