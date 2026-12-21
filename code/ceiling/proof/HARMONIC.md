# The loss across aggregate regimes

Fix a pre-shock history and condition on its previous regime $i$. Write $q_j=Q_{ij}$ for probabilities in this note. Use the same $H_j,\rho_j$, job-loss floor $\ell_{ij}$, extra lower bound $E_{ij}(s_j)$, and $X_{ij}=(s_j+E_{ij}(s_j))/\rho_j$ as in the continuation test. Define
$$
 T_j=\frac{H_j-\ell_{ij}}{\rho_j},\quad A_j=T_j-X_{ij},\quad
 m_j=\frac{L_{ij}-\ell_{ij}-E_{ij}(s_j)}{\rho_j}\ge0,\quad
 m=\sum_j q_jm_j ,
$$
where $L_{ij}$ is the actual population average loss from taking the harmonic mean over jobs. Thus $A_j-m_j$ is the population average of job-harmonic consumption divided by $\rho_j$.

Let $C_-$ be the aggregate consumption of the preceding date. For each household the Euler equation takes the harmonic mean first over jobs, then over regimes after dividing by the corresponding discounted return. The latter mean is concave in its two nonnegative arguments. For instance the arithmetic minus harmonic gap is a positive multiple of a squared linear form divided by a positive linear form, which is convex. Integrating over households and using concavity yields
$$
 X^*:=\sum_jq_j T_j-C_-
 \ge \bar X+m+
 \frac{q_Bq_G\big((A_B-m_B)-(A_G-m_G)\big)^2}
      {q_G(A_B-m_B)+q_B(A_G-m_G)}.
$$
The harmonic mean has its continuous boundary interpretation. When both arguments are zero the gap is zero. At the current date, in realized branch $j$, the next $X^*$ equals $D_j$ by definition. This use of the preceding consumption requires only one preceding date and is valid under stationarity.

The integer check in `harmonic.py` gives $.015<T_G-T_B<.017$ and $T_j<3.4$ for $36.22\le k\le50.30$. At each $k=n/500$ it brackets production by integer 25th powers and evaluates the two comparisons by rational arithmetic. On each intervening interval $T_j$ increases since $H_j$ increases and $\rho_j$ decreases. Taking opposite endpoints for the difference gives the quoted uniform bounds.

All loss-plane intercepts are nonpositive and the continuation lower envelope is zero at zero saving with slopes at most 5. Hence $E_{ij}(0)=0$ and its slope is bounded above by $.160+6(.006)$. The return bounds imply $.996s_j\le X_{ij}\le1.21s_j$. On any saving rectangle $[b_-,b_+]\times[g_-,g_+]$ set
$$
 d=\min\{.035,\max(0,.015+.996b_--1.21g_+,-.017+.996g_--1.21b_+)\}.
$$
Then $d\le|A_B-A_G|$. The denominator in the gap is at most $3.4$, $q_Bq_G=7/64$ and $|m_B-m_G|\le 8m$. Consequently
$$
 X^*-\bar X\ge m+.032(d-8m)_+^2
 \ge .032 d^2+(1-.512 d)m\ge .032 d^2+.982m .
$$
The middle inequality follows by the supporting line at zero. Every comparison holds throughout the stock range, including when savings at an interior stock are used at both adjacent artificial endpoints.

At fixed savings and job loss the truncated shift on page 6 of KS_Population is independent of stock. On a saving rectangle replace the pointwise separation by the lower bound above. The increasing concave gain in Lemma 5 of the paper then handles all nonnegative residual job losses, including those above the truncation point.
