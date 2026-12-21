# A multiplicative variant of the rise test

Use transmission.md through (D). For any rational $s\ge0$ and $1\le L<r=1.0067$, suppose
$$
 f_i(y)-f_i(x)\le L\max(s,y-x)\qquad(x<y).
$$
No bound is imposed on downward moves. The following argument uses $s\le.40$. A predecessor of $M>g$ lies below $g$, so comparison with $m$ gives
$$
 M-g\le.226+(L-1)(43.25-36.23)<.274.
$$
Here $g-m>.40$. In particular $M<43.65$ and (B) holds. For $x<y$, an immediate reversal has size at most
$$
 J=\max\{Ls+.06,\ .29+(L-1)(43.65-36.23)\}.
$$
Indeed when $x-m\le s$ compare $f_i(x)\le m+v_i+Ls$ with $f_i(y)\ge p_i(m)$. Otherwise compare $f_i(x)\le x+v_i+(L-1)(x-m)$ with $f_i(y)\ge p_i(x)$. These use the price tests in transmission.md.

Compare the two paths starting at $x$ and $g$ as in (D). The initial separation $d_0<.274$ satisfies $Ld_0\le J$. Thus $d_1\le J$, and by induction $d_t\le JL^{t-1}$ for $t\ge1$. By summing by parts,
$$
 \sum_{t=1}^T (P_{t-1}-P_t)L^{t-1}
 =1+(L-1)\sum_{t=1}^{T-1}P_t L^{t-1}-P_T L^{T-1}
 \le1+\frac{L-1}{r-L}=\frac{r-1}{r-L}.
$$
Sending $T$ to infinity in (D) contradicts (B) whenever
$$26J(r-1)\le13.5(r-L).$$
In particular this excludes the four pairs below by substitution. The last column rounds up the resulting wage difference bound.

| $s$ | $L$ | Wage difference ceiling |
|---:|---:|---:|
| .40 | 1.0007 | 13.364 |
| .35 | 1.0013 | 13.241 |
| .30 | 1.0020 | 13.366 |
| .24 | 1.00265 | 13.320 |
