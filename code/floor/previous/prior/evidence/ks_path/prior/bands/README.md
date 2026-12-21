# A1, A4, A5 and A6

PROOF.md gives the direct argument, the optional feedback steps and the numerical recipes. LIMIT.md defines a continuum limit and derives bounds on it. The file comparison summarizes the six radius calculations. The exact class tables and outputs are in base (no feedback), main (published bands) and fine (refined grid).

Use **python3 forecast.py 39 B broad-cap fine** for the midpoint lookup. The class arguments are all, cap, broad, broad-cap, strong and strong-cap. The final argument may be base, main or fine and defaults to main. Capital must be between 36 and 45. State B is bad and G is good.

Run **sh run.sh** on Linux with Python 3.10+, NumPy, GCC with C++17, OpenMP and 128-bit integers. Allow several minutes and 2 GB free working memory and disk. The script compiles in a temporary folder, reruns all three data sets and the opposing continuum certificates, and compares them to supplied results. It requires no network. Some progress lines go to standard error. The files log and summary hold aggregate and household iteration counts, exact point results and maximal cell widths. In certificate the lines beginning with a round number give lower bounds on ideal worst radius in units of 1e-8 as a fraction of capital. The last number in each comparison row is an upper bound on the total potential improvement, including optimizing the employment offset.

A numerical fit suggested the two degree-five polynomials. Their signs and all reported certificates use integer arithmetic, fractions and directed bounds. No fitted value or floating-point simulation enters a proof decision. All six original unrounded CSV rows at every stock and regime were matched. The result remains a computer-assisted calculation with analytical arguments for a continuum of states.
