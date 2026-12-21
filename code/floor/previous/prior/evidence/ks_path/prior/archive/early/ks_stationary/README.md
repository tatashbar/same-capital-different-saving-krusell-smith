# Stationary limits on Krusell–Smith forecasts

The included research note states the theorem, assumptions, analytical steps and limitations. The program verifies the finite inequalities used in that argument. It does not verify the reasoning by a proof assistant, solve for an equilibrium, or use random draws.

## Replicate

Use a Linux machine with Python 3.10 or newer, NumPy, and a recent GCC g++ with OpenMP, 128-bit integers and the undefined behavior sanitizer. Use a writable directory and allow 500 MB of temporary disk space and several minutes. From the extracted directory run

    sh run.sh > my-results.txt
    diff -u verified.txt my-results.txt

Progress counts go to standard error. The last output line should read “All drift checks passed.” The script uses an isolated temporary subdirectory and deletes it on exit. No network access or external datasets are needed. Floating point values in the transcript are for display.

## Audit guide

- common.py implements rational polynomial checks and enclosures of output and prices via integer 25th powers. verify.py sets b and u for the stationary calculation before calling poly. The joint order is BU, BE, GU, GE. The integer transition matrix in lower.cpp is P times 11520.
- pv.py constructs and checks five tables for future labor income, including the separate example first. Income and table entries are in millionths. Returns are in hundred-millionths. Integer guards bound the pre-division products below 5.1 times 10^16 and matrix dot products below 6 times 10^12. The final inequality, monotonicity and sign checks are what justify the result. The iterations only search for a certificate.
- bands.py lists each case as lower capital floor, upper endpoint floor, upper endpoint cap, spacing and update count. It tests the geometric floors by raising both sides to the thousandth power. lower.cpp computes consumption floors. It starts with a single origin and a final ray of slope 0.01. The reciprocal terms are rounded up on a scale of 10^11. The harmonic mean and next cash inputs are rounded down. Prices, cash and consumption have scale 10^8.
- savings.py rounds cash up and consumption down at each asset knot. It checks the largest interpolation product before using signed 64-bit arithmetic. In the bad case it takes the maximum across all current capital cells. For good runs only the last cell is needed.
- verify.py checks the aggregate bounds and all potential inequalities, including unbounded asset tails, using fractions. In potential.txt the first 1601 rows are pairs of values on the 1/8 mesh and the last row contains the two right slopes at 200. In coefs.txt each row contains a band number, common quadratic coefficient, two linear coefficients and the offset for employment. Except for band numbers these inputs are integers divided by one million. The test checks the coefficients directly. No optimizer is required. Bad-run candidates were found by iterating expected accumulated assets with a normalization and quadratic tails. Good-run candidates came from linear programming on mesh inequalities with a tail slope constraint.
- verified.txt records the successful run. In the income rows, “gap” is 99 times the lower bound on employed bad-regime income at the indicated minimum, less the certified future income bound at the first grid point. All drift figures are rounded upward to four decimals.

The PDF is included for convenience. Its source uses pdfLaTeX and Latin Modern fonts.
