# When capital forecasts reverse order

The 23-page PDF and its LaTeX source give a conditional proof for the infinite-horizon model specified on page 2. The result rules out exact forecasts with a common Lipschitz bound strictly below one, without requiring that either rule be increasing. The boundary result for Lipschitz bound one requires fixed points of both rules in the stationary capital support. It imposes further necessary conditions and does not exclude all rules in that class.

The document does not prove existence of a stationary equilibrium or give two stationary observations with equal capital and unequal next capital. A rule that expands some distances is outside this argument. Independent mathematical and code review is needed.

## Run the checks

Extract the archive. In its ks_reversals directory use Linux, Python 3.10 or newer, NumPy, and GCC with C++17, OpenMP, signed 128-bit integers and the undefined behavior sanitizer. Allow several minutes of CPU time and at least 350 MB of writable scratch space.

    sh run.sh > rerun.txt
    diff -u verified.txt rerun.txt

Both commands should exit with zero status. Progress goes to standard error. The last line of standard output is “All finite checks passed.” The script builds the verifiers in a temporary directory, copies the integer witnesses there and removes the temporary directory on exit. No network, optimizer, equilibrium simulation or random seed is required. Numerical search for witnesses is separate from verification and is omitted. The analytic parts of the proof require human review.

## Audit guide

1. Pages 2 through 4 and 23. Read common.py together with the aggregate function in verify.py. This function sets the coefficients for the global polynomial. The routine lower.cpp implements the finite consumption lower bounds at capital floors.
2. Pages 5 through 8. The file free.py reads freecoef and tests 13 candidate bands for a high bad fixed point using only the universal successor floors. File extra.py checks the overshoot bounds. Files bands.py, savings.py and verify.py use coefs.txt for the 12 good-regime bands. For band 0, restrict.py sharpens the floors on the hypothesis of a high minimum. The drift function from potential.txt then supplies the robust test at the critical stock. The two tail offsets and strictly negative slope tests matter for pages 17 through 20.
3. Pages 9 through 12. The fixed-point population arguments and the crossing argument are analytic. The tests function in proof.py and the checks in extra.py verify the price bounds, employment transitions, wage differences, derivative bounds, lower limits, curvature allowance and four global wage ceilings.
4. Pages 13 and 14. Files t330, t310, t300, t290 and t285 list the dimensions, 520 cash knots, then 24 rows ordered by joint state BU, BE, GU, GE and increasing wage-value level within each state. Both cash and consumption use scale 10^8. The file check.py supplies directed price and recursion bounds to check.cpp. The 288 vertices per test include eight stock values and six levels per successor regime. A hull suggests a slope. Every vertex is then tested separately. Harmonic outputs, slopes and residuals use scale 10^12.
5. Pages 15 and 16. The good and bad functions in proof.py verify the final drift inequalities. File Vbad has 81 potential values per employment state, two slopes, the quadratic coefficient and an unused entry, all in units of 10^-7. The five wage-value tables apply in the below-critical branch only.
6. Pages 17 through 22. The proof uses the critical-stock test from page 8 and analytic arguments about first moments, products of returns, two-cycles and one-dimensional maps. No horizon or population cutoff is imposed.

## Arithmetic

In restrict.py scaled output is below 5 times 10^8. The return product is below 36,000,000 times 500,000,000. Scaled consumption is checked below 4 times 10^8 before multiplication by 10^10. Including the ceiling adjustment leaves the numerator below 4.01 times 10^18. The other sums and products fit signed 64-bit arithmetic. File savings.py bounds interpolation products before multiplication. The C++ programs use wide products and sanitizer checks. Python fractions and arbitrary-precision integers handle the remaining rational tests. Display rounding in the transcript does not control acceptance.

The PDF can be typeset separately using pdfLaTeX, Latin Modern and the packages in its source. The mathematical verifier does not require LaTeX.
