# Can a monotone law forecast capital exactly?

This archive contains the 16-page research draft, its LaTeX source, all finite certificates and the verifier. The theorem is conditional on a stationary equilibrium of the economy specified on page 2. The proof also uses analytic arguments in the draft. The verifier covers the finite inequalities. It does not test existence, discover witness distributions, or verify that all exact nonmonotone rules fail.

## Reproduction

Extract the archive. In the extracted ks_monotone directory use Linux, Python 3.10 or later with NumPy, and GCC with C++17, OpenMP, signed 128-bit integers and undefined-behavior sanitizer support. Allow a writable directory, several minutes of CPU time and at least 350 MB of temporary space.

    sh run.sh > rerun.txt
    diff -u verified.txt rerun.txt

The script compiles the two checkers and runs all stages in a temporary subdirectory. Progress goes to standard error. The expected exit code of each command is zero. The last line is "All finite checks passed." No network, optimizer, simulated equilibrium or random seed is required. Tables are supplied as integer witnesses. The method used to search for them is irrelevant to verification and is omitted.

## Audit order

1. Pages 2 and 3. Read common.py with the aggregate function of verify.py. The latter sets the constants used in the polynomial test. Prices enclose fractional powers by comparing integer powers, and all branch decisions in the mathematical tests use integer or rational comparisons.
2. Pages 4 through 6. The files high.py, bands.py, restrict.py, lower.cpp, savings.py and verify.py perform the preliminary capital tests. The witnesses highcoef, coefs.txt and potential.txt use scale 10^6. For high.py the unrounded envelopes, evaluated conservatively at knots, suffice for the comparison argument. The 13 high-floor bands are distinct from the 13 later tests. In the latter group band 0 is the high-minimum hypothesis.
3. Pages 7 through 10. The construction of limiting populations and the discounted budget inequality are analytic. The tests function in proof.py verifies the transition weights, bounds on prices, individual income differences, global ceilings, curvature and endpoint comparisons. The upper-end implications require the later good-regime tests.
4. Pages 11 and 12. Files t325, t310, t297, t287 and t280 contain dimensions, cash knots, then 20 rows of floor values ordered by joint state BU, BE, GU, GE and increasing wage-value level within state. Cash and consumption use scale 10^8. File check.py adds conservative vertex data. File check.cpp uses every vertex for each test. It proposes slopes using a hull and verifies the inequalities separately. The 10^12 scale is used for harmonic bounds, slopes and residuals.
5. Pages 13 and 14. Functions bounds, good and bad in proof.py implement the final drift tests. Vbad contains 81 values per employment state, two right slopes, a common quadratic coefficient and an unused final entry, all at scale 10^7. Page 15 documents the earlier drift checks. Page 16 derives a forecast error implication analytically.

## Arithmetic notes

In restrict.py, scaled output is below 5 times 10^8 and the return product is below 36,000,000 times 500,000,000. Scaled cell consumption is checked below 4 times 10^8 before multiplication by 10^10. The ceiling adjustment leaves the numerator below 4.01 times 10^18. The remaining array sums and products fit signed 64-bit arithmetic. In savings.py a bound on interpolation products is checked before multiplication. The C++ programs use wide products and sanitizer checks. Python fractions and unbounded integers handle the other rational tests. Floating-point rendering of some transcript values does not enter a proof decision.

Independent mathematical and code review is still needed. To typeset the note separately, use pdfLaTeX with Latin Modern and the packages named in the source. Typesetting is unnecessary for verification.
