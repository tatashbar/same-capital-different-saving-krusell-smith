# Independent policy-surface checks for ceilings 320 and 328

Run from this directory with Python 3.10+, g++ and sanitizer support. The paths below assume the two stock tests and the three ceiling-328 tests are included at the top level.

```
sh run.sh ../low320 low 320
sh run.sh ../upper320 high 320
sh run.sh ../cap328/low low 328
sh run.sh ../cap328/middle middle 328
sh run.sh ../cap328/high high 328
```

This adapts the earlier independent verifier from the stationary audit to the new wage levels, stock ranges and cash knots. As before, the program searches for feasible intervals of the two slopes and verifies the selected slopes against all relevant vertices. It does not use the original program's convex hull. Only the lowest-stock test at 328 omits vertices. There it uses the necessary condition in the companion low-stock proof, applied without the additional .01 buffer. The audited residual thresholds use the reported first-checker margins as targets. The numbers in each output line use units of 10 to power −13, in order BU, BE, GU, GE. These checks address only the initial household surfaces. They do not cover the subsequent fixed-stock iteration or the potential inequalities. The primary checks and proofs apply to those steps.
