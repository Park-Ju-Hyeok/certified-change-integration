# Addendum 15: stress tests (synthetic), floating-point size, run time

Code: `code/exp_robust.py`; log: `logs/exp_robust.log`. `cci_fusion3d.fuse(..., rejected=[])` now skips a contradicting fix instead of stopping.

20 flights, 300 s, fixes every 30 s, outliers offset 30..3000 m:
- 30% of fixes lost, or none from 60 to 240 s: no violation.
- 10% faulty: 12 of 15 rejected; flights with a violation 3/20. **An accepted faulty fix breaks the guarantee.**
- 30% lost and 10% faulty: 9 of 9 rejected, no violation (small sample).

Float64 against extended precision in the support sums (one flight): at most 4.75e-11 m. A measurement, not a proof bound.
Membership is tested as n.p <= H; the convex hull is used only for volume and figures.

Run time on the test machine: `cci_exact` 0.01 / 0.20 / 1.85 s for N = 100 / 1000 / 4000; 3-D fusion of 300 s, 0.17 s.
