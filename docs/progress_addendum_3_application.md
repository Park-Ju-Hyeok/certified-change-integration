# Addendum 3: Application, distance from a speed log (v0.5)

Assumptions: 0 <= v <= V, braking <= B, acceleration <= A, reading error <= e. The exact distance range is computed in linear time.

## Findings (synthetic data only)
- The range is valid under the assumptions but wide (+-800 m on about 10.4 km at 1 s sampling).
- The worst-case reading error alone gives +-180 m over 600 s, which denser sampling cannot remove.
- The trapezoidal rule is as good or better as a point estimate.
- Possible uses: worst-case decisions and detection of logs that contradict the assumptions.

## Not done
No real driving data. No justification of A, B, e for a particular vehicle or sensor. No position (GPS) constraints.
