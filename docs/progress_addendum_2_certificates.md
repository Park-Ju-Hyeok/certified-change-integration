# Addendum 2: Certificates (v0.2 - v0.4)

1. **Slope certificate (n=1).** Exact integral range from two end values; bisection at least halves the total width.
2. **Curvature certificate (n=2).** Closed form from three values. Checked against a linear program (6 values of delta).
3. **Order n.** n-th divided differences are B-spline moments of f^(n); the exact range is a convex dual problem.
   Using all nodes at once couples neighbouring panels.

## Dead ends and limits
- Kinks: the curvature certificate falls back to slopes there and costs more (|x-1/3|: 19 vs 11 evaluations).
- Smooth functions: SciPy quad needs far fewer evaluations.
- Panel-by-panel optimality (v0.3) is not global optimality.
- Intersecting certificates of different orders is not the jointly optimal enclosure.

## Correction
`ucc_general.py` originally returned an interval for data that contradict the certificate.
It now raises an error when it can prove the contradiction. No error does not prove consistency.
