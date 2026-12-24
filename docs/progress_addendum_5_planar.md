# Addendum 5: Planar dead reckoning (summarised in the paper, Extensions section)

Model: speed reading within 0.3 m/s, heading reading within 2 degrees, limits on acceleration and yaw rate (0.5 rad/s).
Heading is assumed to equal the direction of motion (no side slip). Speed and yaw limits are treated as independent.

## Method
For each direction phi, the largest reachable value of x cos(phi) + y sin(phi) is bounded from above cell by cell.
Intersecting these half-planes gives a polygon containing the position. Admissible sample trajectories give an inner hull.

## Results [N], synthetic data, 10 Hz logs
- No containment violation in 2400 support checks (tolerance 0.05 m).
- 60 s: per-axis box / 32-gon area = 1.01 (straight along an axis), 2.14 (straight at 45 deg), 1.31 (winding).
- A box aligned with the travel direction: 1.01 (straight), 1.26 (winding) times the polygon area.
- Polygon / inner hull = 1.04 to 1.08, so little is left to gain in these cases.
- Cell width 0.01 s inflated the area by about 12% in one case; 0.002 s is now the default.

## Interpretation
The per-axis box costs up to about a factor 2 here, and most of that is recovered by rotating the box.
This does not support adding zonotope machinery for this problem. It says nothing about problems with coupled dynamics.

## Limits
No rigorous rounding. No position fixes in 2-D. Side slip, gyro drift and magnetic disturbance are not modelled.
The polygon encloses the convex hull of the reachable set, which itself need not be convex.
