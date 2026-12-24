# Addendum 4: Fusing position fixes with the speed log (summarised in the paper, Extensions section)

Model: 0 <= v <= V, -B <= dv/dt <= A, speed readings within e, position fixes (distance along the path) within r.

## Statement [A] (not independently checked)
For node speeds v_i, v_{i+1} on a segment of length d, the attainable displacements form the interval [l, h], where
h = integral of min(V, v_i + A s, v_{i+1} + B (d - s)) and l = integral of max(0, v_i - B s, v_{i+1} - A (d - s)).
(The two extreme curves are admissible, and convex combinations fill the gap.)
Segments join only through the node speeds, so the exact range of any node position is the finite convex program
with variables v_i, s_i and constraints  l <= s_{i+1} - s_i <= h.  h is concave and l is convex.
It is solved by cutting planes; every LP is a relaxation, so it bounds from outside (up to solver and rounding tolerance).

## Results [N], synthetic data
- Agreement with a fine-grid LP: within 0.0001 m on 20 short random cases.
- 1 s speed log, position half-width in mid-gap: 440 m without fixes, 42 m with a fix every 60 s, 17 m every 20 s (r = 5 m).
- With a dense speed log the O(n) forward-backward method gave the same numbers as the exact program (about 10 ms for 600 nodes vs about 2 s per queried node).
- With a 60 s speed dropout the exact program was tighter (441 m vs 503 m).
- A faulty fix was flagged in 0/100 trips at 20 m and 50 m offset, 100/100 at 100 m and 200 m.

## Limits
- One dimension along a known path. No attitude, 2-D/3-D geometry or dynamics dv/dt = f(v, u).
- Real GNSS errors (multipath, outliers) have no hard bound; r is an assumption.
- A position fix that is not flagged is not thereby verified.
- Set-membership estimation and interval constraint propagation are established fields; no literature comparison was made.
