# Addendum 11: 3-D fusion of position and attitude fixes (synthetic data, summarised in the paper, Extensions section)

Code: `code/cci_fusion3d.py`; test: `code/test_fusion3d.py`; experiment: `code/exp_fusion3d.py`; log: `logs/exp_fusion3d.log`.

## Method
- Position fix: horizontal radius rh and vertical half-height rv; per-direction minimum of support values [A, not independently checked].
- Attitude fix: the error cone restarts at ra; the direction estimate must be re-anchored at the same time. Forward only.

## Results [N]: 20 flights, 300 s; fixes every 30 s (30..270 s): 5 m / 10 m, 2 deg
| fixes | median final volume (m3) | per-flight reduction, median (min .. max) |
|---|---|---|
| none | 3.85e10 | 1 |
| position | 3.67e8 | 185 (30 .. 1602) |
| attitude | 4.27e8 | 102 (42 .. 168) |
| both | 1.16e6 | 61242 (11297 .. 352456) |

- No containment violation at any 0.1 s sample in the 126 directions.
- A position fix offset by 50 m was rejected in 15/20 flights, by 200 m or more in 20/20. Not rejected does not mean verified.
- The 2-D factor 44 (addendum 6) used other error margins and is not directly comparable.

## Limits
Errors were generated inside the assumed bounds. The fix accuracies, above all the 2 deg attitude reference, are assumptions
and were not measured; an accelerometer and magnetometer do not give this automatically in a manoeuvring vehicle.
The direction of motion is assumed to follow from attitude (no side slip, no wind). No rigorous rounding.
