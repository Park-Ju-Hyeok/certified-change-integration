# Addendum 14: steady-wind learning, thrust, gyro clipping, exact rounding (synthetic data unless stated)

Code: `cci_wind.fuse_wind`, `cci_orbit.tube(burns=...)`, `heading_error.saturation_cone`, `cci_exact.py`;
test: `code/test_upgrade.py`; experiment: `code/exp_upgrade.py`; log: `logs/exp_upgrade.log`.

## Wind [N]: steady 4..8 m/s + gust <= 2 m/s, 20 flights, 300 s, position fixes every 30 s
| attitude fixes | worst case 10 m/s (m3) | learned steady wind (m3) | ratio |
|---|---|---|---|
| no | 2.13e9 | 1.32e9 | 1.6 |
| yes | 3.09e8 | 9.41e7 | 3.3 |

No violations. Extra assumptions: constant steady wind, gust bound, exact start position.

## Thrust [N]: two burns in half an orbit, 3% magnitude, 2 deg pointing, 0.5 s timing
0 violations against nonlinear two-body motion; ignoring the burns: violated (84607 of 355320 checks).

## Gyro clipping
Synthetic (true peak <= 2600 deg/s): 0 violations. Real throw, treated as clipped from 1940 deg/s: final cone 152 deg if the true
rate is assumed <= 2500 deg/s, 180 deg (unknown) without that assumption, 2.8 deg after a (hypothetical) 2 deg attitude fix at 20 s.
Clipping does not stop the computation, but accuracy returns only with an external attitude fix.

## Exact rounding
`cci_exact.py` covers the first-order 1-D enclosure only. The 3-D code (trigonometry, LP, convex hull) is NOT rounding-controlled.
