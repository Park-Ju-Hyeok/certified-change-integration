# Addendum 13: orbital gravity and wind / slip (synthetic data, summarised in the paper, Extensions section)

Code: `code/cci_orbit.py`, `code/cci_wind.py`; test: `code/test_orbit_wind.py`; experiments: `code/exp_orbit.py`, `code/exp_wind.py`.

## Orbit (Clohessy-Wiltshire, unpowered, circular reference at 400 km) [N]
Assumed: +-10 m, +-0.02 m/s per axis, disturbance <= 1e-5 m/s2, separation < 3 km (checked). The linearisation
error enters as 4 n^2 rho^2 / r0 [A: second-order gravity-gradient estimate, not independently proved].
- 40 runs of nonlinear point-mass two-body motion, one orbit: 0 violations in 126 directions (every 20 s).
- Same margins with straight-line motion: violated, so orbital dynamics cannot be omitted.
- Volume grows from 1.46e5 m3 (555 s) to 1.07e8 m3 (5554 s); along-track extent about 3.1 km at the end.

## Wind and slip [N]: 20 flights, 300 s; wind <= 10 m/s, slip (angle of attack + sideslip) <= 5 deg
| case | violations | median final volume (m3) |
|---|---|---|
| terms ignored | 1619450 / 7562520 | 3.84e10 |
| wind + slip | 0 | 7.03e11 |
| wind + slip, with position and attitude fixes | 0 | 3.08e8 |

Without wind the fused volume was 1.16e6 m3 (addendum 11). Speed samples must be airspeed.

## Limits
All bounds are assumptions; errors were generated inside them. No aerodynamic force model: wind and slip are bounded, not
predicted. Circular orbit only; J2 and drag only through the disturbance bound. No manoeuvres. No rigorous rounding.
