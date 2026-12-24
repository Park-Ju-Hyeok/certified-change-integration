# Addendum 6: Stress test of the planar method (synthetic data, summarised in the paper, Extensions section)

Injected: one-sided gyro drift (0.01-0.05 deg/s), side slip (1-3 deg in turns), outliers (1% of samples, 1.1-1.5 times the limit),
full braking/throttle with full yaw rate. 10 Hz logs; containment checked every 0.1 s with 32 directions. Script: `code/exp_stress.py`.

## Containment with nominal limits (ev=0.3 m/s, eth=2 deg, yaw=0.5 rad/s)
- One effect at a time, 60 s: slip left the polygon in 3/200 trips; outliers caused 2/200 rejections; drift and extreme manoeuvres 0.
- 300 s: drift left the polygon in 16/40 trips.
- All four together: 199/200 (60 s) and 40/40 (300 s) logs rejected as contradictory. One bad sample under hard braking is enough.

## Margins
- Empirical (these trips only, ev=0.45, yaw=0.65): eth=3 deg gave 200/200 at 60 s; 300 s needed 4 deg for 40/40.
- Covering every injected error by construction: ev=0.45, yaw=0.75, eth = 6 deg + 0.05 deg/s * t. 100% as expected,
  but with the time-growing bound about 4.5 times (60 s) and 8 times (300 s) the area of the empirical choice.
- A time-growing drift bound gives a smaller final area than a fixed worst bound (35,483 vs 49,373 m2 at 60 s; 2.40 vs 5.47 km2 at 300 s).

## Position fixes every 30 s (r = 5 m), 300 s
- Covering margins: 40/40 inside; median final area 54,249 m2 instead of 2.40 km2.
- eth=3 deg, which looked nearly fine without fixes (38/40), was rejected in 27/40 trips with fixes, and only 5 of the other 13 stayed inside.
  Containment without contradiction does not show that the assumptions hold.

## Failed approach
Widening the limits only around contradictions, until the data become consistent, gives an answer for every log
but the truth stayed inside throughout in only 42/200 (60 s) and 5/40 (300 s) trips. Barely consistent data give the
narrowest set, not a safe one. Do not use `tolerant_margins`.

## Limits
100% in a simulation is not a guarantee. The guarantee holds only if the stated error bounds are true.
Drift rate, slip and outlier sizes were chosen by us. The position-fix update takes a per-direction minimum,
which is sound but not tight, and its empty-set check catches only some contradictions.
