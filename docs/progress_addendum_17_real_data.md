# Addendum 17: first position checks on real recordings (one phone, one day, one recording each)

Code: `code/exp_sensor_logger.py`, `code/exp_real.py`; log: `logs/exp_real.log`. Raw data and route plots are not included.
Preset limits from addendum 16 were used unchanged. Reference: held-out GPS points (not ground truth, neighbours of used fixes).

| recording | length | held-out points inside (q=1, default spacing) | area ratio without gyro / with gyro (q=0 and q=1, 5-30 s) |
|---|---|---|---|
| bus | 305 s | 99.6% strict, 100% allowing their own error | 2.3 to 9.6 |
| walk, stairs and ramp | 282 s | 100% | 1.6 to 1.9 |

Injected faults on the real fixes (30..1000 m, 20 draws; "failed" = less than 99% of held-out points inside):
10% faulty: q=0 failed 9 (bus), 7 (walk); q=1 failed 2, 0. 30% faulty: q=0 19, 15; q=1 2, 0.

Elevator (82 s, down twice and up once): accelerometer alone over the whole recording gives about +-131 m, useless.
With stop times taken from the barometer, each ride is bounded to about +-4 m (13-22 s) or +-9 m, and contains the barometer
change. The barometer sets the stop times and is also the reference, so this is not an independent check.

## Limits
One recording of each kind. Containment of 100% says nothing about tightness; the area ratios do. Walking areas remain large
(about 4000 m2 at 5 s, q=1) because the pocket slip limit is 45 deg and the speed limit 4 m/s.
