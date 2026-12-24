# Addendum 10: Three hand rotations (real data, one phone, one day)

The author confirmed that the first test was 11 turns, counter-clockwise (this updates addendum 8).
Turn counts of the two later recordings (10) are inferred from the data. Script: `code/exp_real_attitude.py`; log: `logs/real_attitude.log`.
Bias is calibrated from the rest before the motion only. Raw data are not included.

| recording | main axis | integrated | scale if re-alignment was exact | end error total / tilt | cone (r=0.10 deg/s, s=1%) |
|---|---|---|---|---|---|
| horizontal 1 | z | +3954 deg | -0.15% | 6.4 / 2.7 deg | 42 deg |
| horizontal 2 | z | -3592 deg | -0.24% | 8.4 / 0.5 deg | 38 deg |
| vertical | x | +3590 deg | -0.29% | 7.3 / 4.3 deg | 47 deg |

- Tilt is checked against gravity (same resting pose), so it does not depend on hand alignment. Heading does.
- All end errors are inside the cone. Only the end pose is checked, not the attitude during motion.
- The y bias differed between the rest before and after (by about 0.06 deg/s in horizontal 2).
- s=1% is about 3 times the largest scale value above. It stays a design choice; hand alignment was not measured.

## 3-D with the vertical recording (hypothetical flight)
The phone did not translate. A vehicle at 10 m/s with the recorded attitude was assumed, so containment of position is not tested.
After 27.5 s: s=1% gives a cone of 48 deg and an extent of 259 x 164 x 190 m, close to everything reachable at this speed.
s=0.25% gives 15 deg and 117 x 76 x 89 m. During fast rotation the scale term dominates the bound.
