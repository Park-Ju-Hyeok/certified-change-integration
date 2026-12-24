# Addendum 8: Rotation test and provisional 2-D heading model

## Rotation recording (same phone, same day; rest, turn, rest). Script: `code/analyze_rotation.py`
- Protocol as reported: 10 clockwise turns (3600 deg). Recorded: 3954.7 deg (10.985 turns), counter-clockwise seen from the screen side.
- The app's orientation yaw also changed by 10.92 turns (3931 deg), 29 deg away from a whole number of turns.
- If it was 11 turns with exact re-alignment, the scale error is -0.13%. If it was 10 turns, it would be +9.9%, which both data streams contradict.
- **Conclusion: the scale factor is not determined by this recording.** Turn count and end alignment were not verified.
- Peak rate 439 deg/s (7.7 rad/s), far above the 0.5 rad/s yaw limit used in the vehicle scenarios. A hand-held device needs a larger limit.

## Heading model (`code/heading_error.py`)
e(t) <= e0 + r t + s * (total angle turned). The inequality is rigorous; the values are provisional design choices:
r = 0.04 deg/s (2-D, raw), r = 0.10 deg/s (3-D, Android-calibrated), s = 1% (not measured).
e0 (absolute heading) is unknown from these recordings and must be supplied.

## Status
"2-D model, provisional v1": one device, one day, stationary and hand-rotated only. Not validated in motion.
