# Addendum 12: three free-motion phone recordings (summarised in the paper, Extensions section)

Code: `code/exp_motion.py` (needs the anonymised data folder, not part of this repository); log: `logs/exp_motion.log`.

| recording | peak rate (deg/s) | tilt error (deg) | cone, 1% scale (deg) |
|---|---|---|---|
| throw | 1958 | 2.50 | 33.4 |
| walk, four 90-degree turns | 156 | 0.91 | 9.5 |
| shake back and forth | 855 | 2.73 | 16.1 |

## Reading
- Tilt error stayed inside the cone. Only tilt was checked (against gravity at rest), not heading.
- Throw: one gyro axis reached 1954 deg/s, close to a 2000 deg/s range (range assumed, not read from the device).
- Integrating acceleration left 2.5 to 2.7 m/s at rest, where the true value is 0: acceleration alone is not a usable speed log.
- Walk: heading-only path closes to 10.0% of path length, ASSUMING constant speed. Not a position accuracy.
- Throw and shake are outside the motion model of the position enclosure (direction of motion does not follow attitude).
