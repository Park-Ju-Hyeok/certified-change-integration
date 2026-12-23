# Addendum 7: One stationary smartphone gyroscope recording (real data)

Device: Android smartphone, about 5 min flat on a desk, 16 ms sample interval, one session.
First and last 10 s removed. Script: `code/analyze_gyro.py`. Raw data are not included in the repository.

| axis | raw drift (deg/h) | after Android calibration | residual after own 60 s bias calibration (max error over 238 s) |
|---|---|---|---|
| x | +526 | +78 | 0.30 deg |
| y | -645 | -141 | 1.40 deg |
| z (vertical) | +72 | +72 | 0.57 deg |

- z is the heading axis here (roll and pitch below 1 deg). Raw drift 0.020 deg/s, 6.0 deg in 297 s; 60 s means 0.0182 to 0.0207 deg/s.
- Noise per sample: std 0.04 deg/s, max deviation from mean 0.19 deg/s (z). x, y: std 0.06, max 0.27.
- One spike of 0.91 deg/s at the last moment (inside the removed 10 s).
- Values are quantised in steps of about 0.07 deg/s, larger than the noise std.
- The app's orientation yaw stayed within 0.03 deg, so it is filtered or stabilised. It is not evidence of raw gyro accuracy.

## Meaning
These are observed values, not upper bounds: finite data cannot bound future error (paper, Proposition 1).
The z drift lies inside the 0.01-0.05 deg/s range assumed in the stress test.
Not measured: scale-factor error, behaviour in motion or vibration, temperature effects, change of bias between sessions, absolute heading error.

## Working values (design choices, not derived bounds)
Gyro-propagated heading: e(t) <= e0 + r t, with r = 0.04 deg/s without bias calibration, r = 0.01 deg/s right after a 60 s stationary calibration.
e0 (initial and magnetometer heading error) is not covered by this recording.
