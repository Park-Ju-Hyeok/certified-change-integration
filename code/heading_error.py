"""Error cone of a gyro-propagated attitude.

For rotations, the angle between the estimated and the true attitude is at most
    e0 + integral of |rate error| dt
(triangle inequality on the rotation group). With a rate error of at most  bias + scale*|true rate|:
    e(t) <= e0 + bias*t + scale * (total angle turned).
The inequality is exact; the NUMBERS below are provisional design values from one phone on one day."""
import numpy as np

BIAS_2D = np.radians(0.04)   # rad/s, heading axis, no calibration (observed 0.020 deg/s)
BIAS_3D = np.radians(0.10)   # rad/s, all axes, Android-calibrated (observed about 0.049 deg/s)
SCALE = 0.01                 # NOT MEASURED: the rotation test could not determine the scale factor

def error_cone(t, rate_norm, e0, bias, scale=SCALE, deadband=np.radians(0.5)):
    """t [s], rate_norm = |angular rate| [rad/s]. Rates below the deadband count as noise, not turning.
    `scale` is applied to the measured rate, so choose it slightly larger than the datasheet value."""
    t = np.asarray(t, float); w = np.where(rate_norm > deadband, rate_norm, 0.0)
    turned = np.concatenate([[0], np.cumsum((w[1:] + w[:-1]) / 2 * np.diff(t))])
    return e0 + bias*(t - t[0]) + scale*turned
