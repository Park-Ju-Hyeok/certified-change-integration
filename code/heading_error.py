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

def saturation_cone(t, W, full_scale, true_max=None, att_fixes=(), e0=0.0, bias=BIAS_3D, scale=SCALE, margin=0.97):
    """Cone when gyro axes may clip at +-full_scale [rad/s]. W: (N, 3) measured rates.

    An interval is suspect if an axis reads >= margin*full_scale at either end. ASSUMED there: the true rate has
    the sign of the reading, |true| <= true_max, and is at least the smaller of the two readings; so the missing
    part is at most true_max - that reading. With true_max=None, or a sign change inside the interval, the
    missing part is taken as unbounded or true_max + the larger reading. The cone is then pi until the next
    attitude fix (ta, ra) if unbounded. Returns (cone, samples at the limit)."""
    t = np.asarray(t, float); W = np.asarray(W, float)
    hit = np.abs(W) >= margin*full_scale
    near = hit[1:] | hit[:-1]                                    # per interval and axis
    if true_max is None: extra = np.where(near.any(axis=1), np.inf, 0.0)
    else:
        lo = np.minimum(np.abs(W[1:]), np.abs(W[:-1])); hi = np.maximum(np.abs(W[1:]), np.abs(W[:-1]))
        miss = np.where(W[1:]*W[:-1] > 0, np.maximum(true_max - lo, 0), true_max + hi)
        extra = np.linalg.norm(np.where(near, miss, 0.0), axis=1)
    rate = np.linalg.norm(W, axis=1)
    step = (bias + scale*(rate[1:] + rate[:-1])/2 + extra)*np.diff(t)
    fixes = {int(np.searchsorted(t, ta - 1e-9)): ra for ta, ra in att_fixes}
    cone = np.empty(len(t)); c = e0
    for i in range(len(t)):
        if i: c = min(np.pi, c + step[i-1])
        if i in fixes: c = fixes[i]
        cone[i] = c
    return cone, hit.any(axis=1)
