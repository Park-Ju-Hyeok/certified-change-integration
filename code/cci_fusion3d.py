"""3-D fusion: speed log + gyro direction log + intermittent position and attitude fixes.

Position fix: the true position at time tf is within `rh` horizontally and `rv` vertically of (gx, gy, gz).
Attitude fix: at time ta the direction estimate is re-anchored with error at most `ra` [rad]; the direction
samples from ta on must be propagated from that fix. Causal (forward) filter: a fix is used only afterwards.
Combining by the per-direction minimum of support values is sound but not tight. The guarantee holds only if
every stated bound is true. Floating-point rounding is not controlled."""
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection
from heading_error import BIAS_3D, SCALE

def anchored_cone(t, rate_norm, att_fixes=(), e0=0.0, bias=BIAS_3D, scale=SCALE):
    """Error cone per sample; att_fixes = [(ta, ra), ...]. Without fixes it equals error_cone(deadband=0)."""
    t = np.asarray(t, float)
    turned = np.concatenate([[0], np.cumsum((rate_norm[1:] + rate_norm[:-1]) / 2 * np.diff(t))])
    cone = e0 + bias*(t - t[0]) + scale*turned
    for ta, ra in sorted(att_fixes):
        i = np.searchsorted(t, ta - 1e-9)
        if i == len(t): continue
        # the estimate is replaced at the fix, so the new anchor supersedes the old bound
        cone[i:] = ra + bias*(t[i:] - ta) + scale*(turned[i:] - turned[i])
    return cone

def center(dirs, h):
    """Chebyshev centre of {x : dirs x <= h}; ValueError if the set is empty."""
    res = linprog([0, 0, 0, -1], A_ub=np.c_[dirs, np.ones(len(dirs))], b_ub=h,
                  bounds=[(None, None)]*3 + [(0, None)], method="highs")
    if res.status != 0 or res.x[3] <= 1e-9: raise ValueError("fix contradicts the assumed limits")
    return res.x[:3]

def fuse(S, dirs, pos_fixes=(), t0=0.0, vmax=100.0, rejected=None):
    """S: cci_spatial.Spatial. Returns support values H[direction, cell boundary].

    A fix that contradicts the set raises ValueError. If a list is passed as `rejected`, such a fix is instead
    skipped and its cell index appended. Passing this check does not show that a fix is correct."""
    n = len(S.vhi); H = np.zeros((len(dirs), n + 1))
    inc = np.array([S.increments(d) for d in dirs])
    fixes = {}
    for tf, g, rh, rv in pos_fixes:
        k = int(round((tf - t0) / S.dt))
        if not 0 <= k <= n: continue
        slack = vmax*abs(tf - t0 - k*S.dt)          # fix time between two cell boundaries
        h = dirs @ g + (rh + slack)*np.hypot(dirs[:, 0], dirs[:, 1]) + (rv + slack)*np.abs(dirs[:, 2])
        fixes[k] = np.minimum(fixes.get(k, np.inf), h)
    prev = 0
    for k in sorted(set(fixes) | {n}):
        H[:, prev+1:k+1] = H[:, prev:prev+1] + np.cumsum(inc[:, prev:k], axis=1)
        if k in fixes:
            new = np.minimum(H[:, k], fixes[k])
            try: center(dirs, new); H[:, k] = new
            except ValueError:
                if rejected is None: raise
                rejected.append(k)
        prev = k
    return H

def polytope(dirs, h):
    pts = HalfspaceIntersection(np.c_[dirs, -h], center(dirs, h)).intersections
    return ConvexHull(pts)
