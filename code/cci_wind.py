"""Wind and angle of attack / sideslip on top of cci_spatial.Spatial.

Ground velocity = air velocity + wind, with |wind - mean_wind| <= wmax at every instant (gusts allowed).
Speed samples must be AIRSPEED. The air velocity is within `slip` rad of the body direction estimate
(angle of attack and sideslip together), so the error cone is widened by slip. Turn limits refer to the air velocity."""
import numpy as np
from cci_spatial import Spatial
from cci_fusion3d import center

class WindSpatial(Spatial):
    def __init__(self, t, speed, body_dir, cone, wmax, slip, mean_wind=(0, 0, 0), **kw):
        super().__init__(t, speed, body_dir, np.asarray(cone) + slip, **kw)
        self.wmax, self.w0 = wmax, np.asarray(mean_wind, float)

    def increments(self, n):
        n = np.asarray(n, float)
        return super().increments(n) + (self.wmax*np.linalg.norm(n) + n @ self.w0)*self.dt

def fuse_wind(S, dirs, pos_fixes, gust, wmax, t0=0.0, vmax=100.0):
    """Position fixes that also learn the steady wind. S: Spatial built from AIRSPEED, cone including slip.

    Assumed: wind(t) = w0 + g(t), w0 constant, |g| <= gust, |wind| <= wmax, |w0| <= wmax; the start position is
    exact. Each pair of past fixes bounds w0 (displacement minus air displacement). Causal.
    Returns (H[direction, cell boundary], support bound of w0 per direction)."""
    n = len(S.vhi); H = np.zeros((len(dirs), n + 1)); hw = np.full(len(dirs), float(wmax))
    plus = np.array([S.increments(d) for d in dirs]); minus = np.array([S.increments(-d) for d in dirs])
    seen = [(0, np.zeros(3), np.zeros(len(dirs)))]; prev = 0
    fixes = sorted((int(round((tf - t0)/S.dt)), tf, g, rh, rv) for tf, g, rh, rv in pos_fixes)
    for k, tf, g, rh, rv in fixes + [(n, None, None, 0, 0)]:
        if not prev <= k <= n: continue
        drift = np.minimum(hw + gust, wmax)*S.dt
        H[:, prev+1:k+1] = H[:, prev:prev+1] + np.cumsum(plus[:, prev:k] + drift[:, None], axis=1)
        prev = k
        if g is None: continue
        slack = (vmax + wmax)*abs(tf - t0 - k*S.dt)
        err = (rh + slack)*np.hypot(dirs[:, 0], dirs[:, 1]) + (rv + slack)*np.abs(dirs[:, 2])
        H[:, k] = np.minimum(H[:, k], dirs @ g + err); center(dirs, H[:, k])
        for j, gj, ej in seen:
            T = (k - j)*S.dt
            if T > 0: hw = np.minimum(hw, (dirs @ (g - gj) + err + ej + minus[:, j:k].sum(1))/T + gust)
        center(dirs, hw)                       # empty set of steady winds = an assumption is false
        seen.append((k, g, err))
    return H, hw
