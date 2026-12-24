"""Planar dead reckoning: speed log + heading log -> guaranteed polygon containing the position (prototype).

Model: |v - speed_i| <= ev, 0 <= v <= vmax, -brake <= dv/dt <= accel,
       |theta - heading_i| <= eth, |dtheta/dt| <= yaw.  Speed and heading limits are independent
       (no lateral-acceleration coupling).  Position is relative to the start.

For each direction phi an upper bound of the support function  max (x cos phi + y sin phi)  is integrated
cell by cell; envelopes are widened by their rate limit, so the bound covers the whole cell
(floating-point rounding is not controlled).  `inner` builds admissible trajectories, whose end points
lie inside the true reachable set, so the gap between the two measures the looseness."""
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

def envelope(t, y, err, rise, fall, tq, lo_cap=-np.inf, hi_cap=np.inf):
    """Smallest and largest rate-limited functions compatible with the readings, evaluated at tq."""
    # the recursions run on Python floats: same arithmetic as NumPy scalars, several times faster
    hi = np.minimum(y + err, hi_cap).tolist(); lo = np.maximum(y - err, lo_cap).tolist()
    d = np.diff(t).tolist(); rise, fall = float(rise), float(fall)
    for i in range(1, len(t)):
        h = d[i-1]
        hi[i] = min(hi[i], hi[i-1] + rise*h); lo[i] = max(lo[i], lo[i-1] - fall*h)
    for i in range(len(t)-2, -1, -1):
        h = d[i]
        hi[i] = min(hi[i], hi[i+1] + fall*h); lo[i] = max(lo[i], lo[i+1] - rise*h)
    hi, lo = np.array(hi), np.array(lo)
    if np.any(lo > hi + 1e-9): raise ValueError("data contradict the assumed limits")
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, len(t)-2)
    a, b = tq - t[k], t[k+1] - tq
    U = np.minimum(np.minimum(hi[k] + rise*a, hi[k+1] + fall*b), hi_cap)
    L = np.maximum(np.maximum(lo[k] - fall*a, lo[k+1] - rise*b), lo_cap)
    return L, U

class Planar:
    def __init__(self, t, speed, heading, ev=.3, eth=np.radians(2), accel=3., brake=8., vmax=40.,
                 yaw=.5, dt=.002):
        t = np.asarray(t, float); n = int(round((t[-1] - t[0]) / dt))
        self.dt = (t[-1] - t[0]) / n; self.tm = t[0] + (np.arange(n) + .5) * self.dt
        self.par = (accel, brake, yaw)
        self.vL, self.vU = envelope(t, np.asarray(speed, float), ev, accel, brake, self.tm, 0., vmax)
        self.hL, self.hU = envelope(t, np.unwrap(heading), eth, yaw, yaw, self.tm)

    def rate(self, phi):
        """Upper bound of v cos(theta - phi) on every cell."""
        accel, brake, yaw = self.par; h = self.dt/2
        vlo = np.maximum(self.vL - max(accel, brake)*h, 0); vhi = self.vU + max(accel, brake)*h
        lo, hi = self.hL - yaw*h, self.hU + yaw*h
        inside = np.floor((hi - phi)/(2*np.pi)) >= np.ceil((lo - phi)/(2*np.pi))
        c = np.where(inside, 1.0, np.maximum(np.cos(lo - phi), np.cos(hi - phi)))
        return np.where(c >= 0, vhi, vlo) * c

    def support(self, phi):
        return float(np.sum(self.rate(phi)) * self.dt)

    def outer(self, directions, interior):
        phis = 2*np.pi*np.arange(directions)/directions
        H = np.array([[np.cos(p), np.sin(p), -self.support(p)] for p in phis])
        pts = HalfspaceIntersection(H, np.asarray(interior, float)).intersections
        return ConvexHull(pts)

    def inner(self, directions=32):
        """End points of admissible trajectories that push toward each direction."""
        accel, brake, yaw = self.par; d = self.dt
        P = (2*np.pi*np.arange(directions)/directions)[:, None]
        def limit(target, L, U, rise, fall):
            """Rate-limited pursuit of target[direction, time]; all directions advance together."""
            cols = np.ascontiguousarray(target.T); out = np.empty_like(cols)
            up, down = rise*d, fall*d
            x = np.minimum(np.maximum(cols[0], L[0]), U[0])
            for i in range(len(cols)):
                x = np.minimum(np.maximum(cols[i], x - down), x + up)
                x = np.minimum(np.maximum(x, L[i]), U[i]); out[i] = x
            return np.ascontiguousarray(out.T)
        mid = (self.hL + self.hU)/2
        near = P + 2*np.pi*np.round((mid - P)/(2*np.pi))
        th = limit(near, self.hL, self.hU, yaw, yaw)
        v = limit(np.where(np.cos(th - P) >= 0, self.vU, self.vL), self.vL, self.vU, accel, brake)
        ends = [(np.sum(vj*np.cos(tj))*d, np.sum(vj*np.sin(tj))*d) for vj, tj in zip(v, th)]
        return ConvexHull(np.array(ends))
