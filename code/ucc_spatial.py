"""3-D dead reckoning: speed log + direction-of-motion log with an error cone -> polytope containing the position.

Model: |v - speed_i| <= ev, 0 <= v <= vmax, acceleration limits; the true direction of motion is within
cone_i of the measured unit vector and turns at most `turn` rad/s. Position is relative to the start.
Assumes the direction of motion follows from attitude; angle of attack and side slip must be added to the cone.
NOT suitable for spacecraft: there is no gravity or orbital dynamics. Floating-point rounding is not controlled."""
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection
from ucc_planar import envelope

def directions(k):
    """6 axis directions followed by k nearly uniform ones."""
    i = np.arange(k) + .5; z = 1 - 2*i/k; a = np.pi*(3 - 5**.5)*i; r = np.sqrt(1 - z*z)
    return np.vstack([np.eye(3), -np.eye(3), np.c_[r*np.cos(a), r*np.sin(a), z]])

class Spatial:
    def __init__(self, t, speed, direction, cone, ev=.3, accel=3., brake=8., vmax=100., turn=.5, dt=.01):
        t = np.asarray(t, float); n = int(round((t[-1] - t[0]) / dt))
        h = (t[-1] - t[0]) / n / 2; tm = t[0] + (2*np.arange(n) + 1)*h; self.dt = 2*h
        vL, vU = envelope(t, np.asarray(speed, float), ev, accel, brake, tm, 0., vmax)
        widen = max(accel, brake)*h
        self.vlo, self.vhi = np.maximum(vL - widen, 0), vU + widen
        u = np.asarray(direction, float); u = u / np.linalg.norm(u, axis=1)[:, None]
        cone = np.broadcast_to(cone, t.shape)
        # every reading within reach of a cell gives its own cone; all of them must hold
        k = np.clip(np.searchsorted(t, tm, side="right") - 1, 0, len(t) - 2)
        self.cones = [(u[j], np.minimum(cone[j] + turn*(np.abs(tm - t[j]) + h), np.pi)) for j in (k, k + 1)]

    def support(self, n):
        return float(np.sum(self.increments(n)))

    def increments(self, n):
        """Upper bound of the displacement along n in every cell."""
        best = 1.0
        for u, c in self.cones:
            gap = np.maximum(np.arccos(np.clip(u @ n, -1, 1)) - c, 0)
            best = np.minimum(best, np.cos(gap))
        return np.where(best >= 0, self.vhi, self.vlo) * best * self.dt

    def polytope(self, dirs, interior):
        H = np.array([np.r_[n, -self.support(n)] for n in dirs])
        return ConvexHull(HalfspaceIntersection(H, np.asarray(interior, float)).intersections)
