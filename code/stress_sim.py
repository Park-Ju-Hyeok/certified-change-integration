"""Stress simulator for ucc_planar.py: gyro drift, side slip, outliers, extreme manoeuvres (synthetic)."""
import numpy as np
from ucc_planar import Planar

EV, ETH, RATE = 0.3, np.radians(2), 100        # nominal limits, truth sample rate [Hz]
K = 32
PHI = 2*np.pi*np.arange(K)/K
ALL = ("drift", "slip", "outlier", "extreme")

def trip(seed, seconds, effects):
    r = np.random.default_rng(seed); n = seconds*RATE; dt = 1/RATE
    v = np.empty(n+1); psi = np.empty(n+1); beta = np.zeros(n+1)
    v[0], psi[0] = 15.0, r.uniform(0, 2*np.pi); a = w = 0.0; slip = 0.0
    for i in range(n):
        if i % (2*RATE) == 0:
            if "extreme" in effects:       # full braking / throttle together with full yaw rate
                a = r.choice([-8.0, 3.0, 3.0, 3.0, 0.0]); w = r.choice([-0.5, 0.0, 0.5])
            else:
                a = r.uniform(-2, 2); w = r.uniform(-0.3, 0.3)
            slip = np.radians(r.uniform(1, 3))
        v[i+1] = min(30, max(0, v[i] + a*dt)); psi[i+1] = psi[i] + w*dt
        goal = slip*np.sign(w) if ("slip" in effects and abs(w) > 0.2) else 0.0
        beta[i+1] = beta[i] + (goal - beta[i])*dt/0.5
    course = psi + beta
    x = np.concatenate([[0], np.cumsum((v[1:]*np.cos(course[1:]) + v[:-1]*np.cos(course[:-1]))*dt/2)])
    y = np.concatenate([[0], np.cumsum((v[1:]*np.sin(course[1:]) + v[:-1]*np.sin(course[:-1]))*dt/2)])
    idx = np.arange(0, n+1, RATE//10); t = idx*dt; m = len(t)     # 10 Hz sensors
    ev = r.uniform(-EV, EV, m); eh = r.uniform(-ETH, ETH, m)
    if "outlier" in effects:               # 1 % of samples exceed the nominal limit by 10-50 %
        for err, lim in ((ev, EV), (eh, ETH)):
            hit = r.random(m) < 0.01
            err[hit] = r.choice([-1, 1], hit.sum()) * lim * r.uniform(1.1, 1.5, hit.sum())
    bias = np.zeros(m)
    if "drift" in effects:                 # one-sided bias, 0.01-0.05 deg/s
        bias = r.choice([-1, 1]) * np.radians(r.uniform(0.01, 0.05)) * t
    speed = np.maximum(v[idx] + ev, 0); heading = psi[idx] + bias + eh
    return t, speed, heading, x, y

def evaluate(data, ev, eth, yaw=0.5, fixes=None, dt=0.002, every=50):
    """Check every 0.1 s. Returns (rejected, fraction of instants inside, always inside, final area)."""
    t, speed, heading, x, y = data
    try:
        P = Planar(t, speed, heading, ev=ev, eth=eth, yaw=yaw, vmax=40, dt=dt)
    except ValueError:
        return True, None, None, None
    step = int(round(0.1/P.dt))
    inc = np.array([np.add.reduceat(P.rate(p), np.arange(0, len(P.tm), step))*P.dt for p in PHI])
    H = np.zeros((K, inc.shape[1]+1))
    for j in range(inc.shape[1]):
        H[:, j+1] = H[:, j] + inc[:, j]
        if fixes and (j+1) in fixes:       # position fix: (gx, gy, radius)
            gx, gy, rad = fixes[j+1]
            H[:, j+1] = np.minimum(H[:, j+1], gx*np.cos(PHI) + gy*np.sin(PHI) + rad)
            if np.any(H[:K//2, j+1] + H[K//2:, j+1] < 0):
                return True, None, None, None      # empty set: assumptions are violated
    px, py = x[::10], y[::10]
    proj = np.outer(np.cos(PHI), px) + np.outer(np.sin(PHI), py)
    inside = np.all(proj <= H + 0.05, axis=0)
    # area of the polygon cut out by the final half-planes
    from scipy.spatial import HalfspaceIntersection, ConvexHull
    A = np.c_[np.cos(PHI), np.sin(PHI), -H[:, -1]]
    from scipy.optimize import linprog
    c = linprog([0, 0, -1], A_ub=np.c_[A[:, :2], np.ones(K)], b_ub=-A[:, 2],
                bounds=[(None, None)]*2 + [(0, None)], method="highs")
    area = ConvexHull(HalfspaceIntersection(A, c.x[:2]).intersections).volume if c.status == 0 and c.x[2] > 1e-6 else 0.0
    return False, float(inside.mean()), bool(inside.all()), area

def _conflicts(t, y, err, rise, fall):
    """Indices where the rate-limited envelopes of the readings are empty."""
    hi, lo = y + err, y - err
    for i in range(1, len(t)):
        d = t[i] - t[i-1]; hi[i] = min(hi[i], hi[i-1] + rise*d); lo[i] = max(lo[i], lo[i-1] - fall*d)
    for i in range(len(t)-2, -1, -1):
        d = t[i+1] - t[i]; hi[i] = min(hi[i], hi[i+1] + fall*d); lo[i] = max(lo[i], lo[i+1] - rise*d)
    return np.flatnonzero(lo > hi + 1e-9)

def tolerant_margins(data, ev, eth, yaw, accel=3.0, brake=8.0, window=5, growth=1.5, tries=6):
    """Heuristic, NOT a guarantee: widen the margins within +-0.5 s of every contradiction until the
    data are consistent. Returns (ev per sample, eth per sample, fraction of samples widened) or None."""
    t, speed, heading = data[:3]; flagged = np.zeros(len(t), bool); out = []
    for y, base, rise, fall in ((speed, ev, accel, brake), (np.unwrap(heading), eth, yaw, yaw)):
        err = np.full(len(t), base)
        for _ in range(tries):
            bad = _conflicts(t, y, err, rise, fall)
            if len(bad) == 0: break
            mark = np.zeros(len(t), bool)
            for i in bad: mark[max(0, i-window): i+window+1] = True
            err[mark] *= growth; flagged |= mark
        else:
            return None
        out.append(err)
    return out[0], out[1], float(flagged.mean())
