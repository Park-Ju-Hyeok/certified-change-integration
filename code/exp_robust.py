"""Stress tests (synthetic): lost and faulty position fixes, floating-point size, run time."""
import time
import numpy as np
from cci_spatial import Spatial
from cci_fusion3d import anchored_cone, fuse
from cci_exact import enclosure
from exp_fusion3d import sense, D

def build(data):
    t, speed, rate, free, fixed, att, gps, truth = data
    return Spatial(t, speed, fixed, anchored_cone(t, rate, att), vmax=40, turn=.35)

def stress():
    for label, p_lost, p_bad, outage in (("30% lost", .3, 0, False), ("outage 60..240 s", 0, 0, True),
                                        ("10% faulty", 0, .1, False), ("30% lost + 10% faulty", .3, .1, False)):
        bad_n = caught = good_rej = flights_viol = 0
        for seed in range(20):
            data = sense(100 + seed); truth = data[7]; r = np.random.default_rng(30_000 + seed)
            gps, faulty = [], set()
            for tf, g, rh, rv in data[6]:
                if r.random() < p_lost or (outage and 60 <= tf <= 240): continue
                if r.random() < p_bad:
                    d = r.normal(size=3); d /= np.linalg.norm(d)
                    g = g + d*10**r.uniform(np.log10(30), np.log10(3000)); faulty.add(tf)
                gps.append((tf, g, rh, rv))
            S = build(data); rej = []; H = fuse(S, D, gps, vmax=40, rejected=rej)
            times = {round(k*S.dt) for k in rej}
            bad_n += len(faulty); caught += len(faulty & times); good_rej += len(times - faulty)
            k = np.rint(data[0]/S.dt).astype(int)
            flights_viol += bool(np.any(D @ truth.T > H[:, k] + .05))
        print(f"{label:22s} faulty={bad_n} rejected={caught} good_fixes_rejected={good_rej} "
              f"flights_with_violation={flights_viol}/20", flush=True)

def precision():
    data = sense(100); S = build(data); L = np.longdouble; worst = 0.0
    for n in D:
        best = L(1)
        for u, c in S.cones:
            gap = np.maximum(np.arccos(np.clip(u.astype(L) @ n.astype(L), -1, 1)) - c.astype(L), 0)
            best = np.minimum(best, np.cos(gap))
        ref = np.cumsum(np.where(best >= 0, S.vhi.astype(L), S.vlo.astype(L))*best*L(S.dt))
        worst = max(worst, float(np.max(np.abs(np.cumsum(S.increments(n)) - ref))))
    print(f"float64 vs extended precision, support sums over 300 s: max difference {worst:.2e} m")

def speed():
    r = np.random.default_rng(0)
    for N in (100, 1000, 4000):
        x = np.linspace(0, 1, N + 1); y = np.sin(3*x)
        lo = -3.1 - r.random(N)*.1; hi = 3.1 + r.random(N)*.1
        a = time.perf_counter(); enclosure(x, y, lo, hi); print(f"cci_exact N={N}: {time.perf_counter()-a:.2f} s", flush=True)
    data = sense(100); a = time.perf_counter(); fuse(build(data), D, data[6], vmax=40)
    print(f"3-D fusion, 300 s flight, {len(D)} directions: {time.perf_counter()-a:.2f} s")

if __name__ == "__main__":
    stress(); precision(); speed()
