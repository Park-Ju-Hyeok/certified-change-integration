"""Box (per-axis bounds) vs polygon on simulated drives (synthetic data); containment check."""
import random
import numpy as np
from cci_planar import Planar

EV, ETH = 0.3, np.radians(2)
def drive(seed, seconds, turning, heading0, per=100):
    r = random.Random(seed); v, th = 15.0, heading0; V = [v]; H = [th]; a = w = 0.0
    for i in range(seconds*per):
        if i % (2*per) == 0:
            a = r.uniform(-2, 2); w = r.uniform(-turning, turning)
        v = min(30, max(5, v + a/per)); th += w/per; V.append(v); H.append(th)
    V, H = np.array(V), np.array(H)
    x = np.sum((V[1:]*np.cos(H[1:]) + V[:-1]*np.cos(H[:-1])))/(2*per)
    y = np.sum((V[1:]*np.sin(H[1:]) + V[:-1]*np.sin(H[:-1])))/(2*per)
    return r, V, H, (x, y)

def run(seed, seconds, turning, heading0, rate=10):
    r, V, H, end = drive(seed, seconds, turning, heading0)
    step = 100//rate; t = np.arange(0, seconds*100+1, step)/100
    sp = V[::step] + [r.uniform(-EV, EV) for _ in t]
    hd = H[::step] + [r.uniform(-ETH, ETH) for _ in t]
    return Planar(t, sp, hd, EV, ETH, vmax=40), end

if __name__ == "__main__":
    bad = checks = 0
    for seed in range(100):
        P, end = run(seed, 20, 0.3, 2*np.pi*seed/100)
        for p in 2*np.pi*np.arange(24)/24:
            checks += 1; bad += end[0]*np.cos(p) + end[1]*np.sin(p) > P.support(p) + .05
    print(f"containment: {bad} violations in {checks} support checks")

    print("area of the set containing the position, median of 10 drives (m^2); 10 Hz logs")
    for seconds in (10, 60):
        for label, turning, h0 in (("straight, along axis", 0, 0), ("straight, 45 deg", 0, np.pi/4), ("winding", 0.3, np.pi/4)):
            res = []
            for seed in range(10):
                P, end = run(seed, seconds, turning, h0)
                box = P.outer(4, end).volume; poly = P.outer(32, end).volume; inn = P.inner(32).volume
                res.append((box, poly, inn))
            box, poly, inn = np.median(res, axis=0)
            print(f"{seconds:3d}s {label:22s} box={box:9.0f} polygon32={poly:9.0f} inner={inn:9.0f} "
                  f"box/polygon={box/poly:5.2f} polygon/inner={poly/inn:5.2f}")

    from scipy.spatial import HalfspaceIntersection, ConvexHull
    def rotated_box(P, end, a0):
        H = np.array([[np.cos(p), np.sin(p), -P.support(p)] for p in a0 + np.pi/2*np.arange(4)])
        return ConvexHull(HalfspaceIntersection(H, np.asarray(end)).intersections).volume
    print("box aligned with the travel direction, 60 s")
    for label, turning in (("straight, 45 deg", 0), ("winding", 0.3)):
        ratio = []
        for seed in range(10):
            P, end = run(seed, 60, turning, np.pi/4)
            ratio.append(rotated_box(P, end, np.arctan2(end[1], end[0]))/P.outer(32, end).volume)
        print(f"  {label:18s} aligned_box/polygon32={np.median(ratio):.2f}")
    print("where the outer/inner gap comes from (60 s winding, one drive)")
    for dt_, k in ((0.01, 32), (0.002, 32), (0.01, 128)):
        P, end = run(0, 60, 0.3, np.pi/4)
        r, V, H, _ = drive(0, 60, 0.3, np.pi/4)
        t = np.arange(0, 6001, 10)/100
        P = Planar(t, V[::10] + [r.uniform(-EV, EV) for _ in t], H[::10] + [r.uniform(-ETH, ETH) for _ in t], EV, ETH, vmax=40, dt=dt_)
        o = P.outer(k, end).volume; i = P.inner(k).volume
        print(f"  dt={dt_} directions={k:3d} polygon={o:7.0f} inner={i:7.0f} ratio={o/i:.3f}")
