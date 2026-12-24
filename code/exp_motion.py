"""Three free-motion phone recordings: throw, walk with four 90-degree turns, shake.

Usage: python exp_motion.py <data folder> [--plot out.png]
The data folder holds throw/, walk_square/, shake/ (GyroscopeUncalibrated.csv, TotalAcceleration.csv).
Gyro bias comes from the rest before the motion. Tilt is checked against gravity measured at rest afterwards,
so the resting pose may differ. Heading is NOT checked."""
import sys
import numpy as np
from heading_error import error_cone

def read(folder, name):
    a = np.genfromtxt(f"{folder}/{name}.csv", delimiter=",", names=True)
    return a["seconds_elapsed"], np.c_[a["x"], a["y"], a["z"]]

def matrix(q):
    w, x, y, z = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)], [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
                     [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]])

def multiply(p, r):
    a, b, c, d = p; e, f, g, h = r
    return np.array([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e])

def analyse(folder):
    t, W = read(folder, "GyroscopeUncalibrated"); ta, A = read(folder, "TotalAcceleration")
    moving = np.where(np.linalg.norm(W, axis=1) > np.radians(8))[0]
    start, stop = t[moving[0]] - 1, t[moving[-1]] + 1
    rest = (t > 5) & (t < start); W = W - W[rest].mean(0)
    A = np.c_[[np.interp(t, ta, A[:, i]) for i in range(3)]].T
    g0 = A[rest].mean(0); g1 = A[(t > stop) & (t < t[-1] - 2)].mean(0)
    m = np.where((t >= start) & (t <= stop))[0]; tm = t[m]; Q = [np.array([1., 0, 0, 0])]
    for i in m[1:]:
        w = (W[i] + W[i-1])/2; n = np.linalg.norm(w); th = n*(t[i] - t[i-1])
        Q.append(multiply(Q[-1], np.r_[np.cos(th/2), np.sin(th/2)*w/(n or 1)]))
    R = np.array([matrix(q) for q in Q]); rate = np.linalg.norm(W[m], axis=1)
    pred = R[-1].T @ g0
    tilt = np.degrees(np.arccos(min(1, pred @ g1/np.linalg.norm(pred)/np.linalg.norm(g1))))
    cone = np.degrees(error_cone(tm, rate, 0.0, np.radians(0.10), scale=0.01)[-1])
    world = np.einsum("kij,kj->ki", R, A[m]) - g0
    return dict(t=tm - tm[0], rate=np.degrees(rate), peak_axis=np.degrees(np.abs(W[m]).max()), R=R, g0=g0,
                tilt=tilt, cone=cone, v_end=np.linalg.norm(np.trapezoid(world, tm, axis=0)),
                amax=np.linalg.norm(A[m], axis=1).max())

def walk_path(d):
    """Horizontal path of the phone y axis at unit speed (constant speed is an ASSUMPTION, not measured)."""
    up = d["g0"]/np.linalg.norm(d["g0"])
    ex = np.array([0., 1, 0]) - up[1]*up; ex /= np.linalg.norm(ex); ey = np.cross(up, ex)
    keep = (d["t"] >= 1) & (d["t"] <= d["t"][-1] - 1)          # drop the 1 s margins of rest
    f = d["R"][keep] @ np.array([0., 1, 0]); h = np.c_[f @ ex, f @ ey]
    h /= np.linalg.norm(h, axis=1)[:, None]; t = d["t"][keep]
    path = np.vstack([[0, 0], np.cumsum((h[1:] + h[:-1])/2*np.diff(t)[:, None], axis=0)])
    return path, np.linalg.norm(path[-1])/(t[-1] - t[0])

if __name__ == "__main__":
    out = {}
    for name in ("throw", "walk_square", "shake"):
        d = out[name] = analyse(f"{sys.argv[1]}/{name}")
        print(f"{name:12s} peak_rate={d['rate'].max():.0f} deg/s peak_axis={d['peak_axis']:.0f} peak_accel={d['amax']:.0f} m/s2 "
              f"tilt_error={d['tilt']:.2f} deg cone={d['cone']:.1f} deg velocity_residual={d['v_end']:.1f} m/s")
    path, gap = walk_path(out["walk_square"])
    print(f"walk_square closure gap = {100*gap:.1f}% of path length (assumes constant speed)")
    if "--plot" in sys.argv:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(12, 9))
        for a, name, title in zip(ax.flat, out, ("Throw", "Walk with four turns", "Shake back and forth")):
            a.plot(out[name]["t"], out[name]["rate"], lw=.8)
            a.set(title=f"{title}: turn rate", xlabel="time (s)", ylabel="deg/s")
        a = ax[1, 1]; a.plot(*path.T); a.scatter(*path[0], c="k", label="start"); a.scatter(*path[-1], c="r", label="end")
        a.set_aspect("equal"); a.legend()
        a.set(title=f"Walk: heading-only path, gap {100*gap:.1f}%", xlabel="relative units", ylabel="relative units")
        plt.tight_layout(); plt.savefig(sys.argv[sys.argv.index("--plot") + 1], dpi=120)
