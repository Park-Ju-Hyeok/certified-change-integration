"""Real recordings: fix interval sweep, injected faulty GPS fixes, and the elevator with stops.

    python exp_real.py BUS WALK LIFT      (Sensor Logger folders; raw data are not in the repository)

The held-out GPS points are neighbours of the used ones and are not ground truth."""
import contextlib, io, sys
import numpy as np
import exp_sensor_logger as X

def run(folder, mode, *extra, corrupt=None):
    p = dict(X.PRESET[mode])
    o = type("O", (), dict(p, mode=mode, plot=None, k=3.0, q=1, max_accuracy=30.0, corrupt=None))()
    for key, val in extra: setattr(o, key, val)
    if corrupt: o.corrupt = corrupt
    with contextlib.redirect_stdout(io.StringIO()):
        return X.track(folder, o)

def faulty(seed, share=0.1):
    def f(fixes):
        r = np.random.default_rng(seed); out = []
        for k, g, rh, rv in fixes:
            if r.random() < share:
                a = 2*np.pi*r.random(); g = g + 10**r.uniform(np.log10(30), np.log10(1000))*np.array([np.cos(a), np.sin(a)])
            out.append((k, g, rh, rv))
        return out
    return f

def tracks(folder, mode):
    print(f"== {mode}")
    for q in (0, 1):                       # same GPS rule on both sides; slip 180 deg switches heading off
        for every in (5, 10, 30):
            d = run(folder, mode, ("fix_every", float(every)), ("q", q))
            n = run(folder, mode, ("fix_every", float(every)), ("q", q), ("slip", 180.0))
            print(f"q={q} fix every {every:2d} s: inside {100*d['strict']:5.1f}%, area {d['area']:9.0f} m2 | "
                  f"without gyro {100*n['strict']:5.1f}%, {n['area']:9.0f} m2 | ratio {n['area']/d['area']:.2f}", flush=True)
    for share in (0.1, 0.3):
        for q in (0, 1):
            res = [run(folder, mode, ("q", q), corrupt=faulty(s, share)) for s in range(20)]
            v = np.array([r["strict"] for r in res])
            print(f"faulty {100*share:.0f}% q={q}: runs with any held-out point outside {int(np.sum(v < 0.99))}/20 (below 99%), "
                  f"mean inside {100*v.mean():.1f}%, median area {np.median([r['area'] for r in res]):.0f} m2, "
                  f"alarms {sum(bool(r['alarms']) for r in res)}/20", flush=True)

def lift(folder):
    """Stops (speed 0) are taken from the barometer; between stops only the accelerometer bounds the motion."""
    acc = X.load(folder, "TotalAcceleration"); baro = X.load(folder, "Barometer")
    t = acc["seconds_elapsed"]; tb = baro["seconds_elapsed"]; zb = baro["relativeAltitude"]
    rate = np.array([np.polyfit(tb[m], zb[m], 1)[0] if m.sum() > 3 else 0 for m in (np.abs(tb - x) <= 1.0 for x in tb)])
    still = np.interp(t, tb, (np.abs(rate) < 0.15).astype(float)) > .99
    mag = np.linalg.norm(X.xyz(acc), axis=1); g = np.median(mag[still])
    edges = np.flatnonzero(np.diff(np.r_[False, ~still, False].astype(int)))
    print("== elevator")
    for a, b in zip(edges[::2], edges[1::2]):
        if t[min(b, len(t)-1)] - t[a] < 3: continue
        i, j = max(a - 60, 0), min(b + 60, len(t) - 1); ts = t[i:j+1]
        am = mag[i:j+1] - g
        cum = lambda f: np.r_[0, np.cumsum((f[1:] + f[:-1])/2*np.diff(ts))]
        dz_b = np.interp(ts[-1], tb, zb) - np.interp(ts[0], tb, zb)
        for err in (0.08, 0.2):
            lo, hi = cum(am - err), cum(am + err)
            vlo, vhi = np.maximum(lo, -(hi[-1] - hi)), np.minimum(hi, -(lo[-1] - lo))
            if np.any(vlo > vhi + 1e-9): print(f"ride {ts[0]:.0f}-{ts[-1]:.0f} s, acc_err {err}: contradiction"); continue
            zlo, zhi = cum(vlo)[-1], cum(vhi)[-1]
            print(f"ride {ts[0]:.0f}-{ts[-1]:.0f} s, acc_err {err}: accelerometer {zlo:6.1f} .. {zhi:6.1f} m, "
                  f"barometer {dz_b:6.1f} m, inside {zlo - 1 <= dz_b <= zhi + 1}")

if __name__ == "__main__":
    tracks(sys.argv[1], "car"); tracks(sys.argv[2], "walk"); lift(sys.argv[3])
