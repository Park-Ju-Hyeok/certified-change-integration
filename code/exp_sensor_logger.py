"""Analyse a Sensor Logger recording (folder or exported .zip).

    python exp_sensor_logger.py DATA --mode car|walk|elevator [--plot out.png]

car / walk: GPS is used only every --fix-every seconds; the other GPS points are held out and checked against
the enclosure. Heading = GPS bearing at the last used fix + turning about the vertical measured by the gyro,
so the phone may sit in any pose but must not move much relative to the body or vehicle (--slip).
elevator: height from vertical acceleration, ASSUMING the phone is at rest at both ends; compared with the barometer.

Needs Location, Gyroscope (or GyroscopeUncalibrated) and TotalAcceleration; Barometer for elevator.
All limits are assumptions. GPS is not ground truth. Output contains relative metres only, no coordinates."""
import argparse, os, tempfile, zipfile
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog
from cci_gate import gated_fuse

PRESET = {"car":  dict(fix_every=5.0, accel=3.0, brake=8.0, vmax=55.0, slip=5.0, ev=1.0, min_speed=2.0),
          "walk": dict(fix_every=10.0, accel=1.5, brake=2.0, vmax=4.0, slip=45.0, ev=0.5, min_speed=0.7),
          "elevator": dict(acc_err=0.08)}
ANG = np.linspace(0, 2*np.pi, 36, endpoint=False); D = np.c_[np.cos(ANG), np.sin(ANG)]     # x east, y north

def load(folder, *names, need=True):
    for name in names:
        p = os.path.join(folder, name + ".csv")
        if os.path.exists(p):
            a = np.genfromtxt(p, delimiter=",", names=True)
            if a.size > 1: return np.sort(a, order="seconds_elapsed")
    if need: raise SystemExit(f"missing or empty: {' / '.join(names)}.csv")

def xyz(a): return np.c_[a["x"], a["y"], a["z"]]

def interp3(t, a): return np.c_[[np.interp(t, a["seconds_elapsed"], a[c]) for c in "xyz"]].T

def smooth(t, v, seconds):
    w = max(1, int(round(seconds/np.median(np.diff(t)))))
    c = np.vstack([np.zeros(v.shape[1]), np.cumsum(v, axis=0)])
    i = np.arange(len(v)); a, b = np.maximum(i - w//2, 0), np.minimum(i + w//2 + 1, len(v))
    return (c[b] - c[a])/(b - a)[:, None]

def observed(folder):
    """What this recording reached. These are NOT bounds: take a margin and test on a DIFFERENT recording."""
    g = load(folder, "Gyroscope", "GyroscopeUncalibrated"); a = load(folder, "TotalAcceleration")
    out = {"peak turn rate (deg/s)": np.degrees(np.linalg.norm(xyz(g), axis=1).max()),
           "peak specific force (m/s2)": np.linalg.norm(xyz(a), axis=1).max()}
    loc = load(folder, "Location", need=False)
    if loc is not None:
        ok = (loc["speed"] >= 0) & (loc["horizontalAccuracy"] <= 20)
        t, v = loc["seconds_elapsed"][ok], loc["speed"][ok]
        if len(v) > 2:
            dv = np.diff(v)/np.maximum(np.diff(t), 1.0)
            out.update({"peak GPS speed (m/s)": v.max(), "peak speed-up (m/s2)": max(dv.max(), 0),
                        "peak slow-down (m/s2)": max(-dv.min(), 0)})
    return out

def center(h):
    res = linprog([0, 0, -1], A_ub=np.c_[D, np.ones(len(D))], b_ub=h, bounds=[(None, None)]*2 + [(0, None)], method="highs")
    return res.x[:2] if res.status == 0 and res.x[2] > 1e-9 else None

def polygon(h):
    c = center(h)
    if c is None: return None
    pts = HalfspaceIntersection(np.c_[D, -h], c).intersections
    return ConvexHull(pts)

def track(folder, o):
    loc = load(folder, "Location"); gyro = load(folder, "Gyroscope", "GyroscopeUncalibrated")
    acc = load(folder, "TotalAcceleration")
    loc = loc[(loc["horizontalAccuracy"] > 0) & (loc["horizontalAccuracy"] <= o.max_accuracy)]
    if len(loc) < 5: raise SystemExit("fewer than 5 usable GPS points")
    lat0, lon0 = loc["latitude"][0], loc["longitude"][0]
    pos = np.c_[(loc["longitude"] - lon0)*111320*np.cos(np.radians(lat0)), (loc["latitude"] - lat0)*110950]
    tg = gyro["seconds_elapsed"]; up = smooth(tg, interp3(tg, acc), 5.0); up /= np.linalg.norm(up, axis=1)[:, None]
    yaw = np.sum(xyz(gyro)*up, axis=1)                             # counter-clockwise seen from above
    turned = np.r_[0, np.cumsum((yaw[1:] + yaw[:-1])/2*np.diff(tg))]
    total = np.r_[0, np.cumsum((np.abs(yaw[1:]) + np.abs(yaw[:-1]))/2*np.diff(tg))]

    dt = 0.1; t0 = loc["seconds_elapsed"][0]; tl = loc["seconds_elapsed"] - t0
    n = int(tl[-1]/dt); tm = (np.arange(n) + .5)*dt
    used = [0]
    for i in range(1, len(loc)):
        if tl[i] - tl[used[-1]] >= o.fix_every - .05: used.append(i)
    anchor = np.array(used)[np.searchsorted(tl[used], tm, side="right") - 1]
    tau = tm - tl[anchor]
    v0, b0 = loc["speed"][anchor], loc["bearing"][anchor]
    have_v = v0 >= 0
    vlo = np.where(have_v, np.clip(v0 - o.ev - o.brake*(tau + dt/2), 0, o.vmax), 0)
    vhi = np.where(have_v, np.clip(v0 + o.ev + o.accel*(tau + dt/2), 0, o.vmax), o.vmax)
    at = lambda x, s: np.interp(s + t0, tg, x)
    heading = np.radians(90 - b0) + at(turned, tm) - at(turned, tl[anchor])     # angle from east
    bacc = loc["bearingAccuracy"][anchor] if "bearingAccuracy" in loc.dtype.names else np.full(n, 15.)
    bacc = np.radians(np.where(bacc > 0, bacc, 15.))
    cone = (o.k*bacc + np.radians(o.slip) + np.radians(.1)*tau + .01*(at(total, tm) - at(total, tl[anchor]))
            + np.abs(at(yaw, tm))*dt/2)
    cone = np.where((v0 >= o.min_speed) & (b0 >= 0), np.minimum(cone, np.pi), np.pi)
    gap = np.abs((ANG[:, None] - heading[None] + np.pi) % (2*np.pi) - np.pi)
    best = np.cos(np.maximum(gap - cone[None], 0))
    inc = np.where(best >= 0, vhi, vlo)*best*dt

    err = o.k*loc["horizontalAccuracy"]
    cell = np.minimum(np.rint(tl/dt).astype(int), n)
    slack = o.vmax*np.abs(tl - cell*dt)
    fixes = [(cell[i], pos[i], err[i] + slack[i], 0.0) for i in used[1:]]
    if getattr(o, "corrupt", None): fixes = o.corrupt(fixes)          # hook for stress tests
    H, log, alarms = gated_fuse(D, inc, dt, fixes, (pos[0], np.full(len(D), err[0])), vphys=o.vmax, q=o.q, m=o.q*2 + 1)

    held = np.setdiff1d(np.arange(len(loc)), used); held = held[cell[held] > 0]
    excess = (D @ pos[held].T - H[:, cell[held]]).max(axis=0)
    strict = np.mean(excess <= 0.01); loose = np.mean(excess <= err[held])
    verdicts = {v: sum(1 for _, x in log if x == v) for v in ("used", "outside", "conflict", "fake", "reset")}
    areas = [p.volume for k in cell[used[1:]] if (p := polygon(H[:, max(k - 1, 0)])) is not None]
    print(f"duration {tl[-1]:.0f} s, GPS points {len(loc)}, offered every {o.fix_every:g} s: {len(fixes)}")
    print("gate: " + ", ".join(f"{k} {v}" for k, v in verdicts.items()))
    print(f"held-out GPS points inside: {100*strict:.1f}% strict, {100*loose:.1f}% allowing their own error ({len(held)} points)")
    print(f"median enclosure area just before a fix: {np.median(areas):.0f} m2")
    if alarms: print(f"ALARM at {alarms[0]*dt:.0f} s: motion limits or GPS assumption violated; later output is unverified")
    if o.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(10, 10))
        for k in cell[used[1:]][::max(1, len(fixes)//60)]:
            p = polygon(H[:, max(k - 1, 0)])
            if p is not None: ax.fill(*p.points[p.vertices].T, color="tab:blue", alpha=.15, lw=0)
        ax.plot(*pos.T, "r", lw=1.2, label="GPS track (not ground truth)")
        ax.plot([], [], color="tab:blue", alpha=.4, lw=8, label="enclosure just before a fix")
        ax.scatter(*pos[0], c="k", label="start"); ax.set_aspect("equal"); ax.legend()
        ax.set(xlabel="east of start (m)", ylabel="north of start (m)", title=f"{o.mode}: GPS every {o.fix_every:g} s")
        plt.tight_layout(); plt.savefig(o.plot, dpi=130)
    return dict(strict=strict, loose=loose, alarms=alarms, verdicts=verdicts, area=float(np.median(areas)))

def elevator(folder, o):
    acc = load(folder, "TotalAcceleration"); baro = load(folder, "Barometer", need=False)
    t = acc["seconds_elapsed"]; keep = (t >= o.start) & (t <= (o.end or t[-1])); t = t[keep]
    mag = np.linalg.norm(xyz(acc)[keep], axis=1)
    ends = (t < t[0] + 5) | (t > t[-1] - 5); a = mag - mag[ends].mean()
    cum = lambda f: np.r_[0, np.cumsum((f[1:] + f[:-1])/2*np.diff(t))]
    lo, hi = cum(a - o.acc_err), cum(a + o.acc_err)
    # speed is zero at both ends, so integrate forward from the start and backward from the end
    vlo = np.maximum(lo, -(hi[-1] - hi)); vhi = np.minimum(hi, -(lo[-1] - lo))
    if np.any(vlo > vhi + 1e-9):
        raise SystemExit("contradiction: not at rest at both ends, or --acc-err too small")
    zlo, zhi = cum(vlo), cum(vhi)
    print(f"duration {t[-1]-t[0]:.0f} s, final height between {zlo[-1]:.1f} and {zhi[-1]:.1f} m")
    inside = None
    if baro is not None:
        tb = baro["seconds_elapsed"]; m = (tb >= t[0]) & (tb <= t[-1]); tb = tb[m]
        zb = baro["relativeAltitude"][m] - np.interp(t[0], baro["seconds_elapsed"], baro["relativeAltitude"])
        inside = np.mean((zb >= np.interp(tb, t, zlo) - o.baro_tol) & (zb <= np.interp(tb, t, zhi) + o.baro_tol))
        print(f"barometer change {zb[-1]:.1f} m; inside band (+-{o.baro_tol:g} m) {100*inside:.1f}% of samples")
    if o.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        plt.figure(figsize=(10, 6)); plt.fill_between(t, zlo, zhi, alpha=.3, label="enclosure from accelerometer")
        if baro is not None: plt.plot(tb, zb, "r", label="barometer (not ground truth)")
        plt.xlabel("time (s)"); plt.ylabel("height change (m)"); plt.legend(); plt.tight_layout(); plt.savefig(o.plot, dpi=130)
    return dict(zlo=zlo[-1], zhi=zhi[-1], inside=inside)

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("data"); p.add_argument("--mode", required=True, choices=PRESET); p.add_argument("--plot")
    for name in ("fix-every", "accel", "brake", "vmax", "slip", "ev", "min-speed", "acc-err", "end"):
        p.add_argument("--" + name, type=float)
    p.add_argument("--start", type=float, default=0.0)
    p.add_argument("--k", type=float, default=3.0, help="GPS 'accuracy' is statistical; bound = k times it")
    p.add_argument("--q", type=int, default=1, help="faulty fixes tolerated among 2q+1")
    p.add_argument("--max-accuracy", type=float, default=30.0); p.add_argument("--baro-tol", type=float, default=1.0)
    o = p.parse_args(argv)
    for key, val in PRESET[o.mode].items():
        if getattr(o, key) is None: setattr(o, key, val)
    with tempfile.TemporaryDirectory() as tmp:
        folder = o.data
        if folder.endswith(".zip"):
            zipfile.ZipFile(folder).extractall(tmp); folder = tmp
        for k, v in observed(folder).items(): print(f"observed {k}: {v:.1f}")
        return (elevator if o.mode == "elevator" else track)(folder, o)

if __name__ == "__main__":
    main()
