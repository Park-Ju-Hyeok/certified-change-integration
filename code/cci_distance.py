"""Speed log + acceleration limits + measurement error -> guaranteed range of distance travelled.
Usage: python cci_distance.py log.csv   (columns: time [s], speed [m/s]; no header)
       options: --brake 8 --accel 3 --vmax 40 --err 0.3
No outward rounding of floating-point operations."""
import argparse, csv

def _upper(t, hi, lo_slope, hi_slope, cap):
    """Integral of the largest function with slope in [lo_slope, hi_slope], v<=cap, v(t_i)<=hi[i]."""
    n = len(t); u = [min(h, cap) for h in hi]
    for i in range(1, n): u[i] = min(u[i], u[i-1] + hi_slope * (t[i] - t[i-1]))
    for i in range(n-2, -1, -1): u[i] = min(u[i], u[i+1] - lo_slope * (t[i+1] - t[i]))
    total = 0.0
    for i in range(n-1):
        d = t[i+1] - t[i]
        f = lambda s: min(cap, u[i] + hi_slope * s, u[i+1] - lo_slope * (d - s))
        cuts = {0.0, d}
        if hi_slope > lo_slope:
            cuts.add((u[i+1] - u[i] - lo_slope * d) / (hi_slope - lo_slope))
        if hi_slope: cuts.add((cap - u[i]) / hi_slope)
        if lo_slope: cuts.add(d - (u[i+1] - cap) / lo_slope)
        c = sorted(s for s in cuts if 0 <= s <= d)
        y = [f(s) for s in c]               # each breakpoint is evaluated once
        total += sum([(c[j+1] - c[j]) * (y[j] + y[j+1]) / 2 for j in range(len(c) - 1)])
    return total, u

def distance_bounds(t, v, brake=8.0, accel=3.0, vmax=40.0, err=0.0):
    """Returns (minimum distance, maximum distance). ValueError if data contradict the assumptions."""
    if len(t) < 2 or any(b <= a for a, b in zip(t, t[1:])):
        raise ValueError("need at least two strictly increasing times")
    if brake < 0 or accel < 0 or err < 0 or vmax < 0:
        raise ValueError("limits must be non-negative")
    hi, u = _upper(t, [x + err for x in v], -brake, accel, vmax)
    # lower bound: solve the upper-bound problem for w = vmax - v
    w, uw = _upper(t, [vmax - (x - err) for x in v], -accel, brake, vmax)
    for i in range(len(t)):
        if u[i] < vmax - uw[i] - 1e-9:
            raise ValueError(f"data near t={t[i]} contradict the assumed limits or error bound")
    return vmax * (t[-1] - t[0]) - w, hi

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("csv")
    for k, d in (("brake", 8), ("accel", 3), ("vmax", 40), ("err", 0.3)):
        ap.add_argument("--" + k, type=float, default=d)
    a = ap.parse_args()
    rows = [r for r in csv.reader(open(a.csv, encoding="utf-8-sig")) if r]
    t = [float(r[0]) for r in rows]; v = [float(r[1]) for r in rows]
    lo, hi = distance_bounds(t, v, a.brake, a.accel, a.vmax, a.err)
    print(f"distance range: {lo:.1f} m to {hi:.1f} m (centre {(lo+hi)/2:.1f} +/- {(hi-lo)/2:.1f} m)")
