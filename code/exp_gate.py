"""Old rule (use every non-contradicting fix) against the fault-tolerant gate. Fixes every 30 s and every 5 s."""
import numpy as np
from cci_fusion3d import fuse, polytope
from cci_gate import gated_fuse
from exp_fusion3d import sense, D
from exp_robust import build

SCEN = (("10% faulty", dict(bad=.1)), ("30% lost + 10% faulty", dict(bad=.1, lost=.3)), ("30% faulty", dict(bad=.3)),
        ("clean", dict()), ("true position jumps 600 m at 140 s", dict(jump=600)),
        ("all fixes from 150 s offset 600 m (spoof)", dict(spoof=600)))

def run(seed, period=30, lost=0, bad=0, jump=0, spoof=0):
    data = sense(100 + seed); truth = data[7].copy(); r = np.random.default_rng(30_000 + seed)
    if jump: truth[1400:, 0] += jump          # something the motion model knows nothing about
    gps = []
    fixes = data[6]
    if period != 30:
        fixes = []
        for tf in range(period, 300, period):
            rho, a = 5*np.sqrt(r.random()), 2*np.pi*r.random()
            fixes.append((tf, data[7][tf*10] + [rho*np.cos(a), rho*np.sin(a), r.uniform(-10, 10)], 5.0, 10.0))
    for tf, g, rh, rv in fixes:
        if r.random() < lost: continue
        if jump and tf*10 >= 1400: g = g + [jump, 0, 0]
        if spoof and tf >= 150: g = g + [spoof, 0, 0]
        if r.random() < bad:
            d = r.normal(size=3); d /= np.linalg.norm(d); g = g + d*10**r.uniform(np.log10(30), np.log10(3000))
        gps.append((tf, g, rh, rv))
    return data, truth, gps

if __name__ == "__main__":
    for period in (30, 5):
        print(f"-- fix every {period} s")
        for label, kw in SCEN:
            names = ("old", "q=1,m=3", "q=2,m=5")
            miss_n = {x: 0 for x in names}; vol = {x: [] for x in names}; alarms = []; delay = []
            for seed in range(20):
                data, truth, gps = run(seed, period, **kw); S = build(data)
                inc = np.array([S.increments(d) for d in D]); k = np.rint(data[0]/S.dt).astype(int)
                fixes = [(int(round(tf/S.dt)), g, rh, rv) for tf, g, rh, rv in gps]
                for name in names:
                    al = []
                    if name == "old": H = fuse(S, D, gps, vmax=40, rejected=[])
                    else:
                        q, m = (1, 3) if name == "q=1,m=3" else (2, 5)
                        H, log, al = gated_fuse(D, inc, S.dt, fixes, (np.zeros(3), np.full(len(D), .1)), vphys=60, q=q, m=m)
                    miss = np.any(D @ truth.T > H[:, k] + .05, axis=0)
                    if al:
                        miss &= data[0] < al[0]*S.dt
                        if name == "q=1,m=3": alarms.append(seed); delay.append(al[0]*S.dt)
                    miss_n[name] += bool(miss.any()); vol[name].append(polytope(D, H[:, -1]).volume)
            print(f"{label:44s} unflagged violations " + " ".join(f"{x}:{miss_n[x]:2d}/20" for x in names)
                  + " | final m3 " + " ".join(f"{np.median(vol[x]):.3g}" for x in names)
                  + (f" | alarms {len(alarms)}/20 at median {np.median(delay):.0f} s" if alarms else ""), flush=True)
