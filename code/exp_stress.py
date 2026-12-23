"""Containment under stress, and the margins needed."""
import numpy as np
from stress_sim import trip, evaluate, tolerant_margins, EV, ETH, ALL

deg = np.radians
def summary(results):
    ok = [r for r in results if not r[0]]
    return (f"rejected={len(results)-len(ok):3d}/{len(results)} instants_inside={100*np.mean([r[1] for r in ok]):6.2f}% "
            f"trips_always_inside={sum(r[2] for r in ok):3d}/{len(ok)} median_area={np.median([r[3] for r in ok]):9.0f}m2") if ok else "all rejected"

RUNS = {60: 200, 300: 40}
print("PART 1: nominal limits ev=0.3 m/s, eth=2 deg, yaw=0.5 rad/s")
store = {}
for sec, num in RUNS.items():
    for name, eff in [("none", ())] + [(e, (e,)) for e in ALL] + [("all", ALL)]:
        data = [trip(s, sec, eff) for s in range(num)]
        if name == "all": store[sec] = data
        print(f"{sec:3d}s {name:8s} {summary([evaluate(d, EV, ETH) for d in data])}", flush=True)

print("PART 2: fixed margins, all four effects together (empirical: these trips only)")
for sec, data in store.items():
    for ev, yaw in ((0.3, 0.5), (0.45, 0.65)):    # 0.65 is a tested value, not a proven cover
        for e in (2, 3, 4, 5, 6, 8):
            res = [evaluate(d, ev, deg(e), yaw) for d in data]
            print(f"{sec:3d}s ev={ev:4.2f} eth={e:2d}deg yaw={yaw} {summary(res)}", flush=True)
            if not any(r[0] for r in res) and all(r[2] for r in res): break

print("PART 3: margins that cover every injected error by construction: ev=0.45, yaw=0.75")
for sec, data in store.items():
    t = data[0][0]
    fixed = deg(3 + 3 + 0.05*sec)                 # outlier + slip + final drift
    growing = deg(3 + 3) + deg(0.05)*t            # drift bound grows with time
    for label, eth in (("fixed", fixed), ("growing", growing)):
        print(f"{sec:3d}s {label:8s} {summary([evaluate(d, 0.45, eth, 0.75) for d in data])}", flush=True)

print("PART 4: fault-tolerant heuristic, FAILED approach kept for the record (widen locally on contradiction), eth=2 deg, yaw=0.5")
for sec, data in store.items():
    res, frac, none = [], [], 0
    for d in data:
        out = tolerant_margins(d, EV, ETH, 0.5)
        if out is None: none += 1; continue
        ev, eth, flagged = out
        res.append(evaluate(d, ev, eth, 0.5)); frac.append(flagged)
    print(f"{sec:3d}s no_answer={none}/{len(data)} flagged_time={100*np.mean(frac):5.1f}% {summary(res)}")

print("PART 5: position fixes every 30 s (error <= 5 m, none at the final instant), all four effects, 300 s")
def with_fixes(seed, data):
    r = np.random.default_rng(10_000 + seed); x, y = data[3], data[4]; out = {}
    for s in range(30, 300, 30):
        rho, ang = 5*np.sqrt(r.random()), 2*np.pi*r.random()
        out[s*10] = (x[s*100] + rho*np.cos(ang), y[s*100] + rho*np.sin(ang), 5.0)
    return out
data = store[300]; t = data[0][0]
for label, ev, eth, yaw in (("nominal", 0.3, deg(2), 0.5), ("tested", 0.45, deg(3), 0.65),
                            ("covering", 0.45, deg(6) + deg(0.05)*t, 0.75)):
    for fx in (False, True):
        res = [evaluate(d, ev, eth, yaw, with_fixes(s, d) if fx else None) for s, d in enumerate(data)]
        print(f"{label:8s} fixes={str(fx):5s} {summary(res)}", flush=True)
