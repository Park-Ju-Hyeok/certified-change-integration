"""Table: guaranteed distance ranges on 100 simulated 600 s trips (synthetic data, not real driving)."""
import random
import numpy as np
from ucc_distance import distance_bounds

def drive(seed):
    r = random.Random(seed); v = 15.; target = 15.; out = []
    for i in range(60001):
        if i % 2000 == 0: target = r.uniform(5, 30)
        if i % 200 == 0: jitter = r.uniform(-1, 1)
        out.append(v); a = max(-6, min(2.5, 0.5*(target - v) + jitter)); v = min(40, max(0, v + a*.01))
    return np.array(out)

trips = [drive(s) for s in range(100)]
for sec in (0.1, 0.5, 1, 5, 10):
    step = int(round(sec*100)); half = []; dist = []; centre = []; trap = []; miss = 0; r = random.Random(7)
    for v in trips:
        true = (v.sum() - (v[0] + v[-1])/2) * .01
        idx = range(0, 60001, step); t = [i*.01 for i in idx]
        y = [v[i] + r.uniform(-.3, .3) for i in idx]
        lo, hi = distance_bounds(t, y, 8, 3, 40, .3)
        miss += not (lo - .5 <= true <= hi + .5)
        half.append((hi-lo)/2); dist.append(true)
        centre.append(abs((lo+hi)/2 - true)/true*100); trap.append(abs(np.trapezoid(y, t) - true)/true*100)
    print(f"interval={sec:>4}s half_width={np.median(half):6.0f}m distance={np.median(dist):6.0f}m "
          f"centre_err={np.median(centre):.3f}% trapezoid_err={np.median(trap):.3f}% outside={miss}")
