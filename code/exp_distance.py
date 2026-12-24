"""Table: guaranteed distance ranges on 100 simulated 600 s trips (synthetic data, not real driving)."""
import random
import numpy as np
from cci_distance import distance_bounds
from exp_distance_data import drive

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
