"""Tests: exactness against a fine-grid LP, containment of the truth, fast method is an outer bound."""
import random
import numpy as np
from scipy.optimize import linprog
from ucc_fusion import Fusion

def grid_lp(v, fixes, sense, q, steps=200, A=3, B=8, V=30, e=.3):
    """Independent check: discretise the speed curve itself (trapezoidal positions)."""
    n = (len(v)-1)*steps + 1; dt = 1.0/steps
    D = (np.eye(n, k=1) - np.eye(n))[:-1]
    def row(k):
        w = np.zeros(n); j = k*steps
        if j: w[:j+1] = dt; w[0] = w[j] = dt/2
        return w
    Aub = [D, -D]; b = [np.full(n-1, A*dt), np.full(n-1, B*dt)]
    for k, g, r in fixes:
        Aub += [row(k)[None], -row(k)[None]]; b += [[g+r], [r-g]]
    bounds = [(0, V)]*n
    for i, y in enumerate(v): bounds[i*steps] = (max(0, y-e), min(V, y+e))
    res = linprog(-sense*row(q), A_ub=np.vstack(Aub), b_ub=np.concatenate(b), bounds=bounds, method="highs")
    assert res.status == 0, res.message
    return -sense*res.fun

def truth(rng, seconds, per=100):
    v = 15.0; out = [v]
    for i in range(seconds*per):
        if i % per == 0: a = rng.uniform(-6, 2.5)
        v = min(30, max(0, v + a/per)); out.append(v)
    s = np.concatenate([[0], np.cumsum((np.array(out[1:]) + out[:-1]) / (2*per))])
    return np.array(out[::per]), s[::per]

if __name__ == "__main__":
    rng = random.Random(3); worst = 0.0; bad = 0
    for _ in range(20):
        v, s = truth(rng, 6); y = [x + rng.uniform(-.3, .3) for x in v]
        fixes = [(k, s[k] + rng.uniform(-1, 1), 1.0) for k in (2, 5)]
        F = Fusion(range(7), y, fixes, 3, 8, 30, .3); fast = F.fast_ranges()
        for q in (3, 6):
            lo, hi = F.position_range(q)
            worst = max(worst, abs(lo - grid_lp(y, fixes, -1, q)), abs(hi - grid_lp(y, fixes, +1, q)))
            bad += not (lo-1e-5 <= s[q] <= hi+1e-5)
            bad += not (fast[q][0] <= lo+1e-5 and fast[q][1] >= hi-1e-5)
    print(f"exact solver vs grid LP, max difference: {worst:.4f} m")
    print(f"containment / outer-bound violations: {bad}")
    ok = worst < .02 and bad == 0
    print("ALL TESTS PASSED" if ok else "SOME TEST FAILED"); raise SystemExit(int(not ok))
