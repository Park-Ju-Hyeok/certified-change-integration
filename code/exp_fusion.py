"""Effect of position fixes on simulated 600 s trips (synthetic data), and detection of a faulty fix."""
import random, time
import numpy as np
from ucc_fusion import Fusion
from exp_distance_data import drive

R, E = 5.0, 0.3
def data(seed):
    r = random.Random(seed); v = drive(seed)
    s = np.concatenate([[0], np.cumsum((v[1:] + v[:-1]) * .005)])
    y = [v[i] + r.uniform(-E, E) for i in range(0, 60001, 100)]
    return r, y, s[::100]

def make(y, s, period, r, shift=0.0, bad=None):
    fixes = [] if period is None else [(k, s[k] + r.uniform(-R, R) + (shift if k == bad else 0), R)
                                       for k in range(period, 601, period)]
    return Fusion(range(601), y, fixes, 3, 8, 40, E)

print("position half-width at t=330 s (middle of a gap when fixes are every 60 s)")
for period in (None, 60, 20):
    ex, fa, out = [], [], 0
    for seed in range(10):
        r, y, s = data(seed); F = make(y, s, period, r)
        lo, hi = F.position_range(330); a, b = F.fast_ranges()[330]
        ex.append((hi-lo)/2); fa.append((b-a)/2); out += not lo-.5 <= s[330] <= hi+.5
    print(f"fix period={str(period):>4}s exact={np.median(ex):7.1f}m fast={np.median(fa):7.1f}m outside={out}/10")

print("faulty fix at t=300 s (fix period 60 s): fraction of trips flagged by the fast check")
for shift in (20, 50, 100, 200):
    hit = 0
    for seed in range(100):
        r, y, s = data(seed)
        try: make(y, s, 60, r, shift, bad=300).fast_ranges()
        except ValueError: hit += 1
    print(f"offset={shift:4d}m flagged={hit}/100")

print("speed dropout from t=301 s to 359 s (fixes every 60 s), position half-width at t=330 s")
ex, fa, out = [], [], 0
for seed in range(10):
    r, y, s = data(seed)
    y = [None if 300 < i < 360 else x for i, x in enumerate(y)]
    F = make(y, s, 60, r)
    lo, hi = F.position_range(330); a, b = F.fast_ranges()[330]
    ex.append((hi-lo)/2); fa.append((b-a)/2); out += not lo-.5 <= s[330] <= hi+.5
print(f"exact={np.median(ex):7.1f}m fast={np.median(fa):7.1f}m largest_fast_minus_exact={max(f-e for f, e in zip(fa, ex)):.1f}m outside={out}/10")

r, y, s = data(0); F = make(y, s, 60, r)
t0 = time.perf_counter(); F.fast_ranges(); t1 = time.perf_counter(); F.position_range(330); t2 = time.perf_counter()
print(f"run time, 600 nodes: fast (all nodes) {1000*(t1-t0):.0f} ms, exact (one node) {t2-t1:.2f} s")
