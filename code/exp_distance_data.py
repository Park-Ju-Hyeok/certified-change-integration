"""Synthetic driving model shared by the experiments."""
import random
import numpy as np

def drive(seed):
    r = random.Random(seed); v = 15.; target = 15.; out = []
    for i in range(60001):
        if i % 2000 == 0: target = r.uniform(5, 30)
        if i % 200 == 0: jitter = r.uniform(-1, 1)
        out.append(v); a = max(-6, min(2.5, 0.5*(target - v) + jitter)); v = min(40, max(0, v + a*.01))
    return np.array(out)
