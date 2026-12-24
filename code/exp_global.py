"""Table: panel-by-panel vs global enclosure for sin(10x), orders n=1..4; check against the n=2 closed form."""
import math
import numpy as np
import cci_general as G, cci_curvature as C
from cci_engine import isin

def bounds(x, n):
    lo, hi = [], []
    for u, v in zip(x, x[1:]):
        s = isin((10*u + n*math.pi/2, 10*v + n*math.pi/2))
        lo.append(10**n * s[0]); hi.append(10**n * s[1])
    return np.array(lo), np.array(hi)

y = [.1, .45, .2]
a, b = G.enclosure([0, .5, 1], y, 2, [-6, -6], [2, 2], grid=400)
mid, W = C.curvature_cell(.5, *y, -6, 2)
print(f"n=2 general [{a:.7f}, {b:.7f}]  closed form [{mid-W:.7f}, {mid+W:.7f}]")

exact = (1 - math.cos(10)) / 10
for n in (1, 2, 3, 4):
    for N in (12, 24):
        x = np.linspace(0, 1, N+1); f = np.sin(10*x); lo, hi = bounds(x, n)
        g = G.enclosure(x, f, n, lo, hi)
        pl = ph = 0.0
        for i in range(0, N, n):
            a, b = G.enclosure(x[i:i+n+1], f[i:i+n+1], n, lo[i:i+n], hi[i:i+n]); pl += a; ph += b
        print(f"n={n} N={N} panelwise={(ph-pl)/2:.3e} global={(g[1]-g[0])/2:.3e} contains_exact={bool(g[0]-1e-12 <= exact <= g[1]+1e-12)}")
