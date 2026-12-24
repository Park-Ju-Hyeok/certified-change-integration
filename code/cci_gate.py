"""GPS gate that tolerates faulty fixes. Causal (only past data).

ASSUMED: among any `m` consecutive fixes at most `q` are faulty, and the motion bounds are true. Each recent fix,
carried forward by the measured motion, bounds the position. In every direction the (q+1)-th tightest of these
bounds is used: at least one of the q+1 tightest comes from a good fix, so it cannot cut off the truth.
No single fix can therefore shrink the set (for q >= 1).

Fixes beyond the physical top speed are discarded ('fake'). If `run` fixes in a row miss the predicted set but
are physically consistent with each other, the motion bounds are suspected to be violated: alarm and restart
from them ('reset'). Consistently wrong fixes (spoofing) look the same as that, so after an alarm the output
is NOT guaranteed."""
import numpy as np
from scipy.optimize import linprog

def feasible(dirs, h):
    """True if {x : dirs x <= h} has an interior (dirs in 2-D or 3-D)."""
    d = dirs.shape[1]
    res = linprog(np.r_[np.zeros(d), -1], A_ub=np.c_[dirs, np.linalg.norm(dirs, axis=1)], b_ub=h,
                  bounds=[(None, None)]*d + [(0, None)], method="highs")
    return res.status == 0 and res.x[d] > 1e-9

def fix_error(dirs, rh, rv=0.0):
    h = rh*np.linalg.norm(dirs[:, :2], axis=1)
    return h + rv*np.abs(dirs[:, 2]) if dirs.shape[1] == 3 else h

def gated_fuse(dirs, inc, dt, fixes, start, vphys, q=1, m=3, run=3):
    """inc: [direction, cell] motion support. start = (position, support of its error), trusted.
    fixes = [(cell boundary k, g, rh, rv)] sorted by k. Returns (H[direction, boundary], log, alarm cells)."""
    n = inc.shape[1]; cum = np.c_[np.zeros(len(dirs)), np.cumsum(inc, axis=1)]
    H = np.empty((len(dirs), n + 1)); H[:, 0] = dirs @ start[0] + start[1]
    window, outside, log, alarms = [], [], [], []; last = (0, start[0], start[1]); prev = 0
    def advance(a, b):
        if b > a: H[:, a+1:b+1] = H[:, a:a+1] + cum[:, a+1:b+1] - cum[:, a:a+1]
    def reachable(i, j):
        return np.linalg.norm(j[1] - i[1]) <= vphys*(j[0] - i[0])*dt + i[2].max() + j[2].max()
    def vote(items, k):          # (q+1)-th smallest carried bound in each direction
        if len(items) <= q: return np.full(len(dirs), np.inf)
        return np.sort([dirs @ g + e + cum[:, k] - cum[:, j] for j, g, e in items], axis=0)[q]
    for k, g, rh, rv in fixes:
        if not 0 < k <= n: continue
        advance(prev, k); prev = k
        new = (k, g, fix_error(dirs, rh, rv))
        if not reachable(last, new) and not (outside and reachable(outside[-1], new)):
            log.append((k, "fake")); continue
        if not feasible(dirs, np.minimum(H[:, k], dirs @ g + new[2])):
            outside = (outside + [new])[-run:]
            if len(outside) == run and all(reachable(a, b) for a, b in zip(outside, outside[1:])):
                window = outside[-m:]; outside = []; last = new
                restart = vote(window, k)
                H[:, k] = restart if np.isfinite(restart).all() else dirs @ g + new[2]
                log.append((k, "reset")); alarms.append(k)
            else: log.append((k, "outside"))
            continue
        outside = []; last = new; window = (window + [new])[-m:]
        cut = np.minimum(H[:, k], vote(window, k))
        if feasible(dirs, cut): H[:, k] = cut; log.append((k, "used"))
        else: log.append((k, "conflict"))       # more than q faulty in the window
    advance(prev, n)
    return H, log, alarms
