"""Slope-certified adaptive integration (research prototype).
No outward rounding, so the bounds are not computer-assisted proofs."""
import heapq, math

class D:
    """(value interval v, derivative / generalized-gradient interval d)"""
    __slots__ = ('v', 'd')
    def __init__(s, v, d=(0.0, 0.0)): s.v, s.d = v, d
    @staticmethod
    def of(o): return o if isinstance(o, D) else D((o, o))
    def __add__(s, o): o = D.of(o); return D(add(s.v, o.v), add(s.d, o.d))
    __radd__ = __add__
    def __neg__(s): return D(neg(s.v), neg(s.d))
    def __sub__(s, o): return s + (-D.of(o))
    def __rsub__(s, o): return D.of(o) - s
    def __mul__(s, o):
        o = D.of(o); return D(mul(s.v, o.v), add(mul(s.d, o.v), mul(s.v, o.d)))
    __rmul__ = __mul__

def add(a, b): return (a[0] + b[0], a[1] + b[1])
def neg(a): return (-a[1], -a[0])
def mul(a, b):
    a0, a1 = a; b0, b1 = b
    p = a0 * b0; q = a0 * b1; r = a1 * b0; s = a1 * b1
    return (min(p, q, r, s), max(p, q, r, s))

def isin(a):
    lo, hi = a
    if hi - lo >= 2 * math.pi: return (-1.0, 1.0)
    vals = [math.sin(lo), math.sin(hi)]
    k = math.ceil((lo - math.pi / 2) / math.pi)
    while math.pi / 2 + k * math.pi <= hi:
        vals.append(1.0 if k % 2 == 0 else -1.0); k += 1
    return (min(vals), max(vals))

def sqr(x):
    """Separate square: the interval product z*z would include negative values."""
    if not isinstance(x, D): return x * x
    lo, hi = x.v
    low = 0.0 if lo <= 0 <= hi else min(lo * lo, hi * hi)
    return D((low, max(lo * lo, hi * hi)), mul((2 * lo, 2 * hi), x.d))

def sin(x):
    if not isinstance(x, D): return math.sin(x)
    c = isin(add(x.v, (math.pi / 2, math.pi / 2)))
    return D(isin(x.v), mul(c, x.d))

def exp(x):
    if not isinstance(x, D): return math.exp(x)
    v = (math.exp(x.v[0]), math.exp(x.v[1])); return D(v, mul(v, x.d))

def absv(x):
    if not isinstance(x, D): return abs(x)
    lo, hi = x.v
    if lo >= 0: return x
    if hi <= 0: return -x
    return D((0.0, max(-lo, hi)), mul((-1.0, 1.0), x.d))

def enclose(f, a, b, fa, fb):
    """(centre, half-width) of the integral over [a,b] from a slope certificate [m, M]."""
    d = b - a
    m, M = f(D((a, b), (1.0, 1.0))).d
    c, K = (m + M) / 2, (M - m) / 2
    trap = d * (fa + fb) / 2
    if K == 0: return trap, 0.0
    s = fb - fa - c * d
    return trap, max(0.0, (K * d - s) * (K * d + s) / (4 * K))

def integrate(f, a, b, eps, max_eval=2_000_000):
    """Returns (estimate, error bound, number of function evaluations, target reached)."""
    fa, fb = f(a), f(b)
    q, w = enclose(f, a, b, fa, fb)
    heap = [(-w, a, b, fa, fb, q)]
    total, n = w, 2
    while total > eps and n < max_eval:
        nw, l, r, fl, fr, _ = heapq.heappop(heap)
        mid = (l + r) / 2; fm = f(mid); n += 1
        total += nw
        for x0, x1, y0, y1 in ((l, mid, fl, fm), (mid, r, fm, fr)):
            q, w = enclose(f, x0, x1, y0, y1)
            total += w
            heapq.heappush(heap, (-w, x0, x1, y0, y1, q))
    value = math.fsum(h[5] for h in heap)
    bound = math.fsum(-h[0] for h in heap)
    return value, bound, n, bound <= eps
