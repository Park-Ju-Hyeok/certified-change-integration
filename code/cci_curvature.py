"""Curvature-certified adaptive integration (research prototype, no outward rounding). Needs cci_engine.py."""
import heapq, math
import cci_engine as e1
from cci_engine import add, neg, mul, isin

ALL = (-math.inf, math.inf)

class J:
    """Intervals for the value, first derivative and second derivative"""
    __slots__ = ('v', 'd', 'dd')
    def __init__(s, v, d=(0., 0.), dd=(0., 0.)): s.v, s.d, s.dd = v, d, dd
    @staticmethod
    def of(o): return o if isinstance(o, J) else J((o, o))
    def __add__(s, o): o = J.of(o); return J(add(s.v, o.v), add(s.d, o.d), add(s.dd, o.dd))
    __radd__ = __add__
    def __neg__(s): return J(neg(s.v), neg(s.d), neg(s.dd))
    def __sub__(s, o): return s + (-J.of(o))
    def __rsub__(s, o): return J.of(o) - s
    def __mul__(s, o):
        o = J.of(o)
        cross = mul(s.d, o.d)
        return J(mul(s.v, o.v), add(mul(s.d, o.v), mul(s.v, o.d)),
                 add(add(mul(s.dd, o.v), mul(s.v, o.dd)), add(cross, cross)))
    __rmul__ = __mul__

def chain(u, v, g1, g2):
    """h=g(u): h' = g'u',  h'' = g''u'^2 + g'u''"""
    lo, hi = u.d
    sq = (0. if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi))
    return J(v, mul(g1, u.d), add(mul(g2, sq), mul(g1, u.dd)))

def sin(x):
    if not isinstance(x, J): return math.sin(x)
    s = isin(x.v); c = isin(add(x.v, (math.pi/2, math.pi/2)))
    return chain(x, s, c, neg(s))

def exp(x):
    if not isinstance(x, J): return math.exp(x)
    v = (math.exp(x.v[0]), math.exp(x.v[1])); return chain(x, v, v, v)

def sqr(x):
    if not isinstance(x, J): return x * x
    lo, hi = x.v
    v = (0. if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi))
    return chain(x, v, (2*lo, 2*hi), (2., 2.))

def absv(x):
    if not isinstance(x, J): return abs(x)
    lo, hi = x.v
    if lo >= 0: return x
    if hi <= 0: return -x
    # a kink may be present: give up the curvature certificate
    return J((0., max(-lo, hi)), mul((-1., 1.), x.d), ALL)

def curvature_cell(h, f0, f1, f2, m, M):
    """(centre, half-width) from three points on [-h,h] and f'' in [m,M]. Raises if inconsistent."""
    c, K = (m + M) / 2, (M - m) / 2
    T = h * (f0 + 2*f1 + f2) / 2
    delta = (f0 - 2*f1 + f2) - c*h*h
    noise = 1e-13 * (abs(f0) + 2*abs(f1) + abs(f2) + abs(c)*h*h)
    if abs(delta) > K*h*h + noise: raise ValueError("certificate contradicts the data")
    if K == 0: return T - c*h**3/6, 0.
    delta = max(-K*h*h, min(K*h*h, delta))
    rho = delta / (2*K)
    p = math.sqrt(max(0., h*h/2 - rho)); q = math.sqrt(max(0., h*h/2 + rho))
    mid = T - c*h**3/6 - h*delta/2 + K*(q**3 - p**3)/3
    return mid, max(0., K*(h**3 - p**3 - q**3)/3)

def cell(f, a, b, fa, fm, fb):
    jet = f(J((a, b), (1., 1.)))
    h = (b - a) / 2
    lo, hi = -math.inf, math.inf
    if all(map(math.isfinite, jet.dd)):
        v, w = curvature_cell(h, fa, fm, fb, *jet.dd)
        lo, hi = v - w, v + w
    # intersect with the slope certificate (two half-intervals)
    c, K = sum(jet.d)/2, (jet.d[1] - jet.d[0])/2
    sv = sw = 0.
    for y0, y1 in ((fa, fm), (fm, fb)):
        s = y1 - y0 - c*h
        sv += h*(y0 + y1)/2
        if K: sw += max(0., (K*h - s)*(K*h + s)/(4*K))
    lo, hi = max(lo, sv - sw), min(hi, sv + sw)
    return (lo + hi)/2, max(0., (hi - lo)/2)

def integrate(f, a, b, eps, max_eval=2_000_000):
    """Returns (estimate, half-width, number of function evaluations, target reached)."""
    fa, fm, fb = f(a), f((a+b)/2), f(b)
    q, w = cell(f, a, b, fa, fm, fb)
    heap = [(-w, a, b, fa, fm, fb, q)]
    total, n = w, 3
    while total > eps and n < max_eval:
        nw, l, r, fl, fc, fr, _ = heapq.heappop(heap)
        c = (l + r)/2; total += nw
        for x0, x1, y0, y2 in ((l, c, fl, fc), (c, r, fc, fr)):
            y1 = f((x0 + x1)/2); n += 1
            q, w = cell(f, x0, x1, y0, y1, y2)
            total += w
            heapq.heappush(heap, (-w, x0, x1, y0, y1, y2, q))
    val = math.fsum(t[6] for t in heap); bound = math.fsum(-t[0] for t in heap)
    return val, bound, n, bound <= eps
