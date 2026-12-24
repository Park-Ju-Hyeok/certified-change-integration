"""Rounding-free integral enclosure from node values and first-derivative bounds (first order only).

Every input float is taken as the exact rational it stores, all arithmetic is exact (fractions), and only
the final two numbers are rounded, outward. This removes floating-point error of THIS computation only: it
does not check that the node values or derivative bounds are true."""
import math
from fractions import Fraction as F

def _down(q):
    f = float(q)
    return math.nextafter(f, -math.inf) if F(f) > q else f

def _up(q):
    f = float(q)
    return math.nextafter(f, math.inf) if F(f) < q else f

def enclosure(x, y, lo, hi, y_err=0.0):
    """y within +-y_err of f(x); lo[i] <= f' <= hi[i] on [x[i], x[i+1]]. Returns (lower, upper)."""
    total_lo = total_hi = F(0); e = F(y_err)
    for i in range(len(x) - 1):
        h = F(x[i+1]) - F(x[i]); a, b = F(y[i]), F(y[i+1]); L, U = F(lo[i]), F(hi[i])
        if h <= 0 or L > U: raise ValueError("bad cell")
        if not L*h - 2*e <= b - a <= U*h + 2*e: raise ValueError("data contradict the derivative bounds")
        def area(y0, y1, up, down):
            # integral of min(y0 + up*s, y1 - down*(h - s)); the lower envelope uses the mirrored call
            if up == down: return min(y0, y1 - down*h)*h + up*h*h/2
            s = min(max((y1 - down*h - y0)/(up - down), F(0)), h)
            return y0*s + up*s*s/2 + (y1 - down*h)*(h - s) + down*(h*h - s*s)/2
        total_hi += area(a + e, b + e, U, L)
        total_lo -= area(e - a, e - b, -L, -U)
    return _down(total_lo), _up(total_hi)
