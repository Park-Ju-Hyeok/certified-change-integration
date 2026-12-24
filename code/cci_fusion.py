"""Speed log + position fixes (along-track) -> guaranteed range of position (research prototype).

Model: 0 <= v <= vmax, -brake <= dv/dt <= accel, |v(t_i) - speed_i| <= err,
|s(t_k) - fix_k| <= radius_k, s(t_0) = 0.  Positions are distances along the path.

Given the node speeds, the displacement on a segment can be any value in [low(v0,v1), high(v0,v1)],
with `high` concave and `low` convex.  So the exact problem is a finite convex program.  It is solved
by cutting planes: every LP is a relaxation, hence its value bounds the truth from outside
(up to LP solver and rounding tolerances; no outward rounding)."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

def _envelope(v0, v1, d, accel, brake, cap, upper):
    """Integral of the extreme speed curve between two node speeds, and its gradient in (v0, v1)."""
    # three lines c + m*s: a constant, one anchored at v0, one anchored at v1
    if upper:   # min(cap, v0 + accel*s, v1 + brake*(d-s))
        c0, c1, m1, c2, m2 = cap, v0, accel, v1 + brake*d, -brake
    else:       # max(0, v0 - brake*s, v1 - accel*(d-s))
        c0, c1, m1, c2, m2 = 0.0, v0, -brake, v1 - accel*d, accel
    cuts = [0.0, d]
    if m1 != 0.0:
        s = (c1 - c0) / (0.0 - m1)
        if 0 < s < d and s not in cuts: cuts.append(s)
    if m2 != 0.0:
        s = (c2 - c0) / (0.0 - m2)
        if 0 < s < d and s not in cuts: cuts.append(s)
    if m1 != m2:
        s = (c2 - c1) / (m1 - m2)
        if 0 < s < d and s not in cuts: cuts.append(s)
    cuts.sort(); area = 0.0; g0 = g1 = 0.0
    a = cuts[0]
    for b in cuts[1:]:
        s = (a + b) / 2; w = b - a
        best = c0 + 0.0*s; who = 0; p = c1 + m1*s; q = c2 + m2*s
        if upper:
            if p < best: best, who = p, 1
            if q < best: best, who = q, 2
        else:
            if p > best: best, who = p, 1
            if q > best: best, who = q, 2
        area += best * w
        if who == 1: g0 += w
        elif who == 2: g1 += w
        a = b
    return area, [g0, g1]

class Fusion:
    def __init__(self, t, speed, fixes=(), accel=3.0, brake=8.0, vmax=40.0, err=0.3):
        """t: node times; speed: reading or None per node; fixes: (node index, position, radius)."""
        self.t = list(map(float, t)); self.n = len(self.t)
        self.d = [b - a for a, b in zip(self.t, self.t[1:])]
        if self.n < 2 or min(self.d) <= 0: raise ValueError("times must be strictly increasing")
        self.par = (accel, brake, vmax)
        self.vb = [(0.0, vmax) if y is None else (max(0.0, y - err), min(vmax, y + err)) for y in speed]
        if any(a > b for a, b in self.vb): raise ValueError("a speed reading contradicts the limits")
        self.sb = [[-np.inf, np.inf] for _ in range(self.n)]; self.sb[0] = [0.0, 0.0]
        for k, g, r in fixes:
            self.sb[k] = [max(self.sb[k][0], g - r), min(self.sb[k][1], g + r)]
        if any(a > b for a, b in self.sb): raise ValueError("position fixes contradict each other")
        self.cuts = []   # (segment, sign, g0, g1, rhs): sign*D - g0*v0 - g1*v1 <= rhs
        for i in range(self.n - 1):
            w0 = sum(self.vb[i]) / 2; w1 = sum(self.vb[i+1]) / 2
            for upper in (True, False): self._cut(i, w0, w1, upper)

    def _cut(self, i, w0, w1, upper):
        val, (g0, g1) = _envelope(w0, w1, self.d[i], *self.par, upper)
        sg = 1.0 if upper else -1.0
        self.cuts.append((i, sg, sg*g0, sg*g1, sg*(val - g0*w0 - g1*w1)))

    def _solve(self, k, sense, tol=1e-6, max_iter=60):
        """sense=+1: largest s(t_k), -1: smallest.  Variables: v (n), s (n)."""
        n = self.n; accel, brake, _ = self.par
        bounds = self.vb + [(None if np.isinf(a) else a, None if np.isinf(b) else b) for a, b in self.sb]
        obj = np.zeros(2*n); obj[n + k] = -sense
        rows, cols, val, rhs = [], [], [], []
        def add(entries, r):
            for c, x in entries: rows.append(len(rhs)); cols.append(c); val.append(x)
            rhs.append(r)
        for i, d in enumerate(self.d):            # acceleration limits: built once
            add([(i+1, 1), (i, -1)], accel*d); add([(i, 1), (i+1, -1)], brake*d)
        done = 0
        for _ in range(max_iter):
            for i, sg, g0, g1, r in self.cuts[done:]:    # only the cuts that are new
                row = len(rhs); rows += (row, row, row, row); cols += (n+i+1, n+i, i, i+1)
                val += (sg, -sg, -g0, -g1); rhs.append(r)
            done = len(self.cuts)
            res = linprog(obj, A_ub=csr_matrix((val, (rows, cols)), shape=(len(rhs), 2*n)),
                          b_ub=rhs, bounds=bounds, method="highs")
            if res.status == 2: raise ValueError("data contradict the assumed limits")
            if res.status != 0: raise RuntimeError(res.message)
            x = res.x.tolist(); v, s = x[:n], x[n:]; worst = 0.0
            for i, d in enumerate(self.d):
                D = s[i+1] - s[i]
                for upper in (True, False):
                    h = _envelope(v[i], v[i+1], d, *self.par, upper)[0]
                    gap = D - h if upper else h - D
                    if gap > tol: self._cut(i, v[i], v[i+1], upper); worst = max(worst, gap)
            if worst <= tol: break
        return sense * -res.fun      # outer bound even if max_iter was reached

    def position_range(self, k):
        return self._solve(k, -1), self._solve(k, +1)

    def fast_ranges(self):
        """O(n) sound but not exact: propagate intervals forward and backward."""
        seg = []
        for i, d in enumerate(self.d):
            (a0, b0), (a1, b1) = self.vb[i], self.vb[i+1]
            seg.append((_envelope(a0, a1, d, *self.par, False)[0], _envelope(b0, b1, d, *self.par, True)[0]))
        S = [list(x) for x in self.sb]
        for i, (lo, hi) in enumerate(seg):
            S[i+1] = [max(S[i+1][0], S[i][0] + lo), min(S[i+1][1], S[i][1] + hi)]
        for i in range(self.n - 2, -1, -1):
            lo, hi = seg[i]
            S[i] = [max(S[i][0], S[i+1][0] - hi), min(S[i][1], S[i+1][1] - lo)]
        if any(a > b + 1e-9 for a, b in S): raise ValueError("data contradict the assumed limits")
        return S
