"""Global integral enclosure from n-th changes and an n-th derivative certificate (prototype, no outward rounding).

The LP only *proposes* the multiplier lambda. Both bounds are re-evaluated at that lambda, so by weak duality
the enclosure stays valid (up to rounding) even if lambda is not optimal."""
from math import factorial
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import linprog

def base_weights(x, n):
    """Quadrature weights exact for polynomials of degree n-1"""
    w = np.zeros(len(x)); i = 0; step = max(1, n - 1)
    while i < len(x) - 1:
        end = min(i + step, len(x) - 1)
        s = min(i, len(x) - n)
        idx = np.arange(s, s + n)
        z = (x[idx] - x[i]) / (x[end] - x[i]); L = x[end] - x[i]
        V = np.vander(z, n, increasing=True).T
        mom = np.array([L / (k + 1) for k in range(n)])
        w[idx] += np.linalg.solve(V, mom); i = end
    return w

def kernels(x, y, n):
    """Polynomial coefficients of P and M_j in the local coordinate s in [0,1] of each subinterval."""
    w = base_weights(x, n); N = len(x) - 1; m = len(x) - n
    splines = [BSpline.basis_element(x[j:j+n+1], extrapolate=False) for j in range(m)]
    dd = np.array(y, float); 
    for k in range(1, n + 1): dd = (dd[1:] - dd[:-1]) / (x[k:] - x[:-k])
    s = (1 - np.cos(np.pi * (np.arange(n + 1) + .5) / (n + 1))) / 2
    V = np.vander(s, n + 1, increasing=True)
    P, M = [], []
    for i in range(N):
        t = x[i] + s * (x[i+1] - x[i])
        tp = np.where(x[None, :] > t[:, None], x[None, :] - t[:, None], 0.) ** (n - 1)
        if n == 1: tp = (x[None, :] > t[:, None]).astype(float)
        p = (x[-1] - t) ** n / factorial(n) - tp @ w / factorial(n - 1)
        # M_j: ∫ f^(n) M_j = f[x_j..x_{j+n}]
        mm = np.zeros((n + 1, m))
        for j in range(max(0, i - n + 1), min(m, i + 1)):
            mm[:, j] = np.nan_to_num(splines[j](t)) * n / (x[j+n] - x[j]) / factorial(n)
        P.append(np.linalg.solve(V, p)); M.append(np.linalg.solve(V, mm))
    return w @ y, dd, P, M

def int_poly(c):      return sum(ci / (k + 1) for k, ci in enumerate(c))
def int_abs(c):
    """Integral of |polynomial| over [0,1], split at the roots"""
    c = np.asarray(c, float); scale = np.max(np.abs(c))
    if scale == 0: return 0.
    d = c.copy()
    while len(d) > 1 and abs(d[-1]) < 1e-14 * scale: d = d[:-1]
    r = np.roots(d[::-1]) if len(d) > 1 else []
    cuts = sorted([0., 1.] + [z.real for z in r if 0 < z.real < 1])
    F = lambda u: sum(ci * u**(k+1) / (k+1) for k, ci in enumerate(c))
    return sum(abs(F(b) - F(a)) for a, b in zip(cuts, cuts[1:]))

def check_consistency(delta, M, K, h, grid):
    """If some lambda has |lambda.delta| > integral K|lambda.M|, no such f exists.
    The LP proposes lambda; the verdict is re-checked by polynomial integration.
    (No exception does NOT prove that the data are consistent.)"""
    n = M[0].shape[0] - 1; N, m = len(h), len(delta)
    s = (np.arange(grid) + .5) / grid; V = np.vander(s, n + 1, increasing=True)
    A = np.vstack([V @ M[i] for i in range(N)])
    wt = np.concatenate([np.full(grid, K[i] * h[i] / grid) for i in range(N)])
    scale = np.maximum(np.abs(A).max(axis=0), 1e-300); A = A / scale
    G = len(wt); I = np.eye(G)
    res = linprog(np.concatenate([delta / scale, wt]), A_ub=np.block([[A, -I], [-A, -I]]),
                  b_ub=np.zeros(2 * G), bounds=[(-1, 1)] * m + [(0, None)] * G, method="highs")
    if res.status != 0: return
    lam = res.x[:m] / scale
    cost = sum(K[i] * h[i] * int_abs(M[i] @ lam) for i in range(N))
    if lam @ delta + cost < -1e-9 * (np.abs(lam) @ np.abs(delta) + cost):
        raise ValueError("data contradict the derivative certificate")

def enclosure(x, y, n, lo_n, hi_n, grid=60):
    """x: increasing nodes, y: values, [lo_n[i], hi_n[i]]: range of f^(n) on subinterval i"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    a0, L0 = x[0], x[-1] - x[0]
    x = (x - a0) / L0                      # normalise to [0,1]
    lo_n, hi_n = np.asarray(lo_n) * L0**n, np.asarray(hi_n) * L0**n
    Q, dd, P, M = kernels(x, y, n)
    c, K, h = (lo_n + hi_n) / 2, (hi_n - lo_n) / 2, np.diff(x)
    N, m = len(h), len(dd)
    center = Q + sum(c[i] * h[i] * int_poly(P[i]) for i in range(N))
    delta = dd - sum(c[i] * h[i] * np.array([int_poly(M[i][:, j]) for j in range(m)]) for i in range(N))

    check_consistency(delta, M, K, h, grid)

    # propose lambda: min  lambda.delta + sum K|P - M.lambda|  (midpoint-grid LP)
    s = (np.arange(grid) + .5) / grid; V = np.vander(s, n + 1, increasing=True)
    A = np.vstack([V @ M[i] for i in range(N)]); p = np.concatenate([V @ P[i] for i in range(N)])
    wt = np.concatenate([np.full(grid, K[i] * h[i] / grid) for i in range(N)])
    scale = np.maximum(np.abs(A).max(axis=0), 1e-300); A = A / scale
    def dual(sign):   # sign=+1: upper bound, -1: lower bound
        G = len(p)
        cost = np.concatenate([sign * delta / scale, wt])
        I = np.eye(G)
        res = linprog(cost, A_ub=np.block([[-A, -I], [A, -I]]), b_ub=np.concatenate([-p, p]),
                      bounds=[(None, None)] * m + [(0, None)] * G, method="highs")
        lam = res.x[:m] / scale if res.status == 0 else np.zeros(m)
        # re-evaluate the proposal by exact polynomial integration
        slack = sum(K[i] * h[i] * int_abs(P[i] - M[i] @ lam) for i in range(N))
        return lam @ delta + sign * slack
    lower, upper = center + dual(-1), center + dual(+1)
    return lower * L0, upper * L0
