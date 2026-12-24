"""Tests of the C core: (1) never narrower than a 50-digit / exact rational reference, (2) agreement with Python."""
import ctypes as C, os, subprocess, sys
from fractions import Fraction as Q
import numpy as np
from mpmath import mp, mpf, cos, sin, sqrt, acos, pi

mp.dps = 50
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "code"))
from cci_distance import distance_bounds
from cci_planar import Planar
from cci_spatial import Spatial, directions
import cci_orbit as po

CC = os.environ.get("CC", "gcc"); FLAGS = os.environ.get("CCI_FLAGS", "-O2").split()
build = os.path.join(here, "libtest.so")
subprocess.check_call([CC, "-std=c99", "-ffreestanding", "-ffp-contract=off", "-fPIC", "-shared", *FLAGS, "-o", build]
                      + [os.path.join(here, f) for f in ("cci_distance.c", "cci_planar.c", "cci_spatial.c", "cci_orbit.c", "test_prims.c")])
L = C.CDLL(build); P = C.POINTER(C.c_double); d = C.c_double; I = C.c_int
def p(a): return a.ctypes.data_as(P)
def arr(x): return np.ascontiguousarray(x, dtype=float)
class PlanarCfg(C.Structure): _fields_ = [(n, d) for n in "ev eth accel brake vmax yaw dt".split()]
class SpatialCfg(C.Structure): _fields_ = [(n, d) for n in "ev accel brake vmax turn dt".split()]
class OrbitCfg(C.Structure):
    _fields_ = [("r0", d), ("x0", d*3), ("v0", d*3)] + [(n, d) for n in "dr dv amax T rho mag_err point_err timing".split()] + [("m", I)]
for name, args in (("t_sqrt", [d, P]), ("t_cos", [d, d, P]), ("t_sin", [d, d, P])): getattr(L, name).argtypes = args
L.cci_distance.argtypes = [P, P, I, d, d, d, d, P, P, P]
L.cci_planar.argtypes = [P, P, P, I, C.POINTER(PlanarCfg), P, I, P, P]
L.cci_spatial.argtypes = [P, P, P, P, I, C.POINTER(SpatialCfg), P, I, P, P]
L.cci_orbit.argtypes = [C.POINTER(OrbitCfg), P, P, I, P, P]
M = lambda x: mpf(float(x))

def primitives():
    r = np.random.default_rng(0); o = np.zeros(2); bad = 0
    for _ in range(3000):
        x = 10.0**r.uniform(-12, 12); L.t_sqrt(x, p(o)); bad += not (M(o[0]) <= sqrt(M(x)) <= M(o[1]))
        a = r.uniform(-1, 1)*10.0**r.uniform(-3, 4); b = a + (r.random() < .5)*r.random()*1e-3
        for fn, f in ((L.t_cos, cos), (L.t_sin, sin)):
            fn(a, b, p(o))
            bad += any(not M(o[0]) <= f(x) <= M(o[1]) for x in (M(a), (M(a) + M(b))/2, M(b)))
    for k in range(-20, 21):                       # near multiples of pi/2, where errors hide
        x = k*np.pi/2
        for fn, f in ((L.t_cos, cos), (L.t_sin, sin)):
            fn(x, x, p(o)); bad += not M(o[0]) <= f(M(x)) <= M(o[1])
    print(f"primitives: {bad} enclosure failures"); assert bad == 0

def exact_upper(t, hi, fall, rise, cap):
    n = len(t); u = [min(h, cap) for h in hi]
    for i in range(1, n): u[i] = min(u[i], u[i-1] + rise*(t[i] - t[i-1]))
    for i in range(n-2, -1, -1): u[i] = min(u[i], u[i+1] + fall*(t[i+1] - t[i]))
    total = Q(0)
    for i in range(n-1):
        h = t[i+1] - t[i]; f = lambda s: min(cap, u[i] + rise*s, u[i+1] + fall*(h - s))
        cuts = {Q(0), h}
        if rise + fall: cuts.add((u[i+1] - u[i] + fall*h)/(rise + fall))
        if rise: cuts.add((cap - u[i])/rise)
        if fall: cuts.add(h - (cap - u[i+1])/fall)
        c = sorted(s for s in cuts if 0 <= s <= h)
        total += sum((b - a)*(f(a) + f(b))/2 for a, b in zip(c, c[1:]))
    return total

def distance():
    r = np.random.default_rng(1); bad = 0; worst = 0.0; rel = 0.0
    for _ in range(200):
        n = int(r.integers(2, 60)); t = arr(np.cumsum(r.uniform(.05, 3, n)))
        v = arr(np.clip(15 + np.cumsum(r.uniform(-1, 1, n)*np.r_[0, np.diff(t)]), 1, 35))
        lo, hi = d(), d(); w = np.zeros(2*n)
        assert L.cci_distance(p(t), p(v), n, 8, 3, 40, .3, p(w), C.byref(lo), C.byref(hi)) == 0
        T = [Q(float(x)) for x in t]; V = [Q(float(x)) for x in v]; e = Q(.3); cap = Q(40)
        ehi = exact_upper(T, [x + e for x in V], Q(8), Q(3), cap)
        elo = cap*(T[-1] - T[0]) - exact_upper(T, [cap - (x - e) for x in V], Q(3), Q(8), cap)
        bad += Q(hi.value) < ehi or Q(lo.value) > max(elo, 0)
        worst = max(worst, float(Q(hi.value) - ehi), float(max(elo, 0) - Q(lo.value)))
        pl, ph = distance_bounds(list(t), list(v), err=.3); rel = max(rel, abs(ph - hi.value), abs(pl - lo.value))
    print(f"distance: {bad} narrower than exact; max excess {worst:.2e} m; max |C - Python| {rel:.2e} m")
    assert bad == 0 and rel < 1e-6

def logs(seed, n=101, T=10.0):
    r = np.random.default_rng(seed); t = arr(np.linspace(0, T, n))
    speed = arr(12 + 3*np.sin(t/3) + r.uniform(-.2, .2, n)); head = arr(.2*t + .3*np.sin(t/2) + r.uniform(-.02, .02, n))
    u = arr(np.c_[np.cos(head), np.sin(head), .2*np.sin(t/5)]); cone = arr(.02 + .002*t)
    return t, speed, head, u, cone

def env_mp(t, y, err, rise, fall, lo_cap, hi_cap):
    T = [M(x) for x in t]; err, rise, fall = M(err), M(rise), M(fall)
    hi = [min(M(v) + err, hi_cap) for v in y]; lo = [max(M(v) - err, lo_cap) for v in y]
    for i in range(1, len(T)):
        h = T[i] - T[i-1]; hi[i] = min(hi[i], hi[i-1] + rise*h); lo[i] = max(lo[i], lo[i-1] - fall*h)
    for i in range(len(T)-2, -1, -1):
        h = T[i+1] - T[i]; hi[i] = min(hi[i], hi[i+1] + fall*h); lo[i] = max(lo[i], lo[i+1] - rise*h)
    def at(k, m):
        a, b = m - T[k], T[k+1] - m
        return (max(lo[k] - fall*a, lo[k+1] - rise*b, lo_cap), min(hi[k] + rise*a, hi[k+1] + fall*b, hi_cap))
    return T, at

def cells(T, dt):
    cnt = int((T[-1] - T[0])/M(dt) + mpf("0.5")); w = (T[-1] - T[0])/cnt
    k = 0
    for c in range(cnt):
        mid = T[0] + (c + mpf("0.5"))*w
        while k < len(T) - 2 and T[k+1] <= mid: k += 1
        yield k, mid, w

def planar():
    phi = arr(2*np.pi*np.arange(16)/16); bad = 0; diff = []
    for seed in range(5):
        t, speed, head, _, _ = logs(seed); cfg = PlanarCfg(.3, np.radians(2), 3, 8, 40, .5, .002)
        H = np.zeros(16); w = np.zeros(4*len(t) + 4*16)
        assert L.cci_planar(p(t), p(speed), p(head), len(t), C.byref(cfg), p(phi), 16, p(w), p(H)) == 0
        py = Planar(t, speed, head); diff += [H[i] - py.support(a) for i, a in enumerate(phi)]
    bad = 0; worst = mpf(0)
    for seed in range(100, 120):
        t, speed, head, _, _ = logs(seed, 11, 2.0); cfg = PlanarCfg(.3, .035, 3, 8, 40, .5, .1)
        H = np.zeros(16); w = np.zeros(4*len(t) + 64)
        L.cci_planar(p(t), p(speed), p(head), len(t), C.byref(cfg), p(phi), 16, p(w), p(H))
        T, vat = env_mp(t, speed, .3, 3, 8, 0, mpf(40)); _, hat = env_mp(t, head, .035, .5, .5, -mpf("1e9"), mpf("1e9"))
        ref = [mpf(0)]*16
        for k, mid, wd in cells(T, .1):
            h = wd/2; vl, vu = vat(k, mid); vl = max(vl - 8*h, 0); vu += 8*h; a, b = hat(k, mid); a -= M(.5)*h; b += M(.5)*h
            for i, f in enumerate(phi):
                f = M(f); inside = mp.floor((b - f)/(2*pi)) >= mp.ceil((a - f)/(2*pi))
                c = 1 if inside else max(cos(a - f), cos(b - f))
                ref[i] += (vu if c >= 0 else vl)*c*wd
        bad += sum(M(H[i]) < ref[i] for i in range(16)); worst = max(worst, max(M(H[i]) - ref[i] for i in range(16)))
    print(f"planar:  {bad} narrower than 50-digit (20 cases); max excess {float(worst):.2e} m; "
          f"C - Python in [{min(diff):.2e}, {max(diff):.2e}] m")
    assert bad == 0 and min(diff) > -1e-7 and max(diff) < 1e-6

def c_spatial(t, speed, u, cone, D, cfg):
    H = np.zeros(len(D)); w = np.zeros(2*len(t)); D = arr(D)
    assert L.cci_spatial(p(t), p(speed), p(u), p(cone), len(t), C.byref(cfg), p(D), len(D), p(w), p(H)) == 0
    return H

def spatial():
    D = arr(directions(20)); diff = []
    for seed in range(5):
        t, speed, _, u, cone = logs(seed)
        H = c_spatial(t, speed, u, cone, D, SpatialCfg(.3, 3, 8, 100, .5, .01))
        py = Spatial(t, speed, u, cone); diff += [H[i] - py.support(n) for i, n in enumerate(D)]
    bad = 0; worst = mpf(0)
    for seed in range(100, 120):
        t, speed, _, u, cone = logs(seed, 11, 2.0); H = c_spatial(t, speed, u, cone, D, SpatialCfg(.3, 3, 8, 100, .5, .1))
        T, vat = env_mp(t, speed, .3, 3, 8, 0, mpf(100)); ref = [mpf(0)]*len(D)
        U = [[M(x) for x in row] for row in u]
        for k, mid, wd in cells(T, .1):
            h = wd/2; vl, vu = vat(k, mid); vl = max(vl - 8*h, 0); vu += 8*h
            for i, n in enumerate(D):
                n = [M(x) for x in n]; nn = sqrt(sum(x*x for x in n)); best = mpf(1)
                for j in (k, k+1):
                    ang = M(cone[j]) + M(.5)*(abs(mid - T[j]) + h)
                    cd = sum(a*b for a, b in zip(n, U[j]))/nn/sqrt(sum(x*x for x in U[j]))
                    best = min(best, cos(max(acos(max(min(cd, 1), -1)) - ang, 0)))
                ref[i] += (vu if best >= 0 else vl)*best*nn*wd
        bad += sum(M(H[i]) < ref[i] for i in range(len(D))); worst = max(worst, max(M(H[i]) - ref[i] for i in range(len(D))))
    print(f"spatial: {bad} narrower than 50-digit (20 cases); max excess {float(worst):.2e} m; "
          f"C - Python in [{min(diff):.2e}, {max(diff):.2e}] m")
    assert bad == 0 and min(diff) > -1e-6 and max(diff) < 1e-3

R0 = 6378137 + 400e3
X0, V0 = arr([0, -1000, 0]), arr([.1, 0, .05])
BURNS = [(500, 530, np.array([0, .01, .003])), (1500, 1520, np.array([-.005, 0, 0]))]
def c_orbit(cfg, n, burns):
    B = arr([[a, b, *u] for a, b, u in burns]) if burns else np.zeros((0, 5))
    H = np.zeros(cfg.m + 1); w = np.zeros(2*cfg.m); n = arr(n)
    assert L.cci_orbit(C.byref(cfg), p(n), p(B), len(burns), p(w), p(H)) == 0
    return H

def orbit_ref(n, burns, T, m, mag, pnt, tim):
    nn = sqrt(mpf(po.MU)/M(R0)**3); dt = M(T)/m; D = [M(x) for x in n]; dl = sqrt(sum(x*x for x in D))
    def kern(t):
        s, c = sin(nn*t), cos(nn*t)
        rr = [[4-3*c, 0, 0], [6*(s-nn*t), 1, 0], [0, 0, c]]
        rv = [[s/nn, 2*(1-c)/nn, 0], [-2*(1-c)/nn, (4*s-3*nn*t)/nn, 0], [0, 0, s/nn]]
        return [sum(D[i]*rr[i][j] for i in range(3)) for j in range(3)], [sum(D[i]*rv[i][j] for i in range(3)) for j in range(3)]
    def psi(t):
        if t <= 0: return [[0]*3]*3
        s, c = sin(nn*t), cos(nn*t); a, b = (1-c)/nn**2, 2*(nn*t-s)/nn**2
        return [[a, b, 0], [-b, 4*(1-c)/nn**2 - mpf("1.5")*t*t, 0], [0, 0, a]]
    over = lambda j, lo, hi: j*dt < hi and (j+1)*dt > lo
    err = [mpf(0)]*m
    for ta, tb, u in burns:
        size = sqrt(sum(M(x)**2 for x in u))
        for j in range(m):
            if over(j, M(ta)-M(tim), M(tb)+M(tim)): err[j] += size*(M(mag) + 2*sin(M(pnt)/2))
            if tim and (over(j, M(ta)-M(tim), M(ta)+M(tim)) or over(j, M(tb)-M(tim), M(tb)+M(tim))): err[j] += size
    a = M(1e-5) + 4*nn*nn*M(6000)**2/M(R0); cell = []; out = []
    for k in range(m + 1):
        if k:
            _, kv = kern((k - mpf("0.5"))*dt); cell.append((sqrt(sum(x*x for x in kv)) + M(7.1)*dl*dt/4)*dt)
        kr, kv = kern(k*dt)
        h = sum(kr[i]*M(X0[i]) + kv[i]*M(V0[i]) + abs(kr[i])*10 + abs(kv[i])*M(.02) for i in range(3)) + a*sum(cell)
        for ta, tb, u in burns:
            A, B = psi(k*dt - M(ta)), psi(k*dt - M(tb))
            h += sum(D[i]*(A[i][j] - B[i][j])*M(u[j]) for i in range(3) for j in range(3))
        h += sum(err[j]*cell[k-1-j] for j in range(k))
        out.append(h)
    return out

def orbit():
    D = directions(8); diff = []; bad = 0; worst = mpf(0)
    for burns, extra in (([], (0, 0, 0)), (BURNS, (.03, np.radians(2), .5))):
        kw = dict(burns=burns, mag_err=extra[0], point_err=extra[1], timing=extra[2])
        t, H = po.tube(arr(D), R0, X0, V0, 10, .02, 1e-5, 2800, rho=6000, **kw)
        cfg = OrbitCfg(R0, (d*3)(*X0), (d*3)(*V0), 10, .02, 1e-5, 2800, 6000, *extra, len(t) - 1)
        for i, n in enumerate(D[:8]): diff += list(c_orbit(cfg, n, burns) - H[i])
        cfg.m = 140
        for n in D[::3]:
            Hc = c_orbit(cfg, n, burns); ref = orbit_ref(n, burns, 2800, 140, *extra)
            bad += sum(M(a) < b for a, b in zip(Hc, ref)); worst = max(worst, max(M(a) - b for a, b in zip(Hc, ref)))
    print(f"orbit:   {bad} narrower than 50-digit; max excess {float(worst):.2e} m; C - Python in [{min(diff):.2e}, {max(diff):.2e}] m")
    assert bad == 0 and max(abs(min(diff)), abs(max(diff))) < 1e-3

def rejects():
    t = arr([0, 1, 2]); w = np.zeros(6); lo, hi = d(), d()
    for v, want in (([1, 30, 1], 2), ([1, np.nan, 1], 1)):
        v = arr(v); assert L.cci_distance(p(t), p(v), 3, 8, 3, 40, .3, p(w), C.byref(lo), C.byref(hi)) == want
    print("bad input and contradictions rejected")

if __name__ == "__main__":
    print(f"compiler {CC} {' '.join(FLAGS)}")
    primitives(); distance(); planar(); spatial(); orbit(); rejects(); os.remove(build)
    print("ALL C TESTS PASSED")
