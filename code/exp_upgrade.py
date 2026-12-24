"""Steady-wind learning, thrust burns, gyro clipping. Synthetic data; all bounds are assumptions.

Usage: python exp_upgrade.py [anonymised data folder for the real throw recording]"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from cci_spatial import Spatial, directions
from cci_wind import WindSpatial, fuse_wind
from cci_fusion3d import anchored_cone, fuse, polytope
from cci_orbit import MU, tube
from heading_error import saturation_cone
from exp_fusion3d import sense, D

WMAX, GUST, SLIP = 10.0, 2.0, np.radians(5)

def windy(seed, gust_true):
    t, speed, rate, free, fixed, att, gps, truth = sense(seed)
    r = np.random.default_rng(70_000 + seed)
    d = r.normal(size=3); d[2] *= .2; d /= np.linalg.norm(d)
    w0 = r.uniform(4, 8)*d; tau = np.arange((len(truth) - 1)*10 + 1)/100
    a = r.normal(size=3); a /= np.linalg.norm(a)
    g = .95*gust_true*np.sin(2*np.pi*tau/r.uniform(10, 40))[:, None]*a
    w = w0 + g; disp = np.vstack([[0, 0, 0], np.cumsum((w[1:] + w[:-1])/200, axis=0)])
    gps = [(tf, p + disp[tf*100], rh, rv) for tf, p, rh, rv in gps]
    return t, speed, rate, free, fixed, att, gps, truth + disp[::10]

def wind_run():
    for use_att in (False, True):
        for mode in ("worst case 10 m/s", "learned steady wind"):
            vols, bad, rej, tot = [], 0, 0, 0
            for seed in range(100, 120):
                t, speed, rate, free, fixed, att, gps, truth = windy(seed, GUST)
                cone = anchored_cone(t, rate, att if use_att else ()); u = fixed if use_att else free
                kw = dict(vmax=40, turn=.35)
                try:
                    if mode.startswith("worst"):
                        S = WindSpatial(t, speed, u, cone, WMAX, SLIP, **kw); H = fuse(S, D, gps, vmax=50)
                    else:
                        S = Spatial(t, speed, u, cone + SLIP, **kw); H, _ = fuse_wind(S, D, gps, GUST, WMAX, vmax=40)
                except ValueError: rej += 1; continue
                k = np.rint(t/S.dt).astype(int)
                bad += int(np.sum(D @ truth.T > H[:, k] + .05)); tot += len(D)*len(t)
                vols.append(polytope(D, H[:, -1]).volume)
            print(f"wind  attitude_fixes={use_att!s:5s} {mode:20s} violations={bad}/{tot} rejected={rej} median_volume={np.median(vols):.3g} m3", flush=True)

def thrust_run():
    R0 = 6378137 + 400e3; N = np.sqrt(MU/R0**3)
    x0, v0 = np.array([0., -1000, 0]), np.array([0.1, 0, 0.05])
    burns = [(500, 530, np.array([0, .01, .003])), (1500, 1520, np.array([-.005, 0, 0]))]
    MAG, PNT, TIM = .03, np.radians(2), 0.5
    t, H = tube(D, R0, x0, v0, 10, .02, 1e-5, 2800, rho=6000, burns=burns, mag_err=MAG, point_err=PNT, timing=TIM)
    _, H0 = tube(D, R0, x0, v0, 10, .02, 1e-5, 2800, rho=6000)
    idx = np.arange(0, len(t), 20); tt = t[idx]
    om = np.array([0, 0, N]); bad = ignored = 0
    def rot(s): a = N*s; return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    for seed in range(20):
        r = np.random.default_rng(seed); x = x0 + r.uniform(-10, 10, 3); v = v0 + r.uniform(-.02, .02, 3)
        real = []
        for ta, tb, u in burns:
            axis = np.cross(u, r.normal(size=3)); axis /= np.linalg.norm(axis); ang = r.uniform(-1, 1)*PNT
            du = u*np.cos(ang) + np.cross(axis, u)*np.sin(ang)
            real.append((ta + r.uniform(-TIM, TIM), tb + r.uniform(-TIM, TIM), du*(1 + r.uniform(-MAG, MAG))))
        g = lambda p: -MU*p/np.linalg.norm(p)**3
        y = np.r_[R0, 0, 0, 0, N*R0, 0, R0 + x[0], x[1], x[2], np.array([0, N*R0, 0]) + v + np.cross(om, x)]
        edges = sorted({0.0, tt[-1], *[e for b in real for e in b[:2]]}); times, states = [0.0], [y]
        for a, b in zip(edges[:-1], edges[1:]):          # integrate piecewise: thrust switches at the edges
            u = sum((du for ta, tb, du in real if ta <= a < tb), np.zeros(3))
            f = lambda s, q: np.r_[q[3:6], g(q[:3]), q[9:], g(q[6:9]) + rot(s) @ u]
            te = np.r_[tt[(tt > a) & (tt < b)], b]
            sol = solve_ivp(f, (a, b), states[-1], t_eval=te, rtol=1e-12, atol=1e-7, method="DOP853")
            times += list(te); states += list(sol.y.T)
        keep = dict(zip(times, states))
        p = np.array([rot(s).T @ (keep[s][6:9] - keep[s][:3]) for s in tt])
        bad += int(np.sum(D @ p.T > H[:, idx] + .01)); ignored += int(np.sum(D @ p.T > H0[:, idx] + .01))
    print(f"thrust violations={bad}/{20*len(D)*len(tt)}; burns ignored: violations={ignored}; "
          f"volume at end {polytope(D, H[:, -1]).volume:.3g} m3")

def clip_run():
    from exp_motion import matrix, multiply, read
    FS, TRUE = np.radians(2000), np.radians(2600)
    bad = flagged = 0
    for seed in range(50):
        r = np.random.default_rng(seed); fine = np.arange(0, 4.0001, .001)
        amp = r.uniform(.2, 1, 3)*TRUE*r.choice([-1, 1], 3); c = r.uniform(1, 3, 3); wid = r.uniform(.1, .4, 3)
        W = amp*np.exp(-((fine[:, None] - c)/wid)**2)
        def integrate(tm, w):
            Q = [np.array([1., 0, 0, 0])]
            for i in range(1, len(tm)):
                m = (w[i] + w[i-1])/2; n = np.linalg.norm(m); th = n*(tm[i] - tm[i-1])
                Q.append(multiply(Q[-1], np.r_[np.cos(th/2), np.sin(th/2)*m/(n or 1)]))
            return np.array([matrix(q) for q in Q])
        ts = fine[::10]; meas = np.clip(W[::10], -FS, FS)
        cone, sus = saturation_cone(ts, meas, FS, TRUE)
        A, B = integrate(fine, W)[::10], integrate(ts, meas)
        err = np.arccos(np.clip((np.einsum("kij,kij->k", A, B) - 1)/2, -1, 1))
        bad += int(np.sum(err > cone + 1e-3)); flagged += int(sus.any())
    print(f"clipping (synthetic, true peak <= 2600 deg/s, range 2000): violations={bad}, runs with suspect samples={flagged}/50")
    if len(sys.argv) > 1:
        t, W = read(sys.argv[1] + "/throw", "GyroscopeUncalibrated")
        for true_max, fixes in ((np.radians(2500), ()), (None, ()), (None, ((20.0, np.radians(2)),))):
            cone, sus = saturation_cone(t, W, FS, true_max, fixes)
            label = "none" if true_max is None else "2500 deg/s"
            print(f"real throw: suspect={sus.sum()} true_max={label} fix={bool(fixes)} "
                  f"final_cone={np.degrees(cone[-1]):.1f} deg")

if __name__ == "__main__":
    wind_run(); thrust_run(); clip_run()
