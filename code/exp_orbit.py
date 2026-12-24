"""CW tube checked against full two-body motion, one orbit at 400 km. All bounds are assumptions."""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from cci_spatial import directions
from cci_orbit import MU, tube, phi
from cci_fusion3d import polytope

R0 = 6378137 + 400e3; N = np.sqrt(MU/R0**3); T = 2*np.pi/N; D = directions(120)
X0 = np.array([0., -1000, 0]); V0 = np.array([0.1, 0, 0.05]); DR, DV, AMAX, RHO = 10.0, 0.02, 1e-5, 3000.0

def truth(rng, times):
    """Deputy minus chief in the rotating frame, from nonlinear point-mass gravity plus a bounded push."""
    x = X0 + rng.uniform(-DR, DR, 3); v = V0 + rng.uniform(-DV, DV, 3)
    push = rng.normal(size=3); push *= AMAX/np.linalg.norm(push)
    om = np.array([0, 0, N]); c0 = np.array([R0, 0, 0]); cv = np.array([0, N*R0, 0])
    def rot(t): a = N*t; return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    def f(t, y):
        p, q = y[:3], y[6:9]
        g = lambda r: -MU*r/np.linalg.norm(r)**3
        return np.r_[y[3:6], g(p), y[9:], g(q) + rot(t) @ push]
    y0 = np.r_[c0, cv, c0 + x, cv + v + np.cross(om, x)]
    sol = solve_ivp(f, (0, times[-1]), y0, t_eval=times, rtol=1e-12, atol=1e-7, method="DOP853")
    return np.array([rot(t).T @ (sol.y[6:9, i] - sol.y[:3, i]) for i, t in enumerate(times)])

if __name__ == "__main__":
    t, H = tube(D, R0, X0, V0, DR, DV, AMAX, T, dt=1.0, rho=RHO)
    idx = np.arange(0, len(t), 20); tt = t[idx]
    # same margins but NO orbital dynamics: straight-line motion
    S = (D @ (X0[None] + V0[None]*tt[:, None]).T + DR*np.abs(D).sum(1)[:, None]
         + DV*np.abs(D).sum(1)[:, None]*tt + 0.5*AMAX*tt**2)
    bad = straight = 0; paths = []
    for seed in range(40):
        p = truth(np.random.default_rng(seed), tt); paths.append(p)
        bad += int(np.sum(D @ p.T > H[:, idx] + .01)); straight += int(np.sum(D @ p.T > S + .01))
    print(f"period {T:.0f} s; CW tube violations {bad}/{40*len(D)*len(tt)}; straight-line model violations {straight}")
    rows = []
    for frac in (0.1, 0.25, 0.5, 1.0):
        k = int(round(frac*(len(t) - 1))); P = polytope(D, H[:, k]); rows.append(P)
        size = [H[:, k][np.argmax(D @ e)] + H[:, k][np.argmax(D @ -e)] for e in np.eye(3)]
        print(f"t={t[k]:6.0f} s volume={P.volume:.3g} m3 approx extent x,y,z={np.round(size)} m")
    if "--plot" in sys.argv:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        fig = plt.figure(figsize=(9, 7)); ax = fig.add_subplot(projection="3d")
        nom = phi(N, t)[0] @ X0 + phi(N, t)[1] @ V0
        ax.plot(nom[:, 1], nom[:, 0], nom[:, 2], "r", label="nominal CW path")
        for frac in np.linspace(0, 1, 9):
            P = polytope(D, H[:, int(round(frac*(len(t) - 1)))]); q = P.points[:, [1, 0, 2]]
            ax.add_collection3d(Poly3DCollection(q[P.simplices], alpha=.08, facecolor="tab:blue", edgecolor="none"))
        ax.set(xlabel="along-track y (m)", ylabel="radial x (m)", zlabel="cross-track z (m)",
               title="Unpowered relative motion, one orbit: enclosure at 9 times")
        ax.legend(); plt.tight_layout(); plt.savefig(sys.argv[sys.argv.index("--plot") + 1], dpi=120)
