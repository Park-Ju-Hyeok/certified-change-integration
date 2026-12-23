"""300 s synthetic 3-D flights: volume with no fixes / position / attitude / both.

Fixes every 30 s (30..270 s, none at the final instant): position within 5 m horizontal and 10 m vertical,
attitude within 2 deg. These accuracies are assumptions, not measurements. Usage: python exp_fusion3d.py [--plot out.png]"""
import sys
import numpy as np
from exp_spatial import flight
from heading_error import BIAS_3D, SCALE
from ucc_spatial import Spatial, directions
from ucc_fusion3d import anchored_cone, fuse, polytope

D = directions(120); T = 300; RH, RV, RA = 5.0, 10.0, np.radians(2)
TF = range(30, T, 30)
CASES = (("none", False, False), ("position", True, False), ("attitude", False, True), ("both", True, True))

def rotate(u, axis, err):
    c, s = np.cos(err)[:, None], np.sin(err)[:, None]
    return u*c + np.cross(axis, u)*s + axis*np.sum(axis*u, axis=1)[:, None]*(1 - c)

def sense(seed):
    """Same logs as exp_spatial.sense (same random sequence), plus separately drawn fixes."""
    r, U, V, W, pos = flight(seed, T, False); idx = np.arange(0, len(V), 10); t = idx/100
    scale = r.uniform(-SCALE, SCALE)*0.9; bias = r.uniform(-BIAS_3D, BIAS_3D)*0.9
    turned = np.concatenate([[0], np.cumsum(W[1:])/100])[idx]
    axis = np.tile(r.normal(size=3), (len(t), 1)); axis /= np.linalg.norm(axis, axis=1)[:, None]
    speed = V[idx] + r.uniform(-.3, .3, len(t))
    free = rotate(U[idx], axis, scale*turned + bias*t)
    q = np.random.default_rng(50_000 + seed); fixed = free.copy(); att = []
    for ta in TF:
        i = ta*10; e = q.uniform(-.9, .9)*RA
        ax = q.normal(size=3); ax /= np.linalg.norm(ax)
        # after a fix: fix error (about a new axis), then drift accumulated since the fix
        first = rotate(U[idx[i:]], np.tile(ax, (len(t)-i, 1)), np.full(len(t)-i, e))
        fixed[i:] = rotate(first, axis[i:], scale*(turned[i:] - turned[i]) + bias*(t[i:] - ta))
        att.append((ta, RA))
    gps = []
    for tf in TF:
        rho, a = RH*np.sqrt(q.random()), 2*np.pi*q.random()
        gps.append((tf, pos[tf*100] + [rho*np.cos(a), rho*np.sin(a), q.uniform(-RV, RV)], RH, RV))
    return t, speed, W[idx], free, fixed, att, gps, pos[idx]

def run(data, use_pos, use_att, gps=None):
    t, speed, rate, free, fixed, att, g, truth = data
    cone = anchored_cone(t, rate, att if use_att else ())
    S = Spatial(t, speed, fixed if use_att else free, cone, vmax=40, turn=.35)
    return S, fuse(S, D, (gps or g) if use_pos else (), vmax=40), cone

if __name__ == "__main__":
    vol = {c[0]: [] for c in CASES}; bad = {c[0]: 0 for c in CASES}; cones = {}; curves = {}; shapes = {}; tot = 0
    for seed in range(20):
        data = sense(100 + seed); truth = data[7]
        for name, p, a in CASES:
            S, H, cone = run(data, p, a)
            k = np.rint(data[0]/S.dt).astype(int)          # containment at every sample, not only at the end
            bad[name] += int(np.sum(D @ truth.T > H[:, k] + .05))
            vol[name].append(polytope(D, H[:, -1]).volume); cones[name] = np.degrees(cone[-1])
            if seed == 0:
                times = np.arange(5, T + 1, 5)
                curves[name] = [polytope(D, H[:, int(round(x/S.dt))]).volume for x in times]
                shapes[name] = polytope(D, H[:, -1])
                if name == "none": end = truth[-1]
        tot += len(D)*len(truth)
    base = np.array(vol["none"])
    for name, *_ in CASES:
        v = np.array(vol[name])
        print(f"{name:9s} violations={bad[name]}/{tot} median_volume={np.median(v):.3g} m3 "
              f"reduction median={np.median(base/v):.1f} min={np.min(base/v):.1f} max={np.max(base/v):.1f} final_cone~{cones[name]:.1f} deg")

    print("one faulty position fix at 150 s (shifted east), both fix types, 20 flights: rejected")
    for shift in (50, 200, 1000, 3000):
        rej = 0
        for seed in range(20):
            data = sense(100 + seed); gps = list(data[6]); tf, g, rh, rv = gps[4]
            gps[4] = (tf, g + [shift, 0, 0], rh, rv)
            try: run(data, True, True, gps)
            except ValueError: rej += 1
        print(f"  offset {shift:5d} m: {rej}/20", flush=True)

    if "--plot" in sys.argv:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        from matplotlib import font_manager as fm
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        f = [x for x in fm.findSystemFonts() if "CJK" in x or "Nanum" in x]
        if f: fm.fontManager.addfont(f[0]); plt.rcParams["font.family"] = fm.FontProperties(fname=f[0]).get_name()
        plt.rcParams["axes.unicode_minus"] = False
        lab = {"none": "no fixes", "position": "position fixes", "attitude": "attitude fixes", "both": "position + attitude"}
        col = {"none": "tab:gray", "position": "tab:blue", "attitude": "tab:orange", "both": "tab:green"}
        fig = plt.figure(figsize=(15, 11))
        def draw(ax, names, title):
            pts = np.vstack([shapes[n].points[shapes[n].vertices] for n in names])
            mid = (pts.max(0) + pts.min(0))/2; half = np.ptp(pts, axis=0).max()/2
            for n in names:
                P = shapes[n]
                ax.add_collection3d(Poly3DCollection(P.points[P.simplices], alpha=.05 if n == "none" else .15,
                                                     facecolor=col[n], edgecolor=col[n], linewidth=.25))
                ax.plot([], [], color=col[n], lw=6, label=f"{lab[n]}: {P.volume/1e9:.3g} km³")
            ax.scatter(*end, color="red", s=30, label="true position")
            ax.set(xlim=(mid[0]-half, mid[0]+half), ylim=(mid[1]-half, mid[1]+half), zlim=(mid[2]-half, mid[2]+half),
                   xlabel="x (m)", ylabel="y (m)", zlabel="z (m)", title=title)
            ax.set_box_aspect((1, 1, 1)); ax.legend(loc="upper left")
        draw(fig.add_subplot(221, projection="3d"), ["none", "position", "attitude", "both"], "Enclosure at 300 s (one example flight)")
        draw(fig.add_subplot(222, projection="3d"), ["position", "both"], "Zoom: position vs position + attitude")
        ax = fig.add_subplot(212)
        for n, *_ in CASES: ax.semilogy(times, curves[n], color=col[n], label=lab[n])
        for x in TF: ax.axvline(x, color="k", alpha=.12)
        ax.set(xlabel="time (s); vertical lines: fixes", ylabel="enclosure volume (m³, log)"); ax.legend(); ax.grid(alpha=.3)
        plt.tight_layout(); plt.savefig(sys.argv[sys.argv.index("--plot") + 1], dpi=110)
