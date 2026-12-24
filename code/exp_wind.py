"""300 s synthetic 3-D flights with gusty wind and slip angle; compares enclosures with and without these terms."""
import numpy as np
from cci_spatial import Spatial
from cci_wind import WindSpatial
from cci_fusion3d import anchored_cone, fuse, polytope
from exp_fusion3d import sense, D, TF, RA

WMAX, SLIP = 10.0, np.radians(5)

def add_wind_and_slip(seed, data):
    t, speed, rate, free, fixed, att, gps, truth = data
    r = np.random.default_rng(90_000 + seed); tau = np.arange((len(truth) - 1)*10 + 1)/100
    # wind: fixed direction, strength between 0.3 and 0.9 of the limit
    d = r.normal(size=3); d[2] *= .2; d /= np.linalg.norm(d)
    w = WMAX*(0.6 + 0.3*np.sin(2*np.pi*tau/r.uniform(40, 120) + r.uniform(0, 6)))[:, None]*d
    disp = np.vstack([[0, 0, 0], np.cumsum((w[1:] + w[:-1])/200, axis=0)])
    # body direction differs from the air velocity by a slowly varying angle <= 0.9 SLIP
    ax = r.normal(size=3); ang = 0.9*SLIP*np.sin(2*np.pi*t/r.uniform(20, 80) + r.uniform(0, 6))
    def tilt(u):
        k = np.cross(u, ax); k /= np.linalg.norm(k, axis=1)[:, None]
        return u*np.cos(ang)[:, None] + np.cross(k, u)*np.sin(ang)[:, None]
    gps = [(tf, g + disp[tf*100], rh, rv) for tf, g, rh, rv in gps]
    return t, speed, rate, tilt(free), tilt(fixed), att, gps, truth + disp[::10]

if __name__ == "__main__":
    names = ("terms ignored", "wind + slip", "wind + slip, with fixes")
    vol = {k: [] for k in names}; bad = {k: 0 for k in names}; tot = 0
    for seed in range(20):
        t, speed, rate, free, fixed, att, gps, truth = add_wind_and_slip(100 + seed, sense(100 + seed))
        for name in names:
            use = name.endswith("fixes")
            cone = anchored_cone(t, rate, att if use else ())
            u = fixed if use else free
            if name == "terms ignored": S = Spatial(t, speed, u, cone, vmax=40, turn=.35)
            else: S = WindSpatial(t, speed, u, cone, WMAX, SLIP, vmax=40, turn=.35)
            try: H = fuse(S, D, gps if use else (), vmax=50)
            except ValueError: bad[name] += 1; continue
            k = np.rint(t/S.dt).astype(int)
            bad[name] += int(np.sum(D @ truth.T > H[:, k] + .05))
            vol[name].append(polytope(D, H[:, -1]).volume)
        tot += len(D)*len(t)
    for k in names: print(f"{k:26s} violations={bad[k]}/{tot} median_volume={np.median(vol[k]):.3g} m3")
