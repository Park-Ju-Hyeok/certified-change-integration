"""Containment tests with gyro bias and scale error (2-D and 3-D), and box vs polytope volume. Synthetic data."""
import numpy as np
from cci_planar import Planar
from cci_spatial import Spatial, directions
from heading_error import error_cone, BIAS_2D, BIAS_3D, SCALE

def flight(seed, seconds, planar, rate=100):
    r = np.random.default_rng(seed); n = seconds*rate; dt = 1/rate
    u = np.array([1., 0, 0]); v = 20.0; U = [u]; V = [v]; W = [0.0]
    for i in range(n):
        if i % (2*rate) == 0:
            axis = np.array([0, 0, 1.]) if planar else r.normal(size=3)
            w = r.uniform(-.3, .3); a = r.uniform(-2, 2)
        k = axis - (axis @ u)*u; k /= np.linalg.norm(k)        # turn the velocity direction
        u = u*np.cos(abs(w)*dt) + np.cross(k, u)*np.sin(abs(w)*dt)*np.sign(w); u /= np.linalg.norm(u)
        v = min(40, max(5, v + a*dt)); U.append(u); V.append(v); W.append(abs(w))
    U, V, W = map(np.array, (U, V, W)); vel = U*V[:, None]
    pos = np.vstack([np.zeros(3), np.cumsum((vel[1:] + vel[:-1])*dt/2, axis=0)])
    return r, U, V, W, pos

def sense(seed, seconds, planar):
    r, U, V, W, pos = flight(seed, seconds, planar); idx = np.arange(0, len(V), 10); t = idx/100
    scale = r.uniform(-SCALE, SCALE)*0.9; bias_max = BIAS_2D if planar else BIAS_3D
    bias = r.uniform(-bias_max, bias_max)*0.9
    turned = np.concatenate([[0], np.cumsum(W[1:])/100])[idx]
    err = scale*turned + bias*t                                # attitude error [rad], below the cone by design
    axis = np.tile([0, 0, 1.], (len(t), 1)) if planar else np.tile(r.normal(size=3), (len(t), 1))
    axis /= np.linalg.norm(axis, axis=1)[:, None]; u = U[idx]
    c, s = np.cos(err)[:, None], np.sin(err)[:, None]
    meas = u*c + np.cross(axis, u)*s + axis*np.sum(axis*u, axis=1)[:, None]*(1 - c)   # rotate by err
    speed = V[idx] + r.uniform(-.3, .3, len(t))
    cone = error_cone(t, W[idx], 0.0, bias_max, deadband=0.0)
    return t, speed, meas, cone, pos

if __name__ == "__main__":
    D = directions(120)
    for sec in (60, 300):
        bad = tot = 0; areas = []
        for seed in range(20):
            t, sp, m, cone, pos = sense(seed, sec, True)
            P = Planar(t, sp, np.arctan2(m[:, 1], m[:, 0]), eth=cone, yaw=.35, vmax=40, dt=.01)
            end = pos[-1, :2]
            for p in 2*np.pi*np.arange(32)/32:
                tot += 1; bad += end @ [np.cos(p), np.sin(p)] > P.support(p) + .05
            areas.append(P.outer(32, end).volume)
        print(f"2-D {sec:3d}s violations={bad}/{tot} median_area={np.median(areas):.0f} m2 final_cone={np.degrees(np.median(cone[-1])):.1f} deg")
    for sec in (60, 300):
        bad = tot = 0; res = []
        for seed in range(20):
            t, sp, m, cone, pos = sense(100 + seed, sec, False)
            S = Spatial(t, sp, m, cone, vmax=40, turn=.35)
            h = np.array([S.support(n) for n in D]); tot += len(D); bad += int(np.sum(D @ pos[-1] > h + .05))
            box = S.polytope(D[:6], pos[-1]).volume; poly = S.polytope(D, pos[-1]).volume
            res.append((box, poly))
        box, poly = np.median(res, axis=0)
        print(f"3-D {sec:3d}s violations={bad}/{tot} median_volume box={box:.3g} polytope={poly:.3g} m3 "
              f"box/polytope={np.median([b/p for b, p in res]):.2f} final_cone={np.degrees(cone[-1]):.1f} deg")
