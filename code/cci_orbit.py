"""Position enclosure of a spacecraft relative to a CIRCULAR reference orbit (Clohessy-Wiltshire).

Frame: x radial, y along-track, z cross-track (rotating with the reference). Assumed bounds:
initial position within nominal +- dr per axis, velocity within nominal +- dv per axis,
other accelerations (drag, J2 difference, ...) of norm <= amax. The CW linearisation error is added as
4 n^2 rho^2 / r0, valid while the separation stays below rho (checked; rho must be << r0).
Support values are upper bounds; floating-point rounding is not controlled."""
import numpy as np

MU = 3.986004418e14

def phi(n, t):
    """Blocks (rr, rv) of the CW transition matrix for times t, shape (len(t), 3, 3)."""
    t = np.atleast_1d(np.asarray(t, float)); s, c = np.sin(n*t), np.cos(n*t)
    rr = np.zeros((len(t), 3, 3)); rv = np.zeros_like(rr)
    rr[:, 0, 0] = 4 - 3*c; rr[:, 1, 0] = 6*(s - n*t); rr[:, 1, 1] = 1; rr[:, 2, 2] = c
    rv[:, 0, 0] = s/n; rv[:, 0, 1] = 2*(1 - c)/n; rv[:, 1, 0] = -2*(1 - c)/n
    rv[:, 1, 1] = (4*s - 3*n*t)/n; rv[:, 2, 2] = s/n
    return rr, rv

def psi(n, t):
    """Integral of the rv block from 0 to t (zero for t <= 0): displacement per unit constant acceleration."""
    t = np.maximum(np.atleast_1d(np.asarray(t, float)), 0); s, c = np.sin(n*t), np.cos(n*t)
    P = np.zeros((len(t), 3, 3))
    P[:, 0, 0] = P[:, 2, 2] = (1 - c)/n**2; P[:, 0, 1] = 2*(n*t - s)/n**2; P[:, 1, 0] = -P[:, 0, 1]
    P[:, 1, 1] = 4*(1 - c)/n**2 - 1.5*t*t
    return P

def tube(dirs, r0_orbit, x0, v0, dr, dv, amax, T, dt=1.0, rho=10e3, burns=(), mag_err=0.0, point_err=0.0, timing=0.0):
    """times, H[direction, time]: n . position(t) <= H.

    burns = [(start, stop, acceleration xyz in the rotating frame), ...]; mag_err relative, point_err [rad],
    timing [s] = largest error of each ignition and cut-off time."""
    if rho > 0.01*r0_orbit: raise ValueError("rho too large for the linearisation bound")
    n = np.sqrt(MU/r0_orbit**3); m = int(np.ceil(T/dt)); dt = T/m
    t = dt*np.arange(m + 1); a = amax + 4*n*n*rho*rho/r0_orbit
    rr, rv = phi(n, t); _, mid = phi(n, t[:-1] + dt/2)
    H = np.empty((len(dirs), m + 1))
    push = np.zeros((m + 1, 3)); e = np.zeros(m)
    over = lambda lo, hi: (t[:-1] < hi) & (t[1:] > lo)          # cells touching [lo, hi]
    for ta, tb, u in burns:
        u = np.asarray(u, float); size = np.linalg.norm(u)
        push += (psi(n, t - ta) - psi(n, t - tb)) @ u
        e[over(ta - timing, tb + timing)] += size*(mag_err + 2*np.sin(point_err/2))
        if timing: e[over(ta - timing, ta + timing) | over(tb - timing, tb + timing)] += size
    one = lambda d: _support(d, rr, rv, x0, v0, dr, dv, mid, a, dt, push, e)
    for i, d in enumerate(dirs): H[i] = one(d)
    far = np.linalg.norm([max(one(ax).max(), one(-ax).max()) for ax in np.eye(3)])   # bounds the separation
    if far >= rho: raise ValueError(f"tube reaches {far:.0f} m, beyond rho={rho:.0f} m: bound not valid")
    return t, H

def _support(d, rr, rv, x0, v0, dr, dv, mid, a, dt, push, e):
    kr, kv = d @ rr, d @ rv
    cells = (np.linalg.norm(d @ mid, axis=1) + 7.1*dt/4)*dt
    return (kr @ x0 + kv @ v0 + np.abs(kr).sum(1)*dr + np.abs(kv).sum(1)*dv + a*np.concatenate([[0], np.cumsum(cells)])
            + push @ d + np.concatenate([[0], np.convolve(e, cells)[:len(e)]]))
