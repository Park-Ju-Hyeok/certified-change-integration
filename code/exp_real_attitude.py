"""Real gyroscope recording (rest, rotation, rest) -> attitude check and 3-D enclosure.

Usage: python exp_real_attitude.py <folder with GyroscopeUncalibrated.csv> [more folders]
The phone does not translate. The 3-D part is HYPOTHETICAL: a vehicle moving at 10 m/s along the
phone's y axis with the recorded attitude. Position containment therefore cannot be verified.
Bias is calibrated from the rest BEFORE the motion only."""
import sys
import numpy as np
from cci_spatial import Spatial, directions
from heading_error import error_cone

def qmul(p, r):
    a1,b1,c1,d1 = p; a2,b2,c2,d2 = r
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2,
                     a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])

def rotate(q, v):
    return qmul(qmul(q, np.r_[0, v]), q*np.array([1, -1, -1, -1]))[1:]

def load(folder):
    d = np.genfromtxt(f"{folder}/GyroscopeUncalibrated.csv", delimiter=",", names=True)
    t = d["seconds_elapsed"]; W = np.c_[d["x"], d["y"], d["z"]]
    moving = np.where(np.linalg.norm(W, axis=1) > np.radians(8))[0]
    a, b = t[moving[0]] - 1, t[moving[-1]] + 1
    m = (t >= a) & (t <= b)
    bias = W[(t > 5) & (t < a)].mean(0)
    return t[m], W[m] - bias

def attitude(t, W):
    Q = [np.array([1., 0, 0, 0])]
    for i in range(1, len(t)):
        w = (W[i] + W[i-1])/2; n = np.linalg.norm(w); th = n*(t[i]-t[i-1])
        Q.append(qmul(Q[-1], np.r_[np.cos(th/2), np.sin(th/2)*w/n]) if n > 0 else Q[-1])
    return Q

for folder in sys.argv[1:]:
    t, W = load(folder); Q = attitude(t, W); rate = np.linalg.norm(W, axis=1)
    axis = "xyz"[int(np.argmax(np.abs(W.sum(0))))]
    main = np.degrees(np.sum((W[1:] + W[:-1])/2 * np.diff(t)[:, None], axis=0))["xyz".index(axis)]
    end = Q[-1]
    total = np.degrees(2*np.arccos(min(1, abs(end[0]))))
    tilt = np.degrees(np.arccos(np.clip(rotate(end, [0, 0, 1])[2], -1, 1)))
    cone = error_cone(t, rate, 0.0, np.radians(0.10), scale=0.01)
    turns = round(abs(main)/360)
    print(f"{folder}: main axis {axis}, {main:+.1f} deg, peak {np.degrees(rate.max()):.0f} deg/s, motion {t[-1]-t[0]:.1f} s")
    print(f"  IF {turns} full turns and exact re-alignment: scale {100*(abs(main)/(360*turns)-1):+.2f}% (main axis)")
    print(f"  end attitude error {total:.2f} deg (depends on hand alignment), tilt part {tilt:.2f} deg (gravity reference)")
    print(f"  cone at the end {np.degrees(cone[-1]):.1f} deg -> attitude error inside cone: {total <= np.degrees(cone[-1])}")
    if axis != "z":
        u = np.array([rotate(q, [0, 1, 0]) for q in Q])
        speed = np.full(len(t), 10.0)
        nominal = np.sum((u[1:] + u[:-1])/2 * 10*np.diff(t)[:, None], axis=0)
        D = directions(120)
        for s in (0.0025, 0.01):
            c = error_cone(t, rate, np.radians(1), np.radians(0.10), scale=s)
            S = Spatial(t, speed, u, c, ev=.3, accel=3, brake=8, vmax=100, turn=12.0, dt=.004)
            box, poly = S.polytope(D[:6], nominal), S.polytope(D, nominal)
            size = [S.support(n) + S.support(-n) for n in np.eye(3)]
            print(f"  hypothetical 3-D, scale={100*s:.2f}%: final cone {np.degrees(c[-1]):.1f} deg, extent x,y,z = "
                  f"{size[0]:.0f},{size[1]:.0f},{size[2]:.0f} m, volume {poly.volume:.3g} m3, box/polytope {box.volume/poly.volume:.2f}")
