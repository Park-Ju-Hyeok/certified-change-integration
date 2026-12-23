"""Rotation test (rest, turn, rest). Usage: python analyze_rotation.py GyroscopeUncalibrated.csv"""
import sys
import numpy as np

d = np.genfromtxt(sys.argv[1], delimiter=",", names=True)
t = d["seconds_elapsed"]; z = np.degrees(d["z"]); dt = np.median(np.diff(t))
moving = np.where(np.abs(z) > 5)[0]; a, b = t[moving[0]] - 1, t[moving[-1]] + 1
pre, post, turn = z[(t > 5) & (t < a)], z[(t > b) & (t < t[-1] - 5)], z[(t >= a) & (t <= b)]
angle = np.sum(turn - (pre.mean() + post.mean())/2)*dt
print(f"bias before {pre.mean():.4f}, after {post.mean():.4f} deg/s; turning {b-a:.1f} s; max rate {np.abs(z).max():.0f} deg/s")
print(f"integrated angle {angle:.1f} deg = {angle/360:.3f} turns (positive = counter-clockwise seen from the screen side)")
n = round(angle/360)
print(f"IF exactly {n} full turns with exact re-alignment: scale error {100*(angle/(360*n) - 1):+.2f}%")
