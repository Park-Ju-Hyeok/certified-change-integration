"""Stationary gyroscope analysis. Usage: python analyze_gyro.py Gyroscope.csv|GyroscopeUncalibrated.csv
Columns: seconds_elapsed, x, y, z (rad/s). The first and last 10 s are dropped (touching the phone).
The results are observations from one recording, NOT proven error bounds."""
import sys
import numpy as np

def analyze(path, trim=10.0, calib=60.0):
    d = np.genfromtxt(path, delimiter=",", names=True)
    t = d["seconds_elapsed"]; keep = (t > t[0] + trim) & (t < t[-1] - trim)
    t = t[keep] - t[keep][0]; dt = np.median(np.diff(t))
    print(f"{path}: {t[-1]:.1f} s, sample interval {1000*dt:.1f} ms")
    for axis in "xyz":
        w = np.degrees(d[axis][keep]); angle = np.cumsum(w)*dt
        n = int(round(60/dt)); minute = w[:len(w)//n*n].reshape(-1, n).mean(1)
        line = np.polyval(np.polyfit(t, angle, 1), t)
        bias = w[t < calib].mean(); resid = np.cumsum(w[t >= calib] - bias)*dt
        print(f"  {axis}: drift {w.mean()*3600:+6.0f} deg/h | 60 s means {minute.min():+.4f}..{minute.max():+.4f} deg/s | "
              f"noise std {w.std():.3f}, max |w-mean| {np.abs(w-w.mean()).max():.3f} deg/s | "
              f"angle wander about line {np.abs(angle-line).max():.2f} deg | "
              f"after {calib:.0f} s bias calibration: max error {np.abs(resid).max():.2f} deg over {len(resid)*dt:.0f} s")

if __name__ == "__main__":
    for p in sys.argv[1:]: analyze(p)
