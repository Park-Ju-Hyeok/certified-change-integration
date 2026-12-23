"""Checks for ucc_fusion3d.py."""
import numpy as np
from heading_error import error_cone, BIAS_3D
from ucc_spatial import Spatial, directions
from ucc_fusion3d import anchored_cone, fuse, polytope

t = np.arange(0, 20.01, .1); n = len(t); rate = np.full(n, .2); D = directions(120)
assert np.allclose(anchored_cone(t, rate), error_cone(t, rate, 0.0, BIAS_3D, deadband=0.0))
c = anchored_cone(t, rate, [(10, .03)])
assert np.isclose(c[100], .03) and np.all(c[:100] == anchored_cone(t, rate)[:100])
S = Spatial(t, np.full(n, 10.), np.tile([1., 0, 0], (n, 1)), anchored_cone(t, rate), turn=.35)
free = fuse(S, D)
assert np.allclose(free[:, -1], [S.support(d) for d in D])
truth = lambda s: np.array([10.*s, 0, 0])
for tf in (10, 10.0037):                                    # on and between cell boundaries
    H = fuse(S, D, [(tf, truth(tf), 5, 10)])
    assert np.all(H <= free + 1e-9) and np.all(D @ truth(20) <= H[:, -1] + 1e-6)
    assert polytope(D, H[:, -1]).volume < polytope(D, free[:, -1]).volume
try: fuse(S, D, [(10, np.array([5000., 0, 0]), 5, 10)]); raise AssertionError("not rejected")
except ValueError: pass
print("fusion3d tests passed")
