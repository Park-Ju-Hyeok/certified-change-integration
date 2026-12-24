"""Table: function evaluations of the slope and curvature certificates, compared with SciPy quad."""
import math
from scipy.integrate import quad
import cci_engine as A, cci_curvature as B

G = lambda z: math.sqrt(math.pi) / 2 * math.erf(z)
def cases(m):
    return [("|x-1/3|", lambda x: m.absv(x - 1/3), 5/18),
            ("x^2", lambda x: x * x, 1/3),
            ("sin(10x)", lambda x: m.sin(10 * x), (1 - math.cos(10)) / 10),
            ("spike", lambda x: m.exp(-1 * m.sqr((x - 0.3) * 1000)), (G(700) - G(-300)) / 1000)]

for (name, fa, exact), (_, fb, _) in zip(cases(A), cases(B)):
    for eps in (1e-6, 1e-10):
        for label, mod, f in (("slope", A, fa), ("curvature", B, fb)):
            v, bd, n, ok = mod.integrate(f, 0.0, 1.0, eps)
            print(f"{name:9s} eps={eps:.0e} {label:9s} evals={n:7d} err={abs(v-exact):.2e} bound={bd:.2e} ok={ok}")
    r = quad(fa, 0, 1, full_output=1)
    print(f"{name:9s} quad      evals={r[2]['neval']:7d} err={abs(r[0]-exact):.2e} estimate={r[1]:.2e}")
