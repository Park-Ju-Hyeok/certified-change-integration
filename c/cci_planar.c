#include "cci_env.h"

int cci_planar(const double *t, const double *speed, const double *heading, int n, const cci_planar_cfg *g,
               const double *phi, int nphi, double *work, double *H) {
    double *vl = work, *vu = work + n, *hl, *hu, *trig, h, widen, turn; long cnt, c; iv w; int i, k = 0, rc;
    if (!times_ok_(t, n) || nphi < 1) return CCI_BAD_INPUT;
    hl = work + 2 * n; hu = work + 3 * n;
    if (!(g->ev >= 0 && g->eth >= 0 && g->accel >= 0 && g->brake >= 0 && g->vmax >= 0 && g->yaw >= 0)) return CCI_BAD_INPUT;
    if ((rc = cells_(t, n, g->dt, &cnt, &w)) != CCI_OK) return rc;
    if ((rc = envelope_(t, speed, n, g->ev, g->accel, g->brake, 0, g->vmax, vl, vu)) != CCI_OK) return rc;
    if ((rc = envelope_(t, heading, n, g->eth, g->yaw, g->yaw, -DBL_MAX, DBL_MAX, hl, hu)) != CCI_OK) return rc;
    h = mulu(0.5, w.hi); widen = mulu(max_(g->accel, g->brake), h); turn = mulu(g->yaw, h);
    trig = work + 4 * n;
    for (i = 0; i < nphi; i++) {
        iv cp, sp;
        if (!finite_(phi[i])) return CCI_BAD_INPUT;
        cp = cos_iv(pt(phi[i])); sp = sin_iv(pt(phi[i])); H[i] = 0;
        trig[4*i] = cp.lo; trig[4*i+1] = cp.hi; trig[4*i+2] = sp.lo; trig[4*i+3] = sp.hi;
    }
    for (c = 0; c < cnt; c++) {
        iv mid = add(pt(t[0]), mul(pt((double)c + 0.5), w)), v, th, cl, sl, cu, su; double lo, hi;
        while (k < n - 2 && t[k+1] <= mid.lo) k++;
        v = at_(t, vl, vu, k, mid, g->accel, g->brake, 0, g->vmax);
        v.lo = max_(subd(v.lo, widen), 0); v.hi = addu(v.hi, widen);
        th = at_(t, hl, hu, k, mid, g->yaw, g->yaw, -DBL_MAX, DBL_MAX);
        lo = subd(th.lo, turn); hi = addu(th.hi, turn);
        cl = cos_iv(pt(lo)); sl = sin_iv(pt(lo)); cu = cos_iv(pt(hi)); su = sin_iv(pt(hi));
        for (i = 0; i < nphi; i++) {
            iv cp = mk(trig[4*i], trig[4*i+1]), sp = mk(trig[4*i+2], trig[4*i+3]);
            double up2 = 2 * up_(PI_LO), num, a, b, best = 1;
            /* does [lo - phi, hi - phi] possibly contain a multiple of 2 pi? */
            num = subu(hi, phi[i]); a = divu(num, num >= 0 ? 2 * PI_LO : up2);
            num = subd(lo, phi[i]); b = dn_(num / (num >= 0 ? up2 : 2 * PI_LO));
            if (a - b < 1 && abs_(a) < 1e15) {
                long long z = (long long)a; if ((double)z > a) z--;           /* floor(a) */
                if ((double)z < b)
                    best = min_(1, max_(add(mul(cl, cp), mul(sl, sp)).hi, add(mul(cu, cp), mul(su, sp)).hi));
            }
            H[i] = accumulate_(H[i], best, v, w);
        }
    }
    return CCI_OK;
}
