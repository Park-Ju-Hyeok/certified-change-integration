#include "cci_env.h"

/* add the contribution of one cell to every direction */
static inline void planar_cell_(iv v, iv th, double turn, iv w, const double *phi, const double *trig,
                                int nphi, double *H) {
    iv cl, sl, cu, su; double lo, hi; int i;
    lo = subd(th.lo, turn); hi = addu(th.hi, turn);
    cos_sin2_(pt(lo), pt(hi), &cl, &sl, &cu, &su);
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
        cos_sin_(pt(phi[i]), &cp, &sp); H[i] = 0;
        trig[4*i] = cp.lo; trig[4*i+1] = cp.hi; trig[4*i+2] = sp.lo; trig[4*i+3] = sp.hi;
    }
    for (c = 0; c < cnt; c++) {
        iv mid = add(pt(t[0]), mul(pt((double)c + 0.5), w)), v, th;
        while (k < n - 2 && t[k+1] <= mid.lo) k++;
        v = at_(t, vl, vu, k, mid, g->accel, g->brake, 0, g->vmax);
        v.lo = max_(subd(v.lo, widen), 0); v.hi = addu(v.hi, widen);
        th = at_(t, hl, hu, k, mid, g->yaw, g->yaw, -DBL_MAX, DBL_MAX);
        planar_cell_(v, th, turn, w, phi, trig, nphi, H);
    }
    return CCI_OK;
}

int cci_planar_init(cci_planar_state *s, const cci_planar_cfg *g, const double *phi, int nphi,
                    double t, double speed, double heading) {
    double vlo, vhi; int i;
    s->status = CCI_BAD_INPUT;
    if (nphi < 1 || nphi > CCI_STREAM_DIRS || !finite_(t) || !finite_(speed) || !finite_(heading)) return CCI_BAD_INPUT;
    if (!(g->ev >= 0 && g->eth >= 0 && g->accel >= 0 && g->brake >= 0 && g->vmax >= 0 && g->yaw >= 0 && g->dt > 0)
        || !finite_(g->ev + g->eth + g->accel + g->brake + g->vmax + g->yaw + g->dt)) return CCI_BAD_INPUT;
    for (i = 0; i < nphi; i++) if (!finite_(phi[i])) return CCI_BAD_INPUT;
    vhi = min_(addu(speed, g->ev), g->vmax); vlo = max_(subd(speed, g->ev), 0);
    if (vlo > vhi + 1e-9) return s->status = CCI_CONTRADICTION;
    s->cfg.ev = g->ev; s->cfg.eth = g->eth; s->cfg.accel = g->accel; s->cfg.brake = g->brake;
    s->cfg.vmax = g->vmax; s->cfg.yaw = g->yaw; s->cfg.dt = g->dt;
    s->t = t; s->vlo = vlo; s->vhi = vhi; s->hlo = subd(heading, g->eth); s->hhi = addu(heading, g->eth);
    for (i = 0; i < nphi; i++) {
        iv cp, sp;
        cos_sin_(pt(phi[i]), &cp, &sp);
        s->phi[i] = phi[i]; s->H[i] = 0;
        s->trig[4*i] = cp.lo; s->trig[4*i+1] = cp.hi; s->trig[4*i+2] = sp.lo; s->trig[4*i+3] = sp.hi;
    }
    s->ndirs = nphi;
    return s->status = CCI_OK;
}

int cci_planar_step(cci_planar_state *s, double t, double speed, double heading) {
    const cci_planar_cfg *g = &s->cfg;
    double tt[2], vl[2], vu[2], hl[2], hu[2], h, widen, turn; iv w; int c, cnt;
    if (s->status != CCI_OK) return s->status;
    if (!finite_(t) || !(t > s->t) || !finite_(speed) || !finite_(heading)) return CCI_BAD_INPUT;
    if (step_cells_(s->t, t, g->dt, &cnt, &w) != CCI_OK) return CCI_BAD_INPUT;
    tt[0] = s->t; tt[1] = t; vl[0] = s->vlo; vu[0] = s->vhi; hl[0] = s->hlo; hu[0] = s->hhi;
    if (forward_(s->t, t, vl[0], vu[0], speed, g->ev, g->accel, g->brake, 0, g->vmax, &vl[1], &vu[1]) != CCI_OK
        || forward_(s->t, t, hl[0], hu[0], heading, g->eth, g->yaw, g->yaw, -DBL_MAX, DBL_MAX, &hl[1], &hu[1]) != CCI_OK)
        return s->status = CCI_CONTRADICTION;
    h = mulu(0.5, w.hi); widen = mulu(max_(g->accel, g->brake), h); turn = mulu(g->yaw, h);
    for (c = 0; c < cnt; c++) {
        iv mid = add(pt(tt[0]), mul(pt((double)c + 0.5), w)), v, th;
        v = at_(tt, vl, vu, 0, mid, g->accel, g->brake, 0, g->vmax);
        v.lo = max_(subd(v.lo, widen), 0); v.hi = addu(v.hi, widen);
        th = at_(tt, hl, hu, 0, mid, g->yaw, g->yaw, -DBL_MAX, DBL_MAX);
        planar_cell_(v, th, turn, w, s->phi, s->trig, s->ndirs, s->H);
    }
    s->t = t; s->vlo = vl[1]; s->vhi = vu[1]; s->hlo = hl[1]; s->hhi = hu[1];
    return CCI_OK;
}
