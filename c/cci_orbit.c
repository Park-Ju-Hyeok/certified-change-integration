#include "cci_stream.h"
#include "cci_iv.h"

#define MU 3.986004418e14                               /* taken as exact: part of the model */

typedef struct { iv n, dt, a; } orb_;

static int setup_(const cci_orbit_cfg *g, const double *burns, int nburn, orb_ *o) {
    iv r, n2; int i; double s;
    s = g->r0 + g->dr + g->dv + g->amax + g->T + g->rho + g->mag_err + g->point_err + g->timing;
    for (i = 0; i < 3; i++) s += abs_(g->x0[i]) + abs_(g->v0[i]);
    for (i = 0; i < 5 * nburn; i++) s += abs_(burns[i]);
    if (!finite_(s) || !(g->r0 > 1e6) || !(g->T > 0) || g->m < 1 || nburn < 0) return CCI_BAD_INPUT;
    if (!(g->dr >= 0 && g->dv >= 0 && g->amax >= 0 && g->mag_err >= 0 && g->point_err >= 0 && g->timing >= 0 && g->rho >= 0))
        return CCI_BAD_INPUT;
    if (g->rho > 0.01 * g->r0) return CCI_RANGE;
    r = pt(g->r0); n2 = divi(pt(MU), mul(mul(r, r), r));
    o->n = mk(sqrtd(n2.lo), sqrtu(n2.hi));
    o->dt = divi(pt(g->T), pt((double)g->m));
    o->a = add(pt(g->amax), divi(mul(mul(pt(4), n2), mul(pt(g->rho), pt(g->rho))), r));
    return CCI_OK;
}
/* k_r = d . Phi_rr(t), k_v = d . Phi_rv(t) */
static void kernel_sc_(const double d[3], iv n, iv nt, iv c, iv s, iv kr[3], iv kv[3]) {
    iv one = pt(1), d0 = pt(d[0]), d1 = pt(d[1]), d2 = pt(d[2]);
    iv sn, cn;
    sn = divi(s, n); cn = divi(mul(pt(2), sub(one, c)), n);
    if (kr) {
        kr[0] = add(mul(d0, sub(pt(4), mul(pt(3), c))), mul(d1, mul(pt(6), sub(s, nt))));
        kr[1] = d1; kr[2] = mul(d2, c);
    }
    kv[0] = sub(mul(d0, sn), mul(d1, cn));
    kv[1] = add(mul(d0, cn), mul(d1, divi(sub(mul(pt(4), s), mul(pt(3), nt)), n)));
    kv[2] = mul(d2, sn);
}
static void kernel_(const double d[3], iv n, iv t, iv kr[3], iv kv[3]) {
    iv nt = mul(n, t), s, c;
    cos_sin_(nt, &c, &s);
    kernel_sc_(d, n, nt, c, s, kr, kv);
}
/* d . psi(tau) . u, psi = integral of Phi_rv, tau clipped at 0 */
static iv psi_(const double d[3], const double *u, iv n, iv tau) {
    iv s, c, nt, n2 = mul(n, n), p, q, z, t2, out;
    if (tau.hi <= 0) return pt(0);
    if (tau.lo < 0) tau.lo = 0;
    nt = mul(n, tau); cos_sin_(nt, &c, &s);
    p = divi(sub(pt(1), c), n2);                                     /* xx and zz */
    q = divi(mul(pt(2), sub(nt, s)), n2);                            /* xy, yx = -xy */
    t2 = mul(tau, tau);
    z = sub(divi(mul(pt(4), sub(pt(1), c)), n2), mul(pt(1.5), t2));  /* yy */
    out = mul(pt(d[0]), add(mul(p, pt(u[0])), mul(q, pt(u[1]))));
    out = add(out, mul(pt(d[1]), sub(mul(z, pt(u[1])), mul(q, pt(u[0])))));
    return add(out, mul(pt(d[2]), mul(p, pt(u[2]))));
}
static double norm3u_(const iv v[3]) {
    double s = 0, m; int i;
    for (i = 0; i < 3; i++) { m = max_(abs_(v[i].lo), abs_(v[i].hi)); s = addu(s, mulu(m, m)); }
    return sqrtu(s);
}
static int overlap_(iv cell_from, iv cell_to, double lo, double hi) { return cell_from.lo < hi && cell_to.hi > lo; }

/* upper bound of the acceleration error caused by burns in cell j */
static double burn_err_(const cci_orbit_cfg *g, const double *burns, int nburn, iv a, iv b) {
    double e = 0; int i, k;
    for (i = 0; i < nburn; i++) {
        const double *q = burns + 5 * i; double ta = q[0], tb = q[1], s2 = 0, size, sh;
        for (k = 2; k < 5; k++) s2 = addu(s2, mulu(q[k], q[k]));
        size = sqrtu(s2);
        sh = sin_iv(mul(pt(0.5), pt(g->point_err))).hi;
        if (overlap_(a, b, subd(ta, g->timing), addu(tb, g->timing)))
            e = addu(e, mulu(size, addu(g->mag_err, mulu(2, max_(sh, 0)))));
        if (g->timing > 0 && (overlap_(a, b, subd(ta, g->timing), addu(ta, g->timing)) ||
                              overlap_(a, b, subd(tb, g->timing), addu(tb, g->timing))))
            e = addu(e, size);
    }
    return e;
}

/* upper bound of the integral of |d . Phi_rv| over a grid cell, from the value at its centre */
static double cell_(const iv mv[3], double dlen, double dt) {
    return mulu(addu(norm3u_(mv), divu(mulu(mulu(7.1, dlen), dt), 4)), dt);
}
/* support at time t without the burn execution error */
static double point_(const cci_orbit_cfg *g, const double d[3], iv n, iv t, const iv kr[3], const iv kv[3],
                     double a, double integral, const double *burns, int nburn) {
    double h = 0; int i;
    for (i = 0; i < 3; i++) {
        h = addu(h, add(mul(kr[i], pt(g->x0[i])), mul(kv[i], pt(g->v0[i]))).hi);
        h = addu(h, mulu(max_(abs_(kr[i].lo), abs_(kr[i].hi)), g->dr));
        h = addu(h, mulu(max_(abs_(kv[i].lo), abs_(kv[i].hi)), g->dv));
    }
    h = addu(h, mulu(a, integral));
    for (i = 0; i < nburn; i++) {
        const double *q = burns + 5 * i;
        h = addu(h, sub(psi_(d, q + 2, n, sub(t, pt(q[0]))), psi_(d, q + 2, n, sub(t, pt(q[1])))).hi);
    }
    return h;
}

int cci_orbit(const cci_orbit_cfg *g, const double d[3], const double *burns, int nburn, double *work, double *H) {
    orb_ o; int rc, k, j, i; double dlen, d2 = 0, integral = 0, *err;
    if ((rc = setup_(g, burns, nburn, &o)) != CCI_OK) return rc;
    for (i = 0; i < 3; i++) { if (!finite_(d[i])) return CCI_BAD_INPUT; d2 = addu(d2, mulu(d[i], d[i])); }
    dlen = sqrtu(d2); err = work + g->m;
    for (j = 0; j < g->m; j++)
        err[j] = nburn ? burn_err_(g, burns, nburn, mul(pt((double)j), o.dt), mul(pt((double)j + 1), o.dt)) : 0;
    for (k = 0; k <= g->m; k++) {
        iv t = mul(pt((double)k), o.dt), kr[3], kv[3]; double h;
        if (k) {
            /* cell k-1: midpoint value plus Lipschitz constant 7.1 |d| times dt/4 bounds the average */
            iv mid = mul(pt((double)k - 0.5), o.dt), mv[3]; double cell;
            kernel_(d, o.n, mid, 0, mv);
            cell = cell_(mv, dlen, o.dt.hi);
            work[k-1] = cell; integral = addu(integral, cell);
        }
        kernel_(d, o.n, t, kr, kv);
        h = point_(g, d, o.n, t, kr, kv, o.a.hi, integral, burns, nburn);
        if (nburn) for (j = 0; j < k; j++) if (err[j] > 0) h = addu(h, mulu(err[j], work[k-1-j]));
        H[k] = h;
    }
    return CCI_OK;
}

int cci_orbit_check(const cci_orbit_cfg *g, const double *burns, int nburn, double *work, double *H) {
    double s2 = 0; int a, sign, k, rc;
    for (a = 0; a < 3; a++) {
        double worst = 0;
        for (sign = -1; sign <= 1; sign += 2) {
            double d[3] = {0, 0, 0}; d[a] = sign;
            if ((rc = cci_orbit(g, d, burns, nburn, work, H)) != CCI_OK) return rc;
            for (k = 0; k <= g->m; k++) worst = max_(worst, H[k]);
        }
        s2 = addu(s2, mulu(worst, worst));
    }
    return sqrtu(s2) < g->rho ? CCI_OK : CCI_RANGE;
}

/* Streaming. The batch function convolves the burn error of every past cell with the kernel: O(k) at step k.
 * Here that error is split into at most three windows of consecutive cells with a constant value per burn:
 *   sum over j in window of value * cell[k-1-j] = value * (sum of cell[lag] over a sliding range of lags).
 * The range changes by at most one entry at each end per step, and cell[lag] is a closed formula, so the sum
 * is updated in O(1). sum is rounded up; the entry that leaves is the very number that entered, so sum stays
 * an upper bound of the exact sum. */
typedef struct { iv nt, c, s; } trig_at_;

static trig_at_ at_time_(iv n, iv t) {
    trig_at_ r; r.nt = mul(n, t); cos_sin_(r.nt, &r.c, &r.s); return r;
}
static double cell_at_(const double d[3], double dlen, iv n, const trig_at_ *a, double dt) {
    iv mv[3]; kernel_sc_(d, n, a->nt, a->c, a->s, 0, mv); return cell_(mv, dlen, dt);
}
static void set_window_(cci_window_ *w, double lo, double hi, double value) {
    w->lo = lo; w->hi = hi; w->value = value; w->first = -1; w->end = -1;
}
static double length_(const double d[3]) {
    double d2 = 0; int i;
    for (i = 0; i < 3; i++) d2 = addu(d2, mulu(d[i], d[i]));
    return sqrtu(d2);
}
/* trigonometry shared by all directions at one step */
typedef struct {
    iv n, t; trig_at_ mid, now, in[3 * CCI_STREAM_BURNS], out[3 * CCI_STREAM_BURNS];
    int has_in[3 * CCI_STREAM_BURNS], has_out[3 * CCI_STREAM_BURNS];
} step_ctx_;

static double orbit_dir_(const cci_orbit_state *s, const step_ctx_ *x, const double d[3], double dlen,
                         double *integral, double *sum) {
    iv kr[3], kv[3]; double h; int j;
    *integral = addu(*integral, cell_at_(d, dlen, x->n, &x->mid, s->dt_hi));
    kernel_sc_(d, x->n, x->now.nt, x->now.c, x->now.s, kr, kv);
    h = point_(&s->cfg, d, x->n, x->t, kr, kv, s->accel_hi, *integral, s->burns, s->nburn);
    for (j = 0; j < s->nwin; j++) {
        if (x->has_in[j]) sum[j] = addu(sum[j], cell_at_(d, dlen, x->n, &x->in[j], s->dt_hi));
        if (x->has_out[j]) sum[j] = subu(sum[j], cell_at_(d, dlen, x->n, &x->out[j], s->dt_hi));
        if (sum[j] > 0) h = addu(h, mulu(s->win[j].value, sum[j]));
    }
    return h;
}

/* separation implied by the six axis directions must stay below rho, or the linearisation term is not valid */
static int separation_(cci_orbit_state *s, const double h[6]) {
    double s2 = 0; int a;
    for (a = 0; a < 3; a++) {
        s->worst[a] = max_(s->worst[a], max_(h[2*a], h[2*a+1]));
        s2 = addu(s2, mulu(s->worst[a], s->worst[a]));
    }
    return sqrtu(s2) < s->cfg.rho ? CCI_OK : CCI_RANGE;
}
static void axis_(int i, double d[3]) { d[0] = d[1] = d[2] = 0; d[i / 2] = i % 2 ? 1 : -1; }

int cci_orbit_init(cci_orbit_state *s, const cci_orbit_cfg *g, const double *dirs, int ndirs,
                   const double *burns, int nburn) {
    orb_ o; iv kr[3], kv[3], t = pt(0); double h[6], d[3], sh; int rc, i, j, k;
    s->status = CCI_BAD_INPUT;
    if (ndirs < 1 || ndirs > CCI_STREAM_DIRS || nburn < 0 || nburn > CCI_STREAM_BURNS) return CCI_BAD_INPUT;
    if ((rc = setup_(g, burns, nburn, &o)) != CCI_OK) return s->status = rc;
    for (i = 0; i < 3 * ndirs; i++) if (!finite_(dirs[i])) return CCI_BAD_INPUT;
    s->cfg.r0 = g->r0; s->cfg.dr = g->dr; s->cfg.dv = g->dv; s->cfg.amax = g->amax; s->cfg.T = g->T;
    s->cfg.rho = g->rho; s->cfg.mag_err = g->mag_err; s->cfg.point_err = g->point_err;
    s->cfg.timing = g->timing; s->cfg.m = g->m;
    for (i = 0; i < 3; i++) { s->cfg.x0[i] = g->x0[i]; s->cfg.v0[i] = g->v0[i]; s->worst[i] = 0; }
    for (i = 0; i < 5 * nburn; i++) s->burns[i] = burns[i];
    s->nburn = nburn; s->ndirs = ndirs; s->k = 0; s->nwin = 3 * nburn;
    s->n_lo = o.n.lo; s->n_hi = o.n.hi; s->dt_lo = o.dt.lo; s->dt_hi = o.dt.hi; s->accel_hi = o.a.hi;
    for (i = 0; i < nburn; i++) {                 /* the same terms as burn_err_ */
        const double *q = burns + 5 * i; double ta = q[0], tb = q[1], s2 = 0, size;
        for (k = 2; k < 5; k++) s2 = addu(s2, mulu(q[k], q[k]));
        size = sqrtu(s2);
        sh = sin_iv(mul(pt(0.5), pt(g->point_err))).hi;
        set_window_(&s->win[3*i], subd(ta, g->timing), addu(tb, g->timing),
                    mulu(size, addu(g->mag_err, mulu(2, max_(sh, 0)))));
        /* timing == 0: empty windows */
        set_window_(&s->win[3*i+1], subd(ta, g->timing), addu(ta, g->timing), g->timing > 0 ? size : 0);
        set_window_(&s->win[3*i+2], subd(tb, g->timing), addu(tb, g->timing), g->timing > 0 ? size : 0);
    }
    for (i = 0; i < ndirs; i++) {
        for (j = 0; j < 3; j++) s->dirs[3*i+j] = dirs[3*i+j];
        s->dlen[i] = length_(dirs + 3*i); s->integral[i] = 0;
        for (j = 0; j < s->nwin; j++) s->sum[i][j] = 0;
        kernel_(dirs + 3*i, o.n, t, kr, kv);
        s->H[i] = point_(g, dirs + 3*i, o.n, t, kr, kv, o.a.hi, 0, burns, nburn);
    }
    for (i = 0; i < 6; i++) {
        axis_(i, d); s->axis_integral[i] = 0;
        for (j = 0; j < s->nwin; j++) s->axis_sum[i][j] = 0;
        kernel_(d, o.n, t, kr, kv);
        h[i] = point_(g, d, o.n, t, kr, kv, o.a.hi, 0, burns, nburn);
    }
    return s->status = separation_(s, h);
}

int cci_orbit_step(cci_orbit_state *s) {
    step_ctx_ x; iv dt; double h[6], d[3]; int i, j, k;
    if (s->status != CCI_OK) return s->status;
    if (s->k >= s->cfg.m) return CCI_BAD_INPUT;
    k = s->k + 1; dt = mk(s->dt_lo, s->dt_hi);
    x.n = mk(s->n_lo, s->n_hi); x.t = mul(pt((double)k), dt);
    x.mid = at_time_(x.n, mul(pt((double)k - 0.5), dt));
    x.now = at_time_(x.n, x.t);
    for (j = 0; j < s->nwin; j++) {
        cci_window_ *w = &s->win[j];
        int inside = w->value > 0 && overlap_(mul(pt((double)(k - 1)), dt), mul(pt((double)(k - 1) + 1), dt), w->lo, w->hi);
        if (inside && w->first < 0) w->first = k - 1;
        if (!inside && w->first >= 0 && w->end < 0) w->end = k - 1;
        x.has_in[j] = w->first >= 0; x.has_out[j] = w->end >= 0;
        if (x.has_in[j]) x.in[j] = at_time_(x.n, mul(pt((double)(k - 1 - w->first) + 0.5), dt));
        if (x.has_out[j]) x.out[j] = at_time_(x.n, mul(pt((double)(k - 1 - w->end) + 0.5), dt));
    }
    for (i = 0; i < s->ndirs; i++)
        s->H[i] = orbit_dir_(s, &x, s->dirs + 3*i, s->dlen[i], &s->integral[i], s->sum[i]);
    for (i = 0; i < 6; i++) {
        axis_(i, d);
        h[i] = orbit_dir_(s, &x, d, length_(d), &s->axis_integral[i], s->axis_sum[i]);
    }
    s->k = k;
    return s->status = separation_(s, h);
}
