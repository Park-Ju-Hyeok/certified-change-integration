#include "cci_cert.h"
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
static void kernel_(const double d[3], iv n, iv t, iv kr[3], iv kv[3]) {
    iv nt = mul(n, t), s = sin_iv(nt), c = cos_iv(nt), one = pt(1), d0 = pt(d[0]), d1 = pt(d[1]), d2 = pt(d[2]);
    iv sn = divi(s, n), cn = divi(mul(pt(2), sub(one, c)), n);
    if (kr) {
        kr[0] = add(mul(d0, sub(pt(4), mul(pt(3), c))), mul(d1, mul(pt(6), sub(s, nt))));
        kr[1] = d1; kr[2] = mul(d2, c);
    }
    kv[0] = sub(mul(d0, sn), mul(d1, cn));
    kv[1] = add(mul(d0, cn), mul(d1, divi(sub(mul(pt(4), s), mul(pt(3), nt)), n)));
    kv[2] = mul(d2, sn);
}
/* d . psi(tau) . u, psi = integral of Phi_rv, tau clipped at 0 */
static iv psi_(const double d[3], const double *u, iv n, iv tau) {
    iv s, c, nt, n2 = mul(n, n), p, q, z, t2, out;
    if (tau.hi <= 0) return pt(0);
    if (tau.lo < 0) tau.lo = 0;
    nt = mul(n, tau); s = sin_iv(nt); c = cos_iv(nt);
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

int cci_orbit(const cci_orbit_cfg *g, const double d[3], const double *burns, int nburn, double *work, double *H) {
    orb_ o; int rc, k, j, i; double dlen, d2 = 0, integral = 0, *err;
    if ((rc = setup_(g, burns, nburn, &o)) != CCI_OK) return rc;
    for (i = 0; i < 3; i++) { if (!finite_(d[i])) return CCI_BAD_INPUT; d2 = addu(d2, mulu(d[i], d[i])); }
    dlen = sqrtu(d2); err = work + g->m;
    for (j = 0; j < g->m; j++)
        err[j] = nburn ? burn_err_(g, burns, nburn, mul(pt((double)j), o.dt), mul(pt((double)j + 1), o.dt)) : 0;
    for (k = 0; k <= g->m; k++) {
        iv t = mul(pt((double)k), o.dt), kr[3], kv[3]; double h = 0, b;
        if (k) {
            /* cell k-1: midpoint value plus Lipschitz constant 7.1 |d| times dt/4 bounds the average */
            iv mid = mul(pt((double)k - 0.5), o.dt), mv[3]; double cell;
            kernel_(d, o.n, mid, 0, mv);
            cell = mulu(addu(norm3u_(mv), divu(mulu(mulu(7.1, dlen), o.dt.hi), 4)), o.dt.hi);
            work[k-1] = cell; integral = addu(integral, cell);
        }
        kernel_(d, o.n, t, kr, kv);
        for (i = 0; i < 3; i++) {
            h = addu(h, add(mul(kr[i], pt(g->x0[i])), mul(kv[i], pt(g->v0[i]))).hi);
            h = addu(h, mulu(max_(abs_(kr[i].lo), abs_(kr[i].hi)), g->dr));
            h = addu(h, mulu(max_(abs_(kv[i].lo), abs_(kv[i].hi)), g->dv));
        }
        b = o.a.hi; h = addu(h, mulu(b, integral));
        for (i = 0; i < nburn; i++) {
            const double *q = burns + 5 * i;
            h = addu(h, sub(psi_(d, q + 2, o.n, sub(t, pt(q[0]))), psi_(d, q + 2, o.n, sub(t, pt(q[1])))).hi);
        }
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
