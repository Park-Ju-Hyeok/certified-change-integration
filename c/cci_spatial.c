#include "cci_env.h"

/* upper bound of cos(max(0, angle - c)) from an upper bound d of cos(angle) */
static double gapcos_(double d, iv cc, iv sc) {
    double s; iv r;
    if (d >= cc.lo) return 1;                          /* the direction may lie inside the cone */
    if (d < -1) d = -1;
    s = sqrtu(subu(1, d == 0 ? 0 : muld(d, d)));
    r = add(mul(pt(d), cc), mul(mk(dn_(dn_(s)), s), sc));
    return min_(r.hi, 1);
}

int cci_spatial(const double *t, const double *speed, const double *u, const double *cone, int n,
                const cci_spatial_cfg *g, const double *dirs, int ndirs, double *work, double *H) {
    double *vl = work, *vu, h, widen; long cnt, c; iv w; int i, j, a, k = 0, rc;
    if (!times_ok_(t, n) || ndirs < 1) return CCI_BAD_INPUT;
    vu = work + n;
    if (!(g->ev >= 0 && g->accel >= 0 && g->brake >= 0 && g->vmax >= 0 && g->turn >= 0)) return CCI_BAD_INPUT;
    for (i = 0; i < n; i++) {
        double s = abs_(u[3*i]) + abs_(u[3*i+1]) + abs_(u[3*i+2]);
        if (!(cone[i] >= 0) || !finite_(s) || !(s > 1e-100 && s < 1e100)) return CCI_BAD_INPUT;
    }
    if ((rc = cells_(t, n, g->dt, &cnt, &w)) != CCI_OK) return rc;
    if ((rc = envelope_(t, speed, n, g->ev, g->accel, g->brake, 0, g->vmax, vl, vu)) != CCI_OK) return rc;
    h = mulu(0.5, w.hi); widen = mulu(max_(g->accel, g->brake), h);
    for (i = 0; i < ndirs; i++) H[i] = 0;
    for (c = 0; c < cnt; c++) {
        iv mid = add(pt(t[0]), mul(pt((double)c + 0.5), w)), v, cc[2], sc[2]; int open[2];
        while (k < n - 2 && t[k+1] <= mid.lo) k++;
        v = at_(t, vl, vu, k, mid, g->accel, g->brake, 0, g->vmax);
        v.lo = max_(subd(v.lo, widen), 0); v.hi = addu(v.hi, widen);
        for (j = 0; j < 2; j++) {
            int r = k + j;
            double away = max_(max_(subu(mid.hi, t[r]), subu(t[r], mid.lo)), 0);
            double ang = addu(cone[r], mulu(g->turn, addu(away, h)));
            open[j] = !(ang < PI_LO);
            if (!open[j]) { cc[j] = cos_iv(pt(ang)); sc[j] = sin_iv(pt(ang)); }
        }
        for (i = 0; i < ndirs; i++) {
            const double *d = dirs + 3 * i; iv nn = pt(0); double nlen, best = 1;
            for (a = 0; a < 3; a++) nn = add(nn, mul(pt(d[a]), pt(d[a])));
            nlen = sqrtu(nn.hi);
            for (j = 0; j < 2; j++) {
                const double *x = u + 3 * (k + j); iv dot = pt(0), uu = pt(0); double den, cosd;
                if (open[j] || nlen == 0) continue;
                for (a = 0; a < 3; a++) { dot = add(dot, mul(pt(d[a]), pt(x[a]))); uu = add(uu, mul(pt(x[a]), pt(x[a]))); }
                den = dot.hi >= 0 ? muld(sqrtd(nn.lo), sqrtd(uu.lo)) : mulu(nlen, sqrtu(uu.hi));
                if (!(den > 0)) continue;
                cosd = min_(divu(dot.hi, den), 1);
                best = min_(best, gapcos_(cosd, cc[j], sc[j]));
            }
            /* support of the unit direction, scaled by the length of d */
            H[i] = accumulate_(H[i], mulu(best >= 0 ? nlen : dn_(dn_(sqrtd(nn.lo))), best), v, w);
        }
    }
    return CCI_OK;
}
