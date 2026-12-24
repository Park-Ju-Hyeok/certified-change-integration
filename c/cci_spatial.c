#include "cci_env.h"

/* Work is done in blocks held on the stack: CCI_CELLS cells x CCI_DIRS directions. Quantities that depend
 * only on the cell (speed, cone) are computed once per cell, and quantities that depend only on the direction
 * and the reading (angle between them, square roots) once per block and reading. Smaller values save stack. */
#ifndef CCI_CELLS
#define CCI_CELLS 32
#endif
#ifndef CCI_DIRS
#define CCI_DIRS 32
#endif

typedef struct { iv v, cc[2], sc[2]; int k, open[2]; } cell_;
typedef struct { int reading; double d[CCI_DIRS], slo[CCI_DIRS], shi[CCI_DIRS]; } gap_;

/* cosine of the angle between each direction and reading r, and the matching sine */
static void load_(gap_ *g, int r, const double *x, const double *dirs, int nd,
                  const double *nlen, const double *lenlo) {
    int i, a; iv uu = pt(0); double ulo, uhi;
    for (a = 0; a < 3; a++) uu = add(uu, mul(pt(x[a]), pt(x[a])));
    ulo = sqrtd(uu.lo); uhi = sqrtu(uu.hi);
    g->reading = r;
    for (i = 0; i < nd; i++) {
        const double *d = dirs + 3 * i; iv dot = pt(0); double den, cosd, s;
        /* 2 = "gives no restriction": it is >= any cosine bound, so the reading is skipped below */
        g->d[i] = 2; g->slo[i] = 0; g->shi[i] = 0;
        if (nlen[i] == 0) continue;
        for (a = 0; a < 3; a++) dot = add(dot, mul(pt(d[a]), pt(x[a])));
        den = dot.hi >= 0 ? muld(lenlo[i], ulo) : mulu(nlen[i], uhi);
        if (!(den > 0)) continue;
        cosd = min_(divu(dot.hi, den), 1);
        if (cosd < -1) cosd = -1;
        s = sqrtu(subu(1, cosd == 0 ? 0 : muld(cosd, cosd)));
        g->d[i] = cosd; g->slo[i] = dn_(dn_(s)); g->shi[i] = s;
    }
}

int cci_spatial(const double *t, const double *speed, const double *u, const double *cone, int n,
                const cci_spatial_cfg *g, const double *dirs, int ndirs, double *work, double *H) {
    double *vl = work, *vu, h, widen; long cnt, c, c0; iv w; int i, j, a, k = 0, rc, i0;
    cell_ cell[CCI_CELLS]; gap_ gap[2];
    double nlen[CCI_DIRS], lenlo[CCI_DIRS], lenneg[CCI_DIRS];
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
    for (c0 = 0; c0 < cnt; c0 += CCI_CELLS) {
        int nc = cnt - c0 < CCI_CELLS ? (int)(cnt - c0) : CCI_CELLS, m;
        for (m = 0; m < nc; m++) {
            cell_ *e = &cell[m]; double ang[2]; iv mid;
            c = c0 + m;
            mid = add(pt(t[0]), mul(pt((double)c + 0.5), w));
            while (k < n - 2 && t[k+1] <= mid.lo) k++;
            e->k = k;
            e->v = at_(t, vl, vu, k, mid, g->accel, g->brake, 0, g->vmax);
            e->v.lo = max_(subd(e->v.lo, widen), 0); e->v.hi = addu(e->v.hi, widen);
            for (j = 0; j < 2; j++) {
                int r = k + j;
                double away = max_(max_(subu(mid.hi, t[r]), subu(t[r], mid.lo)), 0);
                ang[j] = addu(cone[r], mulu(g->turn, addu(away, h)));
                e->open[j] = !(ang[j] < PI_LO);
            }
            if (!e->open[0] && !e->open[1])
                cos_sin2_(pt(ang[0]), pt(ang[1]), &e->cc[0], &e->sc[0], &e->cc[1], &e->sc[1]);
            else
                for (j = 0; j < 2; j++) if (!e->open[j]) cos_sin_(pt(ang[j]), &e->cc[j], &e->sc[j]);
        }
        for (i0 = 0; i0 < ndirs; i0 += CCI_DIRS) {
            int nd = ndirs - i0 < CCI_DIRS ? ndirs - i0 : CCI_DIRS;
            const double *db = dirs + 3 * i0; double *Hb = H + i0;
            for (i = 0; i < nd; i++) {
                const double *d = db + 3 * i; iv nn = pt(0);
                for (a = 0; a < 3; a++) nn = add(nn, mul(pt(d[a]), pt(d[a])));
                nlen[i] = sqrtu(nn.hi); lenlo[i] = sqrtd(nn.lo); lenneg[i] = dn_(dn_(lenlo[i]));
            }
            gap[0].reading = gap[1].reading = -1;
            for (m = 0; m < nc; m++) {
                const cell_ *e = &cell[m]; double best[CCI_DIRS];
                for (i = 0; i < nd; i++) best[i] = 1;
                for (j = 0; j < 2; j++) {
                    int r = e->k + j; gap_ *q = &gap[r & 1]; iv cc, sc;
                    if (e->open[j]) continue;
                    if (q->reading != r) load_(q, r, u + 3 * r, db, nd, nlen, lenlo);
                    cc = e->cc[j]; sc = e->sc[j];
                    for (i = 0; i < nd; i++) {
                        /* upper bound of cos(max(0, angle - cone)); 1 if the direction may lie inside */
                        double d = q->d[i], x, y, z;
                        if (d >= cc.lo) continue;
                        x = up_(max_(d * cc.lo, d * cc.hi));
                        y = max_(q->slo[i] * sc.lo, q->slo[i] * sc.hi);
                        z = max_(q->shi[i] * sc.lo, q->shi[i] * sc.hi);
                        best[i] = min_(best[i], addu(x, up_(max_(y, z))));
                    }
                }
                /* support of the unit direction, scaled by the length of d */
                for (i = 0; i < nd; i++)
                    Hb[i] = accumulate_(Hb[i], mulu(best[i] >= 0 ? nlen[i] : lenneg[i], best[i]), e->v, w);
            }
        }
    }
    return CCI_OK;
}
