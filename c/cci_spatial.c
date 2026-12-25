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
static void load_(double *gd, double *gslo, double *gshi, const double *x, const double *dirs, int nd,
                  const double *nlen, const double *lenlo) {
    int i, a; iv uu = pt(0); double ulo, uhi;
    for (a = 0; a < 3; a++) uu = add(uu, mul(pt(x[a]), pt(x[a])));
    ulo = sqrtd(uu.lo); uhi = sqrtu(uu.hi);
    for (i = 0; i < nd; i++) {
        const double *d = dirs + 3 * i; iv dot = pt(0); double den, cosd, s;
        /* 2 = "gives no restriction": it is >= any cosine bound, so the reading is skipped below */
        gd[i] = 2; gslo[i] = 0; gshi[i] = 0;
        if (nlen[i] == 0) continue;
        for (a = 0; a < 3; a++) dot = add(dot, mul(pt(d[a]), pt(x[a])));
        den = dot.hi >= 0 ? muld(lenlo[i], ulo) : mulu(nlen[i], uhi);
        if (!(den > 0)) continue;
        cosd = min_(divu(dot.hi, den), 1);
        if (cosd < -1) cosd = -1;
        s = sqrtu(subu(1, cosd == 0 ? 0 : muld(cosd, cosd)));
        gd[i] = cosd; gslo[i] = dn_(dn_(s)); gshi[i] = s;
    }
}

static inline void lengths_(iv nn, double *nlen, double *lenlo, double *lenneg) {
    *nlen = sqrtu(nn.hi); *lenlo = sqrtd(nn.lo); *lenneg = dn_(dn_(*lenlo));
}
/* best[i] = min(best[i], upper bound of cos(max(0, angle - cone))); unchanged if the direction may lie inside */
static inline void apply_cone_(const double *gd, const double *gslo, const double *gshi, iv cc, iv sc,
                               int nd, double *best) {
    int i;
    for (i = 0; i < nd; i++) {
        double d = gd[i], x, y, z;
        if (d >= cc.lo) continue;
        x = up_(max_(d * cc.lo, d * cc.hi));
        y = max_(gslo[i] * sc.lo, gslo[i] * sc.hi);
        z = max_(gshi[i] * sc.lo, gshi[i] * sc.hi);
        best[i] = min_(best[i], addu(x, up_(max_(y, z))));
    }
}
/* support of the unit direction, scaled by the length of d, times speed and width */
static inline void accumulate_dirs_(const double *best, const double *nlen, const double *lenneg, iv v, iv w,
                                    int nd, double *H) {
    int i;
    for (i = 0; i < nd; i++)
        H[i] = accumulate_(H[i], mulu(best[i] >= 0 ? nlen[i] : lenneg[i], best[i]), v, w);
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
                lengths_(nn, &nlen[i], &lenlo[i], &lenneg[i]);
            }
            gap[0].reading = gap[1].reading = -1;
            for (m = 0; m < nc; m++) {
                const cell_ *e = &cell[m]; double best[CCI_DIRS];
                for (i = 0; i < nd; i++) best[i] = 1;
                for (j = 0; j < 2; j++) {
                    int r = e->k + j; gap_ *q = &gap[r & 1]; iv cc, sc;
                    if (e->open[j]) continue;
                    if (q->reading != r) { load_(q->d, q->slo, q->shi, u + 3 * r, db, nd, nlen, lenlo); q->reading = r; }
                    cc = e->cc[j]; sc = e->sc[j];
                    apply_cone_(q->d, q->slo, q->shi, cc, sc, nd, best);
                }
                accumulate_dirs_(best, nlen, lenneg, e->v, w, nd, Hb);
            }
        }
    }
    return CCI_OK;
}

static int reading_ok_(const double u[3], double cone) {
    double s = abs_(u[0]) + abs_(u[1]) + abs_(u[2]);
    return cone >= 0 && finite_(s) && s > 1e-100 && s < 1e100;
}

int cci_spatial_init(cci_spatial_state *s, const cci_spatial_cfg *g, const double *dirs, int ndirs,
                     double t, double speed, const double u[3], double cone) {
    double vlo, vhi; int i, a, i0;
    s->status = CCI_BAD_INPUT;
    if (ndirs < 1 || ndirs > CCI_STREAM_DIRS || !finite_(t) || !finite_(speed) || !reading_ok_(u, cone))
        return CCI_BAD_INPUT;
    if (!(g->ev >= 0 && g->accel >= 0 && g->brake >= 0 && g->vmax >= 0 && g->turn >= 0 && g->dt > 0)
        || !finite_(g->ev + g->accel + g->brake + g->vmax + g->turn + g->dt)) return CCI_BAD_INPUT;
    for (i = 0; i < 3 * ndirs; i++) if (!finite_(dirs[i])) return CCI_BAD_INPUT;
    vhi = min_(addu(speed, g->ev), g->vmax); vlo = max_(subd(speed, g->ev), 0);
    if (vlo > vhi + 1e-9) return s->status = CCI_CONTRADICTION;
    s->cfg.ev = g->ev; s->cfg.accel = g->accel; s->cfg.brake = g->brake; s->cfg.vmax = g->vmax;
    s->cfg.turn = g->turn; s->cfg.dt = g->dt;
    s->t = t; s->vlo = vlo; s->vhi = vhi; s->cone = cone; s->ndirs = ndirs; s->slot = 0;
    for (i = 0; i < ndirs; i++) {
        iv nn = pt(0);
        for (a = 0; a < 3; a++) { s->dirs[3*i+a] = dirs[3*i+a]; nn = add(nn, mul(pt(dirs[3*i+a]), pt(dirs[3*i+a]))); }
        lengths_(nn, &s->nlen[i], &s->lenlo[i], &s->lenneg[i]);
        s->H[i] = 0;
    }
    for (i0 = 0; i0 < ndirs; i0 += CCI_DIRS)
        load_(s->gd[0] + i0, s->gslo[0] + i0, s->gshi[0] + i0, u, s->dirs + 3 * i0,
              ndirs - i0 < CCI_DIRS ? ndirs - i0 : CCI_DIRS, s->nlen + i0, s->lenlo + i0);
    return s->status = CCI_OK;
}

int cci_spatial_step(cci_spatial_state *s, double t, double speed, const double u[3], double cone) {
    const cci_spatial_cfg *g = &s->cfg;
    double tt[2], vl[2], vu[2], cn[2], h, widen; iv w; int c, cnt, i, i0, j, old = s->slot, slot[2];
    if (s->status != CCI_OK) return s->status;
    if (!finite_(t) || !(t > s->t) || !finite_(speed) || !reading_ok_(u, cone)) return CCI_BAD_INPUT;
    if (step_cells_(s->t, t, g->dt, &cnt, &w) != CCI_OK) return CCI_BAD_INPUT;
    tt[0] = s->t; tt[1] = t; vl[0] = s->vlo; vu[0] = s->vhi; cn[0] = s->cone; cn[1] = cone;
    if (forward_(s->t, t, vl[0], vu[0], speed, g->ev, g->accel, g->brake, 0, g->vmax, &vl[1], &vu[1]) != CCI_OK)
        return s->status = CCI_CONTRADICTION;
    slot[0] = old; slot[1] = 1 - old;
    for (i0 = 0; i0 < s->ndirs; i0 += CCI_DIRS)     /* angles to the new reading; the old ones are kept */
        load_(s->gd[slot[1]] + i0, s->gslo[slot[1]] + i0, s->gshi[slot[1]] + i0, u, s->dirs + 3 * i0,
              s->ndirs - i0 < CCI_DIRS ? s->ndirs - i0 : CCI_DIRS, s->nlen + i0, s->lenlo + i0);
    h = mulu(0.5, w.hi); widen = mulu(max_(g->accel, g->brake), h);
    for (c = 0; c < cnt; c++) {
        iv mid = add(pt(tt[0]), mul(pt((double)c + 0.5), w)), v, cc[2], sc[2]; int open[2];
        v = at_(tt, vl, vu, 0, mid, g->accel, g->brake, 0, g->vmax);
        v.lo = max_(subd(v.lo, widen), 0); v.hi = addu(v.hi, widen);
        for (j = 0; j < 2; j++) {
            double away = max_(max_(subu(mid.hi, tt[j]), subu(tt[j], mid.lo)), 0);
            double ang = addu(cn[j], mulu(g->turn, addu(away, h)));
            open[j] = !(ang < PI_LO);
            if (!open[j]) cos_sin_(pt(ang), &cc[j], &sc[j]);
        }
        for (i0 = 0; i0 < s->ndirs; i0 += CCI_DIRS) {
            int nd = s->ndirs - i0 < CCI_DIRS ? s->ndirs - i0 : CCI_DIRS; double best[CCI_DIRS];
            for (i = 0; i < nd; i++) best[i] = 1;
            for (j = 0; j < 2; j++)
                if (!open[j])
                    apply_cone_(s->gd[slot[j]] + i0, s->gslo[slot[j]] + i0, s->gshi[slot[j]] + i0, cc[j], sc[j], nd, best);
            accumulate_dirs_(best, s->nlen + i0, s->lenneg + i0, v, w, nd, s->H + i0);
        }
    }
    s->t = t; s->vlo = vl[1]; s->vhi = vu[1]; s->cone = cone; s->slot = 1 - old;
    return CCI_OK;
}
