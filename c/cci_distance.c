#include "cci_stream.h"
#include "cci_iv.h"

/* Upper bound of the integral of the largest function with slope in [-fall, rise], 0 <= f <= cap,
 * f(t_i) <= hi_i. u receives upper bounds of its node values. */
static double upper_(const double *t, int n, double *u, double fall, double rise, double cap) {
    double total = 0; int i, j, a, b;
    for (i = 0; i < n; i++) u[i] = min_(u[i], cap);
    for (i = 1; i < n; i++) u[i] = min_(u[i], addu(u[i-1], mulu(rise, subu(t[i], t[i-1]))));
    for (i = n - 2; i >= 0; i--) u[i] = min_(u[i], addu(u[i+1], mulu(fall, subu(t[i+1], t[i]))));
    for (i = 0; i < n - 1; i++) {
        /* The integrand is min of three affine functions on [0,d]. Using ANY one of them on a piece gives an
         * upper bound, so the breakpoints only affect tightness and need no error analysis. */
        double d = subu(t[i+1], t[i]), c[5]; int m = 2;
        c[0] = 0; c[1] = d;
        if (rise + fall > 0) c[m++] = (u[i+1] - u[i] + fall * d) / (rise + fall);
        if (rise > 0) c[m++] = (cap - u[i]) / rise;
        if (fall > 0) c[m++] = d - (cap - u[i+1]) / fall;
        for (a = 1; a < m; a++) {                     /* clip and sort */
            double x = c[a] > d ? d : (c[a] > 0 ? c[a] : 0);
            for (b = a; b > 0 && c[b-1] > x; b--) c[b] = c[b-1];
            c[b] = x;
        }
        for (j = 0; j + 1 < m; j++) {
            double p = c[j], q = c[j+1], s = 0.5 * p + 0.5 * q, best = 0; int k, pick = -1;
            iv off, slope, w, f;
            if (q <= p) continue;
            for (k = 0; k < 3; k++) {
                double val = k == 0 ? cap : (k == 1 ? u[i] + rise * s : u[i+1] + fall * (d - s));
                if (pick < 0 || val < best) { best = val; pick = k; }
            }
            if (pick == 0) { off = pt(cap); slope = pt(0); }
            else if (pick == 1) { off = pt(u[i]); slope = pt(rise); }
            else { off = add(pt(u[i+1]), mul(pt(fall), pt(d))); slope = pt(-fall); }
            w = sub(pt(q), pt(p));
            f = add(off, mul(slope, mul(pt(0.5), add(pt(p), pt(q)))));   /* value at the piece centre */
            total = addu(total, mul(w, f).hi);
        }
    }
    return total;
}

int cci_distance(const double *t, const double *v, int n, double brake, double accel, double vmax,
                 double err, double *work, double *lo, double *hi) {
    double *u = work, *w = work + n, up, rest; int i;
    if (n < 2 || !(brake >= 0 && accel >= 0 && err >= 0 && vmax >= 0) || !finite_(brake + accel + err + vmax))
        return CCI_BAD_INPUT;
    for (i = 0; i < n; i++) {
        if (!finite_(t[i]) || !finite_(v[i]) || (i && !(t[i] > t[i-1]))) return CCI_BAD_INPUT;
        u[i] = addu(v[i], err);
        w[i] = subu(vmax, subd(v[i], err));
        if (u[i] < 0 || w[i] < 0) return CCI_CONTRADICTION;
    }
    up = upper_(t, n, u, brake, accel, vmax);
    rest = upper_(t, n, w, accel, brake, vmax);       /* same problem for vmax - v */
    for (i = 0; i < n; i++) if (u[i] < subd(vmax, w[i]) - 1e-9) return CCI_CONTRADICTION;
    *hi = up;
    *lo = subd(muld(vmax, subd(t[n-1], t[0])), rest);
    if (*lo < 0) *lo = 0;
    return CCI_OK;
}

int cci_distance_init(cci_distance_state *s, double brake, double accel, double vmax, double err,
                      double t, double v) {
    double u, w;
    s->status = CCI_BAD_INPUT;
    if (!(brake >= 0 && accel >= 0 && err >= 0 && vmax >= 0) || !finite_(brake + accel + err + vmax)
        || !finite_(t) || !finite_(v)) return CCI_BAD_INPUT;
    u = addu(v, err); w = subu(vmax, subd(v, err));
    if (u < 0 || w < 0) return s->status = CCI_CONTRADICTION;
    u = min_(u, vmax); w = min_(w, vmax);
    if (u < subd(vmax, w) - 1e-9) return s->status = CCI_CONTRADICTION;
    s->brake = brake; s->accel = accel; s->vmax = vmax; s->err = err;
    s->t0 = t; s->t = t; s->u = u; s->w = w; s->total = 0; s->rest = 0; s->lo = 0; s->hi = 0;
    return s->status = CCI_OK;
}

int cci_distance_step(cci_distance_state *s, double t, double v) {
    double tt[2], u[2], w[2], up, rest, lo;
    if (s->status != CCI_OK) return s->status;
    if (!finite_(t) || !finite_(v) || !(t > s->t) || !finite_(t - s->t0)) return CCI_BAD_INPUT;
    tt[0] = s->t; tt[1] = t; u[0] = s->u; w[0] = s->w;
    u[1] = addu(v, s->err); w[1] = subu(s->vmax, subd(v, s->err));
    if (u[1] < 0 || w[1] < 0) return s->status = CCI_CONTRADICTION;
    /* two nodes: upper_ propagates forward (and one step back, which only affects this interval) */
    up = upper_(tt, 2, u, s->brake, s->accel, s->vmax);
    rest = upper_(tt, 2, w, s->accel, s->brake, s->vmax);
    if (u[1] < subd(s->vmax, w[1]) - 1e-9 || u[0] < subd(s->vmax, w[0]) - 1e-9) return s->status = CCI_CONTRADICTION;
    s->total = addu(s->total, up); s->rest = addu(s->rest, rest);
    s->t = t; s->u = u[1]; s->w = w[1];
    lo = subd(muld(s->vmax, subd(t, s->t0)), s->rest);
    s->lo = lo < 0 ? 0 : lo; s->hi = s->total;
    return CCI_OK;
}
