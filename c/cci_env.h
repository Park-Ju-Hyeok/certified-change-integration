/* Rate-limited envelopes and cell geometry shared by the 2-D and 3-D engines. */
#ifndef CCI_ENV_H
#define CCI_ENV_H
#include "cci_iv.h"
#include "cci_stream.h"

static inline int times_ok_(const double *t, int n) {
    int i;
    if (n < 2) return 0;
    for (i = 0; i < n; i++) if (!finite_(t[i]) || (i && !(t[i] > t[i-1]))) return 0;
    return 1;
}
static inline int envelope_(const double *t, const double *y, int n, double err, double rise, double fall,
                     double lo_cap, double hi_cap, double *lo, double *hi) {
    int i;
    for (i = 0; i < n; i++) {
        if (!finite_(y[i])) return CCI_BAD_INPUT;
        hi[i] = min_(addu(y[i], err), hi_cap); lo[i] = max_(subd(y[i], err), lo_cap);
    }
    for (i = 1; i < n; i++) {
        double d = subu(t[i], t[i-1]);
        hi[i] = min_(hi[i], addu(hi[i-1], mulu(rise, d))); lo[i] = max_(lo[i], subd(lo[i-1], mulu(fall, d)));
    }
    for (i = n - 2; i >= 0; i--) {
        double d = subu(t[i+1], t[i]);
        hi[i] = min_(hi[i], addu(hi[i+1], mulu(fall, d))); lo[i] = max_(lo[i], subd(lo[i+1], mulu(rise, d)));
    }
    for (i = 0; i < n; i++) if (lo[i] > hi[i] + 1e-9) return CCI_CONTRADICTION;
    return CCI_OK;
}
/* bounds of the envelope at a time known to lie in m, using the readings k and k+1 (each is valid alone) */
static inline iv at_(const double *t, const double *lo, const double *hi, int k, iv m, double rise, double fall,
              double lo_cap, double hi_cap) {
    double a = max_(subu(m.hi, t[k]), 0), b = max_(subu(t[k+1], m.lo), 0);
    double a0 = max_(subu(t[k], m.lo), 0), b0 = max_(subu(m.hi, t[k+1]), 0);     /* outside [t_k, t_k+1] */
    double U = min_(addu(hi[k], max_(mulu(rise, a), mulu(fall, a0))), addu(hi[k+1], max_(mulu(fall, b), mulu(rise, b0))));
    double L = max_(subd(lo[k], max_(mulu(fall, a), mulu(rise, a0))), subd(lo[k+1], max_(mulu(rise, b), mulu(fall, b0))));
    return mk(max_(L, lo_cap), min_(U, hi_cap));
}
static inline int cells_(const double *t, int n, double dt, long *count, iv *width) {
    double q, T = t[n-1] - t[0];
    if (!(dt > 0) || !finite_(dt)) return CCI_BAD_INPUT;
    q = T / dt + 0.5;
    if (!(q < 2e9)) return CCI_BAD_INPUT;
    *count = (long)q; if (*count < 1) *count = 1;
    *width = divi(sub(pt(t[n-1]), pt(t[0])), pt((double)*count));
    return CCI_OK;
}
/* add (v bound) * factor * width to H, rounding up */
static inline double accumulate_(double H, double factor, iv speed, iv width) {
    double p = mulu(factor >= 0 ? speed.hi : speed.lo, factor);
    return addu(H, mulu(p, p >= 0 ? width.hi : width.lo));
}

/* ---- shared by the streaming engines ---- */
/* one step of the forward (causal) envelope; t0 -> t1 */
static inline int forward_(double t0, double t1, double lo0, double hi0, double y, double err, double rise,
                           double fall, double lo_cap, double hi_cap, double *lo, double *hi) {
    double d = subu(t1, t0);
    *hi = min_(min_(addu(y, err), hi_cap), addu(hi0, mulu(rise, d)));
    *lo = max_(max_(subd(y, err), lo_cap), subd(lo0, mulu(fall, d)));
    return *lo > *hi + 1e-9 ? CCI_CONTRADICTION : CCI_OK;
}
/* split [t0, t1] into at most CCI_STREAM_CELLS cells of length about dt or less */
static inline int step_cells_(double t0, double t1, double dt, int *count, iv *width) {
    double q = (t1 - t0) / dt; int n;
    if (!finite_(t1 - t0)) return CCI_BAD_INPUT;
    if (!(q < CCI_STREAM_CELLS)) n = CCI_STREAM_CELLS;
    else { n = (int)q; if (n < q) n++; if (n < 1) n = 1; }
    *count = n; *width = divi(sub(pt(t1), pt(t0)), pt((double)n));
    return CCI_OK;
}
#endif
