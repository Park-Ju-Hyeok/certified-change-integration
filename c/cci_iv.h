/* Interval primitives. Each operation is computed in round-to-nearest and then moved one unit in the last
 * place outward; the exact result lies within half a unit, so it is enclosed. */
#ifndef CCI_IV_H
#define CCI_IV_H
#include <float.h>
#include <stdint.h>
#ifdef __FAST_MATH__
#error "cci_cert must not be compiled with -ffast-math"
#endif
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD != 0
#error "extended intermediate precision is not supported (use SSE2 or a true binary64 FPU)"
#endif

typedef struct { double lo, hi; } iv;

static inline int finite_(double x) { return x - x == 0.0; }

static inline double step_(double x, int up) {               /* next double toward +inf (up) or -inf */
    union { double d; uint64_t u; } c;
    if (x != x) return x;
    if (x == 0.0) { c.u = 1; return up ? c.d : -c.d; }
    c.d = x;
    if (!finite_(x) && ((x > 0) == (up != 0))) return x;
    if ((x > 0) == (up != 0)) c.u += 1; else c.u -= 1;
    return c.d;
}
static inline double up_(double x) { return step_(x, 1); }
static inline double dn_(double x) { return step_(x, 0); }
static inline double max_(double a, double b) { return a > b ? a : b; }
static inline double min_(double a, double b) { return a < b ? a : b; }
static inline double abs_(double a) { return a < 0 ? -a : a; }

static inline double addu(double a, double b) { return up_(a + b); }
static inline double addd(double a, double b) { return dn_(a + b); }
static inline double subu(double a, double b) { return up_(a - b); }
static inline double subd(double a, double b) { return dn_(a - b); }
static inline double mulu(double a, double b) { return up_(a * b); }
static inline double muld(double a, double b) { return dn_(a * b); }
static inline double divu(double a, double b) { return up_(a / b); }

static inline iv pt(double x) { iv r; r.lo = x; r.hi = x; return r; }
static inline iv mk(double lo, double hi) { iv r; r.lo = lo; r.hi = hi; return r; }
static inline iv add(iv a, iv b) { return mk(addd(a.lo, b.lo), addu(a.hi, b.hi)); }
static inline iv sub(iv a, iv b) { return mk(subd(a.lo, b.hi), subu(a.hi, b.lo)); }
static inline iv neg(iv a) { return mk(-a.hi, -a.lo); }
static inline iv mul(iv a, iv b) {
    double p = a.lo * b.lo, q = a.lo * b.hi, r = a.hi * b.lo, s = a.hi * b.hi;
    return mk(dn_(min_(min_(p, q), min_(r, s))), up_(max_(max_(p, q), max_(r, s))));
}
static inline iv divi(iv a, iv b) {                          /* b must be strictly positive */
    return mul(a, mk(dn_(1.0 / b.hi), up_(1.0 / b.lo)));
}

static inline double sqrt_guess_(double x) {
    union { double d; uint64_t u; } c; double s; int i;
    c.d = x; c.u = (c.u >> 1) + ((uint64_t)511 << 52) + ((uint64_t)1 << 51) / 2; s = c.d;
    for (i = 0; i < 8; i++) s = 0.5 * (s + x / s);
    return s;
}
static inline double sqrtu(double x) {                       /* smallest verified upper bound near sqrt(x) */
    double s;
    if (x <= 0) return 0;
    if (x < 1e-280) return 1e-140;
    if (!finite_(x)) return x;
    s = sqrt_guess_(x);
    while (muld(s, s) < x) s = up_(s);
    return s;
}
static inline double sqrtd(double x) {
    double s;
    if (x < 1e-280 || !finite_(x)) return 0;
    s = sqrt_guess_(x);
    while (mulu(s, s) > x) s = dn_(s);
    return s;
}

#define PI_LO 3.141592653589793                       /* the double just below pi */
static inline iv pi_iv(void) { return mk(PI_LO, up_(PI_LO)); }

/* cos (shift = 0) or sin (shift = 1) at a point |r| <= 4, Taylor series with remainder bound */
static inline iv series_(double r, int shift) {
    iv x = pt(r), x2 = mul(x, x), term = shift ? x : pt(1.0), sum = term; int k; double rem;
    for (k = 1; k <= 16; k++) {
        double d = (double)((2 * k + shift - 1) * (2 * k + shift));
        term = neg(divi(mul(term, x2), pt(d)));
        sum = add(sum, term);
    }
    /* alternating series with decreasing terms here: the tail is at most the last term added */
    rem = max_(abs_(term.lo), abs_(term.hi));
    return mk(subd(sum.lo, rem), addu(sum.hi, rem));
}
static inline iv trig_(iv x, int shift) {
    double mid = 0.5 * x.lo + 0.5 * x.hi, rad = up_(max_(x.hi - mid, mid - x.lo)), q, rm, rr; long long k; iv r, v;
    if (!finite_(mid) || abs_(mid) > 1e8 || rad > 1.0) return mk(-1, 1);
    q = mid / (2 * PI_LO); k = (long long)(q < 0 ? q - 0.5 : q + 0.5);
    r = sub(pt(mid), mul(pt(2.0 * (double)k), pi_iv()));
    rm = 0.5 * r.lo + 0.5 * r.hi; rr = up_(max_(r.hi - rm, rm - r.lo));
    v = series_(rm, shift);
    rad = addu(rad, rr);                              /* sin and cos are 1-Lipschitz */
    return mk(max_(subd(v.lo, rad), -1.0), min_(addu(v.hi, rad), 1.0));
}
static inline iv cos_iv(iv x) { return trig_(x, 0); }
static inline iv sin_iv(iv x) { return trig_(x, 1); }
#endif
