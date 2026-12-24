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
    c.d = x;
    /* fast path: finite and non-zero. The bit pattern moves by +1 or -1; no data-dependent sign branch. */
    if ((c.u & (~(uint64_t)0 >> 1)) - 1 < (uint64_t)0x7fefffffffffffffULL) {
        c.u += (uint64_t)1 - (((c.u >> 63) ^ (uint64_t)(up != 0) ^ 1) << 1);
        return c.d;
    }
    if (x != x) return x;
    if (x == 0.0) { c.u = 1; return up ? c.d : -c.d; }
    if ((x > 0) == (up != 0)) return x;                       /* infinity, moving further out */
    c.u -= 1; return c.d;                                     /* infinity, moving back to +-DBL_MAX */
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
    for (i = 0; i < 8; i++) { double next = 0.5 * (s + x / s); if (next == s) break; s = next; }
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

/* a * b for an interval b with b.lo > 0: the signs of a select the two products, so only two are needed.
 * Same result as mul(a, b). */
static inline iv mulpos_(iv a, iv b) {
    return mk(dn_(a.lo * (a.lo >= 0 ? b.lo : b.hi)), up_(a.hi * (a.hi >= 0 ? b.hi : b.lo)));
}

/* 1 / ((2k + shift - 1)(2k + shift)), k = 1..16, rounded to nearest by the compiler */
#define R_(k, s) (1.0 / (double)((2 * (k) + (s) - 1) * (2 * (k) + (s))))
#define ROW_(s) { R_(1,s), R_(2,s), R_(3,s), R_(4,s), R_(5,s), R_(6,s), R_(7,s), R_(8,s), \
                  R_(9,s), R_(10,s), R_(11,s), R_(12,s), R_(13,s), R_(14,s), R_(15,s), R_(16,s) }
static const double recip_[2][16] = { ROW_(0), ROW_(1) };
#undef ROW_
#undef R_

/* cos (shift = 0) or sin (shift = 1) at n <= 4 points |r| <= 4, Taylor series with remainder bound.
 * The n series are independent; running them side by side lets the processor overlap them. */
static inline void series_(int n, const double *r, const int *shift, iv *out) {
    iv x2[4], term[4], sum[4]; int k, j;
    for (j = 0; j < n; j++) {
        iv x = pt(r[j]);
        x2[j] = mul(x, x); term[j] = shift[j] ? x : pt(1.0); sum[j] = term[j];
    }
    for (k = 0; k < 16; k++)
        for (j = 0; j < n; j++) {
            double c = recip_[shift[j]][k];
            iv p = x2[j].lo > 0 ? mulpos_(term[j], x2[j]) : mul(term[j], x2[j]);
            term[j] = neg(mulpos_(p, mk(dn_(c), up_(c))));
            sum[j] = add(sum[j], term[j]);
        }
    /* alternating series with decreasing terms here: the tail is at most the last term added */
    for (j = 0; j < n; j++) {
        double rem = max_(abs_(term[j].lo), abs_(term[j].hi));
        out[j] = mk(subd(sum[j].lo, rem), addu(sum[j].hi, rem));
    }
}
/* argument reduction: x lies within *rad of *rm, modulo 2 pi. Returns 0 if only [-1, 1] can be said. */
static inline int reduce_(iv x, double *rm, double *rad) {
    double mid = 0.5 * x.lo + 0.5 * x.hi, q, rr; long long k; iv r;
    *rad = up_(max_(x.hi - mid, mid - x.lo));
    if (!finite_(mid) || abs_(mid) > 1e8 || *rad > 1.0) { *rm = 0; return 0; }
    q = mid / (2 * PI_LO); k = (long long)(q < 0 ? q - 0.5 : q + 0.5);
    r = sub(pt(mid), mul(pt(2.0 * (double)k), pi_iv()));
    *rm = 0.5 * r.lo + 0.5 * r.hi; rr = up_(max_(r.hi - *rm, *rm - r.lo));
    *rad = addu(*rad, rr);                            /* sin and cos are 1-Lipschitz */
    return 1;
}
static inline iv widen_(int ok, iv v, double rad) {
    if (!ok) return mk(-1, 1);
    return mk(max_(subd(v.lo, rad), -1.0), min_(addu(v.hi, rad), 1.0));
}
static inline iv trig_(iv x, int shift) {
    double rm, rad; iv v; int ok = reduce_(x, &rm, &rad);
    if (!ok) return mk(-1, 1);
    series_(1, &rm, &shift, &v);
    return widen_(ok, v, rad);
}
/* cos and sin of two arguments at once: identical results to four cos_iv / sin_iv calls */
static inline void cos_sin2_(iv a, iv b, iv *ca, iv *sa, iv *cb, iv *sb) {
    static const int shift[4] = { 0, 1, 0, 1 };
    double r[4], rad[2], rm; int ok[2]; iv v[4];
    ok[0] = reduce_(a, &rm, &rad[0]); r[0] = r[1] = rm;
    ok[1] = reduce_(b, &rm, &rad[1]); r[2] = r[3] = rm;
    series_(4, r, shift, v);
    *ca = widen_(ok[0], v[0], rad[0]); *sa = widen_(ok[0], v[1], rad[0]);
    *cb = widen_(ok[1], v[2], rad[1]); *sb = widen_(ok[1], v[3], rad[1]);
}
static inline void cos_sin_(iv a, iv *c, iv *s) {
    static const int shift[2] = { 0, 1 };
    double r[2], rad, rm; int ok; iv v[2];
    ok = reduce_(a, &rm, &rad); r[0] = r[1] = rm;
    series_(2, r, shift, v);
    *c = widen_(ok, v[0], rad); *s = widen_(ok, v[1], rad);
}
static inline iv cos_iv(iv x) { return trig_(x, 0); }
static inline iv sin_iv(iv x) { return trig_(x, 1); }
#endif
