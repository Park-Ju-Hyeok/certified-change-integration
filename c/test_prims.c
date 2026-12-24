/* exports the interval primitives for testing */
#include "cci_iv.h"
void t_sqrt(double x, double *o) { o[0] = sqrtd(x); o[1] = sqrtu(x); }
void t_cos(double a, double b, double *o) { iv r = cos_iv(mk(a, b)); o[0] = r.lo; o[1] = r.hi; }
void t_sin(double a, double b, double *o) { iv r = sin_iv(mk(a, b)); o[0] = r.lo; o[1] = r.hi; }
