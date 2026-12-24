/* Rounding-safe position and distance enclosures. C99, no library calls, no dynamic memory.
 *
 * "Rounding-safe" means: floating-point rounding cannot make a returned upper bound smaller (or a lower
 * bound larger) than the value of the stated formula. It says NOTHING about whether the sensor and motion
 * limits you pass in are true. Requires IEEE 754 binary64, round-to-nearest (the default), no flush-to-zero,
 * no -ffast-math, no extended intermediate precision. */
#ifndef CCI_CERT_H
#define CCI_CERT_H

#define CCI_OK 0
#define CCI_BAD_INPUT 1          /* non-finite, unsorted or negative where not allowed */
#define CCI_CONTRADICTION 2      /* readings provably contradict the limits */
#define CCI_RANGE 3              /* orbit: separation bound exceeds rho, linearisation term not valid */

/* Distance from a speed log. work: 2*n doubles. Exact inputs are assumed. */
int cci_distance(const double *t, const double *v, int n, double brake, double accel, double vmax,
                 double err, double *work, double *lo, double *hi);

/* 2-D: speed and CONTINUOUS (unwrapped) heading logs. work: 4*n + 4*nphi doubles. H[i] bounds
 * x cos(phi[i]) + y sin(phi[i]) at the last reading time. */
typedef struct { double ev, eth, accel, brake, vmax, yaw, dt; } cci_planar_cfg;
int cci_planar(const double *t, const double *speed, const double *heading, int n, const cci_planar_cfg *cfg,
               const double *phi, int nphi, double *work, double *H);

/* 3-D: speed log, direction of motion u[3*i..3*i+2] (any length, non-zero), cone half-angle [rad] per reading.
 * work: 2*n doubles. H[i] bounds dirs[3*i..] . position at the last reading time. */
typedef struct { double ev, accel, brake, vmax, turn, dt; } cci_spatial_cfg;
int cci_spatial(const double *t, const double *speed, const double *u, const double *cone, int n,
                const cci_spatial_cfg *cfg, const double *dirs, int ndirs, double *work, double *H);

/* Clohessy-Wiltshire tube. H[k] bounds d . position at time k*T/m, k = 0..m (grid instants only).
 * work: 2*m doubles. burns: nburn rows of {start, stop, ax, ay, az}. The term 4 n^2 rho^2 / r0 for the
 * linearisation error is an ESTIMATE taken from the model, not proved by this code. */
typedef struct { double r0, x0[3], v0[3], dr, dv, amax, T, rho, mag_err, point_err, timing; int m; } cci_orbit_cfg;
int cci_orbit(const cci_orbit_cfg *cfg, const double d[3], const double *burns, int nburn, double *work, double *H);
/* largest separation implied by the tube; must be < rho for the H values to be valid */
int cci_orbit_check(const cci_orbit_cfg *cfg, const double *burns, int nburn, double *work, double *H_tmp);

#endif
