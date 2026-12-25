/* Incremental (streaming) versions of the engines in cci_cert.h. C99, no library calls, no dynamic memory.
 *
 * CAUSAL: a bound at time t uses only samples up to t. The batch functions also propagate later readings
 * backwards, so a streamed bound is in general LOOSER than a batch bound over the same log. It is rounded
 * outward in the same way. The motion and sensor limits are still assumptions, and nothing here is formally
 * verified.
 *
 * init() takes the configuration and the first sample; step() takes one more sample. Return codes are those of
 * cci_cert.h:
 *   CCI_BAD_INPUT      the sample is ignored; the state still describes the time of the last accepted sample.
 *   CCI_CONTRADICTION, CCI_RANGE (orbit)
 *                      an assumption is broken. The state latches: every later step returns the same code and
 *                      H must not be used any more. Call init() again.
 * H, lo and hi refer to the time of the LAST ACCEPTED SAMPLE, not to "now".
 *
 * The work of one step is bounded: (cells per step) x (directions), cells per step <= CCI_STREAM_CELLS. A long
 * sample gap gives coarser cells (still an upper bound, only looser).
 *
 * The macros below change the struct layout: compile the library and its callers with the same values. */
#ifndef CCI_STREAM_H
#define CCI_STREAM_H
#include "cci_cert.h"

#ifndef CCI_STREAM_DIRS
#define CCI_STREAM_DIRS 128          /* most directions a state can hold */
#endif
#ifndef CCI_STREAM_CELLS
#define CCI_STREAM_CELLS 64          /* most integration cells per step */
#endif
#ifndef CCI_STREAM_BURNS
#define CCI_STREAM_BURNS 8           /* most planned burns (orbit) */
#endif

typedef struct {
    double brake, accel, vmax, err;
    double t0, t, u, w, total, rest;          /* u, w: envelopes of v and of vmax - v at time t */
    double lo, hi;                            /* RESULT: distance travelled since t0 */
    int status;
} cci_distance_state;
int cci_distance_init(cci_distance_state *s, double brake, double accel, double vmax, double err, double t, double v);
int cci_distance_step(cci_distance_state *s, double t, double v);

typedef struct {
    cci_planar_cfg cfg;
    double t, vlo, vhi, hlo, hhi;
    double phi[CCI_STREAM_DIRS], trig[4 * CCI_STREAM_DIRS];
    double H[CCI_STREAM_DIRS];                /* RESULT: support in direction phi[i] */
    int ndirs, status;
} cci_planar_state;
/* heading must be continuous (unwrapped), as for cci_planar */
int cci_planar_init(cci_planar_state *s, const cci_planar_cfg *cfg, const double *phi, int nphi,
                    double t, double speed, double heading);
int cci_planar_step(cci_planar_state *s, double t, double speed, double heading);

typedef struct {
    cci_spatial_cfg cfg;
    double t, vlo, vhi, cone;
    double dirs[3 * CCI_STREAM_DIRS], nlen[CCI_STREAM_DIRS], lenlo[CCI_STREAM_DIRS], lenneg[CCI_STREAM_DIRS];
    double gd[2][CCI_STREAM_DIRS], gslo[2][CCI_STREAM_DIRS], gshi[2][CCI_STREAM_DIRS];
    double H[CCI_STREAM_DIRS];                /* RESULT: support in direction dirs[3*i..] */
    int ndirs, slot, status;
} cci_spatial_state;
int cci_spatial_init(cci_spatial_state *s, const cci_spatial_cfg *cfg, const double *dirs, int ndirs,
                     double t, double speed, const double u[3], double cone);
int cci_spatial_step(cci_spatial_state *s, double t, double speed, const double u[3], double cone);

/* Orbit: there are no sensor samples; each step advances one grid instant k*T/m. Burns are fixed at init. */
typedef struct { double lo, hi, value; int first, end; } cci_window_;     /* cells that share one burn error */
typedef struct {
    cci_orbit_cfg cfg;
    double burns[5 * CCI_STREAM_BURNS];
    double n_lo, n_hi, dt_lo, dt_hi, accel_hi;
    double dirs[3 * CCI_STREAM_DIRS], dlen[CCI_STREAM_DIRS], integral[CCI_STREAM_DIRS];
    double sum[CCI_STREAM_DIRS][3 * CCI_STREAM_BURNS];
    double H[CCI_STREAM_DIRS];                /* RESULT: support in direction dirs[3*i..] at time k*T/m */
    double axis_integral[6], axis_sum[6][3 * CCI_STREAM_BURNS], worst[3];
    cci_window_ win[3 * CCI_STREAM_BURNS];
    int ndirs, nburn, nwin, k, status;
} cci_orbit_state;
int cci_orbit_init(cci_orbit_state *s, const cci_orbit_cfg *cfg, const double *dirs, int ndirs,
                   const double *burns, int nburn);
int cci_orbit_step(cci_orbit_state *s);       /* returns CCI_BAD_INPUT once k == m */

#endif
