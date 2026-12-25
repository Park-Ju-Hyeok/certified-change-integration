/* Host test of the streaming API (uses libc/libm; the library itself does not).
 *   gcc -std=c99 -O2 -ffp-contract=off test_stream.c libcci_cert.a -lm -o test_stream && ./test_stream
 * Random AND worst-case trajectories that obey the assumed limits must stay inside the streamed bound at
 * every sample. This is testing, not proof. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "cci_stream.h"

static unsigned long long rs = 88172645463325252ULL;
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) / 9007199254740992.0; }
static double sym(void) { return 2 * rnd() - 1; }
static long checks, fails;
static void check(int ok) { checks++; if (!ok) fails++; }
static double clip(double x, double a, double b) { return x < a ? a : x > b ? b : x; }

#define EV 0.3
#define ETH 0.035
#define ACC 3.0
#define BRK 8.0
#define VMAX 40.0
#define YAW 0.5
#define TOL 1e-7                 /* quadrature error of the simulated truth */

static void norm3(double a[3]) { double n = sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]); a[0] /= n; a[1] /= n; a[2] /= n; }

/* shrink < 1 is a negative control: the engine is told smaller sensor errors than the truth has */
static void vehicles(int runs, double shrink) {
    static cci_distance_state ds; static cci_planar_state ps; static cci_spatial_state ss;
    double phi[24], dirs[3 * 40];
    int r, i, k, q;
    for (i = 0; i < 24; i++) phi[i] = 6.283185307179586 * i / 24;
    for (i = 0; i < 40; i++) { for (q = 0; q < 3; q++) dirs[3*i+q] = sym(); norm3(dirs + 3*i); }
    for (r = 0; r < runs; r++) {
        int worst = r % 2;                        /* odd runs: extreme errors and extreme manoeuvres */
        double v = 5 + 20 * rnd(), th = sym(), t = 0, u[3] = {1, 0, 0}, axis[3], x = 0, y = 0, z[3] = {0, 0, 0}, dist = 0;
        double a = ACC, om = YAW, cone = 0.02 + 0.1 * rnd();
        cci_planar_cfg pc = { EV * shrink, ETH * shrink, ACC, BRK, VMAX, YAW, 0.05 };
        cci_spatial_cfg sc = { EV * shrink, ACC, BRK, VMAX, YAW, 0.05 };
        for (k = 0; k < 120; k++) {
            double yv = v + EV * (worst ? -1 : sym()), yh = th + ETH * (worst ? -0.999 : sym()), um[3], e[3], c, s, dot;
            double dt;
            for (q = 0; q < 3; q++) e[q] = sym();
            dot = e[0]*u[0] + e[1]*u[1] + e[2]*u[2];
            for (q = 0; q < 3; q++) e[q] -= dot * u[q];
            norm3(e);
            c = cos(cone * (worst ? 0.999 : rnd())); s = sqrt(1 - c * c);
            for (q = 0; q < 3; q++) um[q] = c * u[q] + s * e[q];
            if (k == 0) {
                check(cci_distance_init(&ds, BRK, ACC, VMAX, EV * shrink, t, yv) == CCI_OK || shrink < 1);
                check(cci_planar_init(&ps, &pc, phi, 24, t, yv, yh) == CCI_OK || shrink < 1);
                check(cci_spatial_init(&ss, &sc, dirs, 40, t, yv, um, cone) == CCI_OK || shrink < 1);
            } else {
                int rd = cci_distance_step(&ds, t, yv), rp = cci_planar_step(&ps, t, yv, yh);
                int rq = cci_spatial_step(&ss, t, yv, um, cone);
                if (shrink == 1) check(rd == CCI_OK && rp == CCI_OK && rq == CCI_OK);
                if (rd == CCI_OK) check(dist >= ds.lo - TOL && dist <= ds.hi + TOL);
                if (rp == CCI_OK) for (i = 0; i < 24; i++) check(cos(phi[i]) * x + sin(phi[i]) * y <= ps.H[i] + TOL);
                if (rq == CCI_OK) for (i = 0; i < 40; i++)
                    check(dirs[3*i]*z[0] + dirs[3*i+1]*z[1] + dirs[3*i+2]*z[2] <= ss.H[i] + TOL);
            }
            /* advance the truth with constant acceleration and turn rate on fine substeps */
            dt = worst ? 0.1 : 0.02 + 0.6 * rnd() * rnd();
            if (!worst) { a = -BRK + (ACC + BRK) * rnd(); om = YAW * sym(); }
            for (q = 0; q < 3; q++) axis[q] = sym();
            dot = axis[0]*u[0] + axis[1]*u[1] + axis[2]*u[2];
            for (q = 0; q < 3; q++) axis[q] -= dot * u[q];
            norm3(axis);
            for (q = 0; q < 400; q++) {
                double h = dt / 400, v1 = clip(v + a * h, 0, VMAX), vm = 0.5 * (v + v1), thm = th + 0.5 * om * h;
                double ang = 0.5 * om * h, um2[3], ax = axis[0], w[3];
                dist += vm * h; x += vm * cos(thm) * h; y += vm * sin(thm) * h;
                w[0] = axis[1]*u[2] - axis[2]*u[1]; w[1] = axis[2]*u[0] - ax*u[2]; w[2] = ax*u[1] - axis[1]*u[0];
                for (i = 0; i < 3; i++) um2[i] = cos(ang) * u[i] + sin(ang) * w[i];
                for (i = 0; i < 3; i++) z[i] += vm * um2[i] * h;
                ang = om * h; for (i = 0; i < 3; i++) u[i] = cos(ang) * u[i] + sin(ang) * w[i];
                norm3(u); v = v1; th += om * h;
            }
            t += dt;
        }
    }
}

static void orbit(void) {
    static cci_orbit_state s; static double w[6000], H[64][3001];
    double B[10] = { 500, 530, 0, .01, .003, 1500, 1520, -.005, 0, 0 }, d[3 * 8];
    int i, k, cas;
    for (cas = 0; cas < 5; cas++) {
        cci_orbit_cfg c = { 6778137, {0, -1000, 0}, {.1, 0, .05}, 10, .02, 1e-5, 2800, 6000, .03, .035, .5, 2800 };
        int nb = cas == 0 ? 0 : 2, same = 0, total = 0; double lowest = 0, highest = 0;
        if (cas == 2) c.timing = 0;
        if (cas == 3) { c.timing = 3; c.m = 1400; }
        if (cas == 4) { c.timing = 40; c.m = 1400; }     /* leaves the valid range: both must refuse */
        for (i = 0; i < 8; i++) { for (k = 0; k < 3; k++) d[3*i+k] = sym(); }
        if (cas == 4) {
            int rc = cci_orbit_init(&s, &c, d, 8, B, nb);
            for (k = 0; k < c.m && rc == CCI_OK; k++) rc = cci_orbit_step(&s);
            check(rc == CCI_RANGE && cci_orbit_check(&c, B, nb, w, H[0]) == CCI_RANGE);
            continue;
        }
        check(cci_orbit_init(&s, &c, d, 8, B, nb) == CCI_OK);
        for (i = 0; i < 8; i++) check(cci_orbit(&c, d + 3*i, B, nb, w, H[i]) == CCI_OK);
        for (k = 0; k <= c.m; k++) {
            if (k) check(cci_orbit_step(&s) == CCI_OK);
            for (i = 0; i < 8; i++) {
                double diff = (s.H[i] - H[i][k]) / (1 + fabs(H[i][k]));
                if (diff < lowest) lowest = diff;
                if (diff > highest) highest = diff;
                same += s.H[i] == H[i][k]; total++;
                /* the streamed value may differ from the batch value only by rounding */
                check(diff > -1e-11 && diff < 1e-11);
            }
        }
        check(cci_orbit_step(&s) == CCI_BAD_INPUT);
        printf("  orbit case %d: (stream-batch)/(1+|batch|) in [%.1e, %.1e], identical %d/%d\n", cas, lowest, highest, same, total);
    }
}

static void errors(void) {
    static cci_planar_state s, keep; double phi[2] = {0, 1}; cci_planar_cfg c = { EV, ETH, ACC, BRK, VMAX, YAW, .05 };
    check(cci_planar_init(&s, &c, phi, CCI_STREAM_DIRS + 1, 0, 10, 0) == CCI_BAD_INPUT);
    check(cci_planar_init(&s, &c, phi, 2, 0, 10, 0) == CCI_OK);
    check(cci_planar_step(&s, 1, 10, 0) == CCI_OK);
    memcpy(&keep, &s, sizeof s);
    check(cci_planar_step(&s, 1, 10, 0) == CCI_BAD_INPUT);         /* time does not advance */
    check(cci_planar_step(&s, 2, NAN, 0) == CCI_BAD_INPUT);
    check(cci_planar_step(&s, INFINITY, 10, 0) == CCI_BAD_INPUT);
    check(memcmp(&keep, &s, sizeof s) == 0);                       /* rejected samples change nothing */
    check(cci_planar_step(&s, 1.1, 39, 0) == CCI_CONTRADICTION);   /* faster than the limits allow */
    check(cci_planar_step(&s, 2, 10, 0) == CCI_CONTRADICTION);     /* latched */
    check(cci_planar_step(&s, 1e9, 10, 0) == CCI_CONTRADICTION);
    check(cci_planar_init(&s, &c, phi, 2, 0, 10, 0) == CCI_OK);
    check(cci_planar_step(&s, 1e6, 10, 0) == CCI_OK && s.H[0] > 0); /* long gap: coarse but finishes */
    {
        static cci_orbit_state o; double d[3] = {1, 0, 0};
        cci_orbit_cfg q = { 6778137, {0, -1000, 0}, {.1, 0, .05}, 10, .02, 1e-5, 6000, 20, .03, .035, .5, 2800 };
        int rc = cci_orbit_init(&o, &q, d, 1, 0, 0), k;         /* rho too small */
        for (k = 0; k < 2800 && rc == CCI_OK; k++) rc = cci_orbit_step(&o);
        check(rc == CCI_RANGE && cci_orbit_step(&o) == CCI_RANGE);
    }
}

int main(void) {
    long f;
    vehicles(200, 1.0); printf("trajectories inside bounds: %ld checks, %ld failures\n", checks, fails); f = fails;
    orbit(); errors();
    printf("orbit and error handling: %ld failures\n", fails - f); f = fails;
    checks = fails = 0; vehicles(40, 0.0);
    printf("negative control (sensor errors hidden from the engine): %ld violations, must be > 0\n", fails);
    if (!fails) f++;
    printf("state bytes: distance %zu, planar %zu, spatial %zu, orbit %zu\n", sizeof(cci_distance_state),
           sizeof(cci_planar_state), sizeof(cci_spatial_state), sizeof(cci_orbit_state));
    printf("%s\n", f ? "FAILED" : "PASSED");
    return f != 0;
}
