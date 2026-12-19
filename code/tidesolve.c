/*
 * Forced dynamical tide in the traditional approximation, one Hough branch.
 * Units: G = M = R = 1.  Tidal amplitude eps*W_lm = 1 (results scale as (eps W)^2).
 *
 * State per solution:  u = dP/rho,  xi = xi_r   (complex)
 *   u'  = (N2/g) u + (w^2 - N2) xi + Fu
 *   xi' = (g/c2 - 2/r) xi + (lam/(r^2 w^2) - 1/c2) u + Fx
 * Solutions integrated together from r_in to r_out:
 *   H : homogeneous, Frobenius start  xi = r^alpha, u = r w^2 xi/(alpha+1)
 *   A : forcing (w^2 xr, -6 xp/r)        [coefficient h]
 *   B : forcing (w^2 xp, 0)              [coefficient m q h]
 *   C : forcing (0, -xr/r)               [coefficient g]
 * and torque integrals Z_j = int r^2 Uhat drho_j dr with Uhat = -r^2,
 *   drho = rho (u/c2 + (N2/g) xi).
 * Background quantities are cubic-Hermite interpolated from tables.
 */
#include <math.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#define NQ 7   /* N2, N2/g, g/c2, 1/c2, xr, xp, rho */
#define NS 4   /* H, A, B, C */
#define NV (NS*3)

typedef double complex cplx;

typedef struct {
    int n;
    const double *r;
    const double *f;   /* f[q*n + i] */
    const double *df;  /* derivatives d/dr */
    int last;
} bg_t;

static void bg_eval(bg_t *b, double r, double *out) {
    int n = b->n, i = b->last;
    if (r <= b->r[0]) i = 0;
    else if (r >= b->r[n - 1]) i = n - 2;
    else {
        if (!(b->r[i] <= r && r < b->r[i + 1])) {
            int lo = 0, hi = n - 1;
            while (hi - lo > 1) { int mid = (lo + hi) / 2; if (b->r[mid] <= r) lo = mid; else hi = mid; }
            i = lo;
        }
    }
    b->last = i;
    double h = b->r[i + 1] - b->r[i];
    double t = (r - b->r[i]) / h;
    double t2 = t * t, t3 = t2 * t;
    double h00 = 2 * t3 - 3 * t2 + 1, h10 = t3 - 2 * t2 + t, h01 = -2 * t3 + 3 * t2, h11 = t3 - t2;
    for (int q = 0; q < NQ; q++) {
        const double *f = b->f + (size_t)q * n, *df = b->df + (size_t)q * n;
        out[q] = h00 * f[i] + h10 * h * df[i] + h01 * f[i + 1] + h11 * h * df[i + 1];
    }
}

typedef struct { double w2, lam; } par_t;
static double fcut_r = -1.0, fcut_w = 0.02;   /* diagnostic: forcing window (off if fcut_r<0) */
void set_fcut(double r, double w) { fcut_r = r; fcut_w = w; }
static int do_ortho = 1;
static double damp_r = 2.0, damp_d = 0.0;
void set_damp(double r, double d) { damp_r = r; damp_d = d; }
static int dp_n = 0; static const double *dp_r = 0, *dp_k = 0;
void set_damp_profile(int n, const double *r, const double *k) { dp_n = n; dp_r = r; dp_k = k; }
static double dprof(double r) {
    if (dp_n < 2 || r <= dp_r[0]) return 0.0;
    if (r >= dp_r[dp_n - 1]) return dp_k[dp_n - 1];
    int lo = 0, hi = dp_n - 1;
    while (hi - lo > 1) { int mid = (lo + hi) / 2; if (dp_r[mid] <= r) lo = mid; else hi = mid; }
    double t = (r - dp_r[lo]) / (dp_r[lo + 1] - dp_r[lo]);
    return dp_k[lo] + t * (dp_k[lo + 1] - dp_k[lo]);
}
void set_ortho(int v) { do_ortho = v; }

static void rhs(bg_t *b, const par_t *p, double r, const cplx *y, cplx *dy) {
    double B[NQ];
    bg_eval(b, r, B);
    double N2 = B[0], a11 = B[1], gc2 = B[2], ic2 = B[3], xr = B[4], xp = B[5], rho = B[6];
    double dphys = dp_n ? dprof(r) * p->lam / (p->w2 * sqrt(p->w2)) : 0.0;
    cplx a12 = p->w2 - N2 * (1.0 + I * damp_d * 0.5 * (1.0 + tanh((r - damp_r) / 0.008)) - I * dphys);
    double a21 = p->lam / (r * r * p->w2) - ic2, a22 = gc2 - 2.0 / r;
    double win = (fcut_r < 0) ? 1.0 : 0.5 * (1.0 + tanh((r - fcut_r) / fcut_w));
    double Fu[NS] = {0, win * p->w2 * xr, win * p->w2 * xp, 0};
    double Fx[NS] = {0, -6.0 * win * xp / r, 0, -win * xr / r};
    double U = -r * r;
    for (int s = 0; s < NS; s++) {
        cplx u = y[3 * s], x = y[3 * s + 1];
        dy[3 * s] = a11 * u + a12 * x + Fu[s];
        dy[3 * s + 1] = a22 * x + a21 * u + Fx[s];
        dy[3 * s + 2] = r * r * U * rho * (u * ic2 + a11 * x);
    }
}

/* Dormand-Prince 5(4) coefficients */
static const double c2 = 1. / 5, c3 = 3. / 10, c4 = 4. / 5, c5 = 8. / 9;
static const double a21_ = 1. / 5;
static const double a31 = 3. / 40, a32 = 9. / 40;
static const double a41 = 44. / 45, a42 = -56. / 15, a43 = 32. / 9;
static const double a51 = 19372. / 6561, a52 = -25360. / 2187, a53 = 64448. / 6561, a54 = -212. / 729;
static const double a61 = 9017. / 3168, a62 = -355. / 33, a63 = 46732. / 5247, a64 = 49. / 176, a65 = -5103. / 18656;
static const double b1 = 35. / 384, b3 = 500. / 1113, b4 = 125. / 192, b5 = -2187. / 6784, b6 = 11. / 84;
static const double e1 = 71. / 57600, e3 = -71. / 16695, e4 = 71. / 1920, e5 = -17253. / 339200, e6 = 22. / 525, e7 = -1. / 40;

/*
 * Integrate one case.  Outputs at each of nout radii (sorted, within [r_in, r_out]):
 *   yout[(k*NV + j)] complex (u, xi, Z for each solution), with H rescalings applied
 *   consistently (H-solution and Z_H share the same scale factor, so ratios are exact).
 * Returns number of steps, or -1 on failure.
 */
int integrate_case(int n, const double *r, const double *f, const double *df,
                   double omega, double lam, double alpha, double r_in, double rtol,
                   int nout, const double *rout, double *yout_re, double *yout_im,
                   double *hscale_log, int maxsteps)
{
    bg_t b = {n, r, f, df, 0};
    par_t p = {omega * omega, lam};
    cplx y[NV], k1[NV], k2[NV], k3[NV], k4[NV], k5[NV], k6[NV], k7[NV], yt[NV], ynew[NV];
    memset(y, 0, sizeof(y));
    /* Frobenius homogeneous start */
    double xi0 = 1.0;
    double logscale = 0.0;
    if (alpha == -999.0) {          /* rigid wall: xi_r = 0 at r_in */
        y[0] = 1.0; y[1] = 0.0;
    } else if (alpha == -998.0) {   /* free: dP = 0 at r_in */
        y[0] = 0.0; y[1] = 1.0;
    } else {
        y[0] = r_in * p.w2 * xi0 / (alpha + 1.0);
        y[1] = xi0;
        logscale = alpha * log(r_in);   /* true H = exp(logscale) * stored H */
    }
    y[2] = 0;
    double x = r_in;
    double h = 1e-3 * r_in;
    int io = 0, steps = 0;
    double ymax[NS] = {0, 0, 0, 0};
    rhs(&b, &p, x, y, k1);
    while (io < nout) {
        double target = rout[io];
        if (x >= target) {
            for (int j = 0; j < NV; j++) { yout_re[io * NV + j] = creal(y[j]); yout_im[io * NV + j] = cimag(y[j]); }
            hscale_log[io] = logscale;
            io++;
            continue;
        }
        int hit = 0;
        if (x + h >= target) { h = target - x; hit = 1; }
        for (int j = 0; j < NV; j++) yt[j] = y[j] + h * a21_ * k1[j];
        rhs(&b, &p, x + c2 * h, yt, k2);
        for (int j = 0; j < NV; j++) yt[j] = y[j] + h * (a31 * k1[j] + a32 * k2[j]);
        rhs(&b, &p, x + c3 * h, yt, k3);
        for (int j = 0; j < NV; j++) yt[j] = y[j] + h * (a41 * k1[j] + a42 * k2[j] + a43 * k3[j]);
        rhs(&b, &p, x + c4 * h, yt, k4);
        for (int j = 0; j < NV; j++) yt[j] = y[j] + h * (a51 * k1[j] + a52 * k2[j] + a53 * k3[j] + a54 * k4[j]);
        rhs(&b, &p, x + c5 * h, yt, k5);
        for (int j = 0; j < NV; j++) yt[j] = y[j] + h * (a61 * k1[j] + a62 * k2[j] + a63 * k3[j] + a64 * k4[j] + a65 * k5[j]);
        rhs(&b, &p, x + h, yt, k6);
        for (int j = 0; j < NV; j++) ynew[j] = y[j] + h * (b1 * k1[j] + b3 * k3[j] + b4 * k4[j] + b5 * k5[j] + b6 * k6[j]);
        rhs(&b, &p, x + h, ynew, k7);
        /* error estimate on (u, xi) of each solution, relative to its running max */
        double err = 0;
        for (int s = 0; s < NS; s++) {
            double mag = cabs(ynew[3 * s]) + cabs(ynew[3 * s + 1]);
            double sc = fmax(mag, 1e-3 * ymax[s]);
            if (sc < 1e-25) sc = 1e-25;
            for (int c = 0; c < 2; c++) {
                int j = 3 * s + c;
                cplx e = h * (e1 * k1[j] + e3 * k3[j] + e4 * k4[j] + e5 * k5[j] + e6 * k6[j] + e7 * k7[j]);
                double v = cabs(e) / (rtol * sc);
                if (v > err) err = v;
            }
        }
        if (err <= 1.0 || fabs(h) < 1e-14 * x) {
            x = hit ? target : x + h;
            memcpy(y, ynew, sizeof(y));
            memcpy(k1, k7, sizeof(k1));
            for (int s = 0; s < NS; s++) {
                double mag = cabs(y[3 * s]) + cabs(y[3 * s + 1]);
                if (mag > ymax[s]) ymax[s] = mag;
            }
            /* remove the regular homogeneous component from the particular solutions
               (any multiple of H may be added to a particular solution; keeping them
               minimal avoids catastrophic cancellation after evanescent zones) */
            {
                double nh = creal(y[0] * conj(y[0]) + y[1] * conj(y[1]));
                if (nh > 0 && do_ortho) {
                    for (int s = 1; s < NS; s++) {
                        cplx cp = (conj(y[0]) * y[3 * s] + conj(y[1]) * y[3 * s + 1]) / nh;
                        for (int c = 0; c < 3; c++) { y[3 * s + c] -= cp * y[c]; k1[3 * s + c] -= cp * k1[c]; }
                    }
                }
            }
            /* rescale homogeneous solution if it grows large */
            double mh = cabs(y[0]) + cabs(y[1]);
            if (mh > 1e100 || (mh < 1e-100 && mh > 0)) {
                double s = 1.0 / mh;
                y[0] *= s; y[1] *= s; y[2] *= s; k1[0] *= s; k1[1] *= s; k1[2] *= s;
                logscale -= log(s);
                ymax[0] = 1.0;
            }
            steps++;
            if (steps > maxsteps) return -1;
            double fac = (err > 0) ? 0.9 * pow(err, -0.2) : 5.0;
            if (fac > 5.0) fac = 5.0;
            if (!hit) h *= fac; else h = h * fmax(fac, 1.0) + 0.0;
        } else {
            double fac = 0.9 * pow(err, -0.25);
            if (fac < 0.1) fac = 0.1;
            h *= fac;
        }
    }
    return steps;
}

/* Background values at r (for boundary conditions in Python). */
void bg_at(int n, const double *r, const double *f, const double *df, double rr, double *out) {
    bg_t b = {n, r, f, df, 0};
    bg_eval(&b, rr, out);
}

/* Batch driver: many (omega, lam, alpha) cases with the same output radii, parallel-friendly. */
int integrate_batch(int n, const double *r, const double *f, const double *df,
                    int ncase, const double *omega, const double *lam, const double *alpha,
                    double r_in, double rtol, int nout, const double *rout,
                    double *yout_re, double *yout_im, double *hscale_log, int *steps, int maxsteps)
{
    for (int c = 0; c < ncase; c++) {
        steps[c] = integrate_case(n, r, f, df, omega[c], lam[c], alpha[c], r_in, rtol, nout, rout,
                                  yout_re + (size_t)c * nout * NV, yout_im + (size_t)c * nout * NV,
                                  hscale_log + (size_t)c * nout, maxsteps);
    }
    return 0;
}
