/*
 * Full-Coriolis (non-traditional) forced tidal response in the core, spherical-harmonic
 * expansion with L even-parity terms.  State vector y = (phi_l, x_l), l = |m|, |m|+2, ...
 *   phi' = A11 phi + A12 x + b_phi ,  x' = A21 phi + A22 x + b_x
 *   A11 = (N2/g) I + Rphi/r          A12 = (w2 - N2) I + Rx
 *   A21 = -(1/c2) I + LSphi/r^2      A22 = (g/c2 - 2/r) I + LSx/r
 *   b_phi = Bpr*xr + Bpp*xp ,         b_x = (Bxr*xr + Bxp*xp)/r
 * (constant complex L x L matrices and L-vectors built in Python; w2 complex).
 * L homogeneous solutions + 1 particular are integrated together (DP5(4)), with the
 * homogeneous set re-orthonormalised (weighted modified Gram-Schmidt) after each step
 * and its span removed from the particular solution.  Returns Y at r1.
 * Background interpolation as in tidesolve.c (cubic Hermite; 7 quantities).
 */
#include <math.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>

typedef double complex cplx;
#define NQ 7

typedef struct { int n; const double *r, *f, *df; int last; } bg_t;
static void bg_eval(bg_t *b, double r, double *out) {
    int n = b->n, i = b->last;
    if (r <= b->r[0]) i = 0;
    else if (r >= b->r[n - 1]) i = n - 2;
    else if (!(b->r[i] <= r && r < b->r[i + 1])) {
        int lo = 0, hi = n - 1;
        while (hi - lo > 1) { int mid = (lo + hi) / 2; if (b->r[mid] <= r) lo = mid; else hi = mid; }
        i = lo;
    }
    b->last = i;
    double h = b->r[i + 1] - b->r[i], t = (r - b->r[i]) / h, t2 = t * t, t3 = t2 * t;
    double h00 = 2 * t3 - 3 * t2 + 1, h10 = t3 - 2 * t2 + t, h01 = -2 * t3 + 3 * t2, h11 = t3 - t2;
    for (int q = 0; q < NQ; q++) {
        const double *f = b->f + (size_t)q * n, *df = b->df + (size_t)q * n;
        out[q] = h00 * f[i] + h10 * h * df[i] + h01 * f[i + 1] + h11 * h * df[i + 1];
    }
}

/* zgemm: by default the 64-bit-integer OpenBLAS bundled with numpy (build.sh finds it).
   Compile with -DSYSTEM_CBLAS to use a system CBLAS (e.g. -lopenblas) instead. */
#ifdef SYSTEM_CBLAS
typedef int blasint64;
extern void cblas_zgemm(int order, int ta, int tb, int M, int N, int K,
                        const void *alpha, const void *A, int lda, const void *B, int ldb,
                        const void *beta, void *C, int ldc);
#define scipy_cblas_zgemm64_ cblas_zgemm
#else
typedef long blasint64;
extern void scipy_cblas_zgemm64_(int order, int ta, int tb, blasint64 M, blasint64 N, blasint64 K,
                                 const void *alpha, const void *A, blasint64 lda, const void *B, blasint64 ldb,
                                 const void *beta, void *C, blasint64 ldc);
#endif
#define ColMajor 102
#define NoTrans 111

typedef struct {
    int L, n, ncol;
    const cplx *Rphi, *Rx, *LSphi, *LSx;   /* L x L, column-major */
    const cplx *Bpr, *Bpp, *Bxr, *Bxp;     /* L */
    cplx w2;
    cplx *A;                               /* n x n workspace */
    bg_t bg;
} sys_t;

static void build_A(sys_t *S, double r, double *B) {
    int L = S->L, n = S->n;
    double N2 = B[0], a11 = B[1], gc2 = B[2], ic2 = B[3];
    cplx *A = S->A;
    memset(A, 0, sizeof(cplx) * n * n);
    for (int j = 0; j < L; j++) {
        for (int i = 0; i < L; i++) {
            /* column-major: A[i + j*n] */
            A[i + j * n] = S->Rphi[i + j * L] / r;                   /* A11 */
            A[i + (j + L) * n] = S->Rx[i + j * L];                    /* A12 */
            A[(i + L) + j * n] = S->LSphi[i + j * L] / (r * r);       /* A21 */
            A[(i + L) + (j + L) * n] = S->LSx[i + j * L] / r;         /* A22 */
        }
        A[j + j * n] += a11;
        A[j + (j + L) * n] += S->w2 - N2;
        A[(j + L) + j * n] += -ic2;
        A[(j + L) + (j + L) * n] += gc2 - 2.0 / r;
    }
}

static void rhs(sys_t *S, double r, const cplx *Y, cplx *dY) {
    double B[NQ];
    bg_eval(&S->bg, r, B);
    build_A(S, r, B);
    int n = S->n, nc = S->ncol, L = S->L;
    cplx one = 1.0, zero = 0.0;
    scipy_cblas_zgemm64_(ColMajor, NoTrans, NoTrans, n, nc, n, &one, S->A, n, Y, n, &zero, dY, n);
    double xr = B[4], xp = B[5];
    cplx *dp = dY + (size_t)(nc - 1) * n;
    for (int i = 0; i < L; i++) {
        dp[i] += S->Bpr[i] * xr + S->Bpp[i] * xp;
        dp[i + L] += (S->Bxr[i] * xr + S->Bxp[i] * xp) / r;
    }
}

static void orthonormalise(sys_t *S, cplx *Y, double wphi, cplx *R, cplx *d) {
    /* weighted MGS (two passes). R: L x L upper (col-major), d: L.  Y_old = [Q R, Q d + y_p_new] */
    int n = S->n, L = S->L, nh = S->ncol - 1;
    if (R) memset(R, 0, sizeof(cplx) * nh * nh);
    if (d) memset(d, 0, sizeof(cplx) * nh);
    for (int j = 0; j < nh + 1; j++) {
        cplx *yj = Y + (size_t)j * n;
        int lim = (j < nh) ? j : nh;
        for (int pass = 0; pass < 2; pass++) {
            for (int k = 0; k < lim; k++) {
                cplx *yk = Y + (size_t)k * n;
                cplx c = 0;
                for (int i = 0; i < n; i++) c += conj(yk[i]) * yj[i] * (i < L ? wphi * wphi : 1.0);
                for (int i = 0; i < n; i++) yj[i] -= c * yk[i];
                if (j < nh) { if (R) R[k + (size_t)j * nh] += c; }
                else { if (d) d[k] += c; }
            }
        }
        if (j < nh) {
            double s = 0;
            for (int i = 0; i < n; i++) s += creal(conj(yj[i]) * yj[i]) * (i < L ? wphi * wphi : 1.0);
            s = sqrt(s);
            if (R) R[j + (size_t)j * nh] = s;
            if (s > 0) for (int i = 0; i < n; i++) yj[i] /= s;
        }
    }
}

/* quadratic integrand P = V^H diag(w) V for the dissipation integral rho r^2 |xi|^2, where for
   each column V = (x_tot, sqrt(l(l+1)) s, sqrt(l(l+1)) t);  s,t from (phi, X) via Sphi..Tx */
typedef struct { const cplx *Sphi, *Sxd, *Sxe, *Tphi, *Txd, *Txe; const double *Lw; } diss_t;

static void diss_P(sys_t *S, diss_t *D, double r, const double *B, const cplx *Y, cplx *Vbuf, cplx *P) {
    int L = S->L, n = S->n, nc = S->ncol;
    int nv = 3 * L;
    double xr = B[4], rho = B[6];
    for (int c = 0; c < nc; c++) {
        const cplx *y = Y + (size_t)c * n;
        cplx *v = Vbuf + (size_t)c * nv;
        for (int i = 0; i < L; i++) {
            cplx sv = 0, tv = 0;
            for (int j = 0; j < L; j++) {
                sv += D->Sphi[i + j * L] * y[j] / r + D->Sxd[i + j * L] * y[j + L];
                tv += D->Tphi[i + j * L] * y[j] / r + D->Txd[i + j * L] * y[j + L];
            }
            if (c == nc - 1) { sv += D->Sxe[i] * xr; tv += D->Txe[i] * xr; if (i == 0) sv -= B[5]; }
            cplx xt = y[i + L];   /* dynamical tide only: eta - xi_h^eq, x^dyn */
            double sl = sqrt(D->Lw[i]);
            v[i] = xt; v[i + L] = sl * sv; v[i + 2 * L] = sl * tv;
        }
    }
    double w = rho * r * r;
    for (int a = 0; a < nc; a++)
        for (int b = 0; b < nc; b++) {
            cplx acc = 0;
            const cplx *va = Vbuf + (size_t)a * nv, *vb = Vbuf + (size_t)b * nv;
            for (int i = 0; i < nv; i++) acc += conj(va[i]) * vb[i];
            P[a + (size_t)b * nc] = w * acc;
        }
}

static const double c2 = 1. / 5, c3 = 3. / 10, c4 = 4. / 5, c5 = 8. / 9;
static const double a21 = 1. / 5, a31 = 3. / 40, a32 = 9. / 40, a41 = 44. / 45, a42 = -56. / 15, a43 = 32. / 9;
static const double a51 = 19372. / 6561, a52 = -25360. / 2187, a53 = 64448. / 6561, a54 = -212. / 729;
static const double a61 = 9017. / 3168, a62 = -355. / 33, a63 = 46732. / 5247, a64 = 49. / 176, a65 = -5103. / 18656;
static const double b1 = 35. / 384, b3 = 500. / 1113, b4 = 125. / 192, b5 = -2187. / 6784, b6 = 11. / 84;
static const double e1 = 71. / 57600, e3 = -71. / 16695, e4 = 71. / 1920, e5 = -17253. / 339200, e6 = 22. / 525, e7 = -1. / 40;

/* returns number of steps (or -1). Y: n x (L+1) column-major, in: initial (homogeneous
   columns given, particular column zero), out: values at r1. */
int core_integrate(int nbg, const double *rbg, const double *f, const double *df,
                   int L, const double *Rphi_ri, const double *Rx_ri, const double *LSphi_ri, const double *LSx_ri,
                   const double *B_ri, double w2re, double w2im,
                   double r0, double r1, double rtol, double wphi, double *Y_ri, int maxsteps,
                   const double *Dm_ri, const double *Lwd, double *Sacc_ri, int keepS, double pweight)
{
    int n = 2 * L, nc = L + 1;
    size_t NN = (size_t)n * nc;
    sys_t S;
    S.L = L; S.n = n; S.ncol = nc;
    S.Rphi = (const cplx *)Rphi_ri; S.Rx = (const cplx *)Rx_ri; S.LSphi = (const cplx *)LSphi_ri; S.LSx = (const cplx *)LSx_ri;
    const cplx *Bv = (const cplx *)B_ri;
    S.Bpr = Bv; S.Bpp = Bv + L; S.Bxr = Bv + 2 * L; S.Bxp = Bv + 3 * L;
    S.w2 = w2re + I * w2im;
    S.A = malloc(sizeof(cplx) * n * n);
    S.bg.n = nbg; S.bg.r = rbg; S.bg.f = f; S.bg.df = df; S.bg.last = 0;
    cplx *Y = (cplx *)Y_ri;
    cplx *k[7], *yt = malloc(sizeof(cplx) * NN), *yn = malloc(sizeof(cplx) * NN);
    for (int i = 0; i < 7; i++) k[i] = malloc(sizeof(cplx) * NN);
    int nh = L;
    cplx *R = malloc(sizeof(cplx) * nh * nh), *dv = malloc(sizeof(cplx) * nh);
    cplx *G = malloc(sizeof(cplx) * nc * nc), *T1 = malloc(sizeof(cplx) * nc * nc), *P = malloc(sizeof(cplx) * nc * nc);
    cplx *Vbuf = malloc(sizeof(cplx) * 3 * L * nc), *Ri = malloc(sizeof(cplx) * nh * nh);
    cplx *Sacc = (cplx *)Sacc_ri;
    diss_t D;
    int dodiss = (Dm_ri != NULL);
    if (dodiss) {
        const cplx *Dm = (const cplx *)Dm_ri;
        D.Sphi = Dm; D.Sxd = Dm + L * L; D.Tphi = Dm + 2 * L * L; D.Txd = Dm + 3 * L * L;
        D.Sxe = Dm + 4 * L * L; D.Txe = Dm + 4 * L * L + L; D.Lw = Lwd;
        if (!keepS) memset(Sacc, 0, sizeof(cplx) * nc * nc);
    }
    orthonormalise(&S, Y, wphi, NULL, NULL);
    double x = r0, h = 1e-3 * r0;
    int steps = 0;
    double pmax = 0;
    rhs(&S, x, Y, k[0]);
    while (x < r1) {
        int hit = 0;
        if (x + h >= r1) { h = r1 - x; hit = 1; }
        for (size_t j = 0; j < NN; j++) yt[j] = Y[j] + h * a21 * k[0][j];
        rhs(&S, x + c2 * h, yt, k[1]);
        for (size_t j = 0; j < NN; j++) yt[j] = Y[j] + h * (a31 * k[0][j] + a32 * k[1][j]);
        rhs(&S, x + c3 * h, yt, k[2]);
        for (size_t j = 0; j < NN; j++) yt[j] = Y[j] + h * (a41 * k[0][j] + a42 * k[1][j] + a43 * k[2][j]);
        rhs(&S, x + c4 * h, yt, k[3]);
        for (size_t j = 0; j < NN; j++) yt[j] = Y[j] + h * (a51 * k[0][j] + a52 * k[1][j] + a53 * k[2][j] + a54 * k[3][j]);
        rhs(&S, x + c5 * h, yt, k[4]);
        for (size_t j = 0; j < NN; j++) yt[j] = Y[j] + h * (a61 * k[0][j] + a62 * k[1][j] + a63 * k[2][j] + a64 * k[3][j] + a65 * k[4][j]);
        rhs(&S, x + h, yt, k[5]);
        for (size_t j = 0; j < NN; j++) yn[j] = Y[j] + h * (b1 * k[0][j] + b3 * k[2][j] + b4 * k[3][j] + b5 * k[4][j] + b6 * k[5][j]);
        rhs(&S, x + h, yn, k[6]);
        /* error: homogeneous columns are O(1) (orthonormal); particular relative to its max */
        double err = 0;
        for (int c = 0; c < nc; c++) {
            double sc = 1.0;
            if (c == nc - 1) {
                double pm = 0;
                for (int i = 0; i < n; i++) { double a = cabs(yn[(size_t)c * n + i]) * (i < L ? wphi : 1.0); if (a > pm) pm = a; }
                sc = fmax(pm, 1e-3 * pmax); if (sc < 1e-30) sc = 1e-30;
            }
            for (int i = 0; i < n; i++) {
                size_t j = (size_t)c * n + i;
                cplx e = h * (e1 * k[0][j] + e3 * k[2][j] + e4 * k[3][j] + e5 * k[4][j] + e6 * k[5][j] + e7 * k[6][j]);
                double v = cabs(e) * (i < L ? wphi : 1.0) / (rtol * sc);
                if (v > err) err = v;
            }
        }
        if (err <= 1.0 || fabs(h) < 1e-14 * x) {
            double hlast = hit ? (r1 - x) : h;
            x = hit ? r1 : x + h;
            memcpy(Y, yn, sizeof(cplx) * NN);
            double hstep = hit ? (r1 - (x - 0)) : h;  /* placeholder, replaced below */
            (void)hstep;
            orthonormalise(&S, Y, wphi, R, dv);
            if (dodiss) {
                /* Ri = R^{-1} (upper triangular), G = [[Ri, -Ri d],[0,1]] */
                memset(Ri, 0, sizeof(cplx) * nh * nh);
                for (int j = 0; j < nh; j++) {
                    Ri[j + (size_t)j * nh] = 1.0 / R[j + (size_t)j * nh];
                    for (int i = j - 1; i >= 0; i--) {
                        cplx acc = 0;
                        for (int k = i + 1; k <= j; k++) acc += R[i + (size_t)k * nh] * Ri[k + (size_t)j * nh];
                        Ri[i + (size_t)j * nh] = -acc / R[i + (size_t)i * nh];
                    }
                }
                memset(G, 0, sizeof(cplx) * nc * nc);
                for (int j = 0; j < nh; j++) for (int i = 0; i < nh; i++) G[i + (size_t)j * nc] = Ri[i + (size_t)j * nh];
                for (int i = 0; i < nh; i++) {
                    cplx acc = 0;
                    for (int k = 0; k < nh; k++) acc += Ri[i + (size_t)k * nh] * dv[k];
                    G[i + (size_t)nh * nc] = -acc;
                }
                G[nh + (size_t)nh * nc] = 1.0;
                cplx one = 1.0, zero = 0.0;
                scipy_cblas_zgemm64_(ColMajor, NoTrans, NoTrans, nc, nc, nc, &one, Sacc, nc, G, nc, &zero, T1, nc);
                scipy_cblas_zgemm64_(ColMajor, 113 /*ConjTrans*/, NoTrans, nc, nc, nc, &one, G, nc, T1, nc, &zero, Sacc, nc);
                double Bq[NQ];
                bg_eval(&S.bg, x, Bq);
                diss_P(&S, &D, x, Bq, Y, Vbuf, P);
                for (size_t j = 0; j < (size_t)nc * nc; j++) Sacc[j] += pweight * hlast * P[j];
            }
            {
                double pm = 0;
                for (int i = 0; i < n; i++) { double a = cabs(Y[(size_t)(nc - 1) * n + i]) * (i < L ? wphi : 1.0); if (a > pm) pm = a; }
                if (pm > pmax) pmax = pm;
            }
            rhs(&S, x, Y, k[0]);
            steps++;
            if (steps > maxsteps) { steps = -1; break; }
            double fac = (err > 0) ? 0.9 * pow(err, -0.2) : 5.0;
            if (fac > 5.0) fac = 5.0;
            h *= fac;
        } else {
            double fac = 0.9 * pow(err, -0.25);
            if (fac < 0.1) fac = 0.1;
            h *= fac;
        }
    }
    free(S.A); free(yt); free(yn); free(R); free(dv); free(G); free(T1); free(P); free(Vbuf); free(Ri);
    for (int i = 0; i < 7; i++) free(k[i]);
    return steps;
}
