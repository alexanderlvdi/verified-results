#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct { long double re, im; } cpx;

static void fft(cpx *a, int n) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cpx tmp = a[i]; a[i] = a[j]; a[j] = tmp; }
    }
    const long double PI = acosl(-1.0L);
    for (int len = 2; len <= n; len <<= 1) {
        long double ang = -2.0L * PI / (long double)len;
        cpx wlen = { cosl(ang), sinl(ang) };
        for (int i = 0; i < n; i += len) {
            cpx w = { 1.0L, 0.0L };
            int half = len >> 1;
            for (int j = 0; j < half; ++j) {
                cpx u = a[i + j];
                cpx v = { a[i + j + half].re * w.re - a[i + j + half].im * w.im,
                          a[i + j + half].re * w.im + a[i + j + half].im * w.re };
                a[i + j].re = u.re + v.re; a[i + j].im = u.im + v.im;
                a[i + j + half].re = u.re - v.re; a[i + j + half].im = u.im - v.im;
                long double wre = w.re * wlen.re - w.im * wlen.im;
                w.im = w.re * wlen.im + w.im * wlen.re;
                w.re = wre;
            }
        }
    }
}

static int bern_ok(long double b0, long double b1, long double b2, long double b3, long double thresh, int depth) {
    long double mx = fabsl(b0);
    if (fabsl(b1) > mx) mx = fabsl(b1);
    if (fabsl(b2) > mx) mx = fabsl(b2);
    if (fabsl(b3) > mx) mx = fabsl(b3);
    if (mx < thresh) return 1;
    if (depth == 0) return 0;
    long double m01 = 0.5L * (b0 + b1), m12 = 0.5L * (b1 + b2), m23 = 0.5L * (b2 + b3);
    long double m012 = 0.5L * (m01 + m12), m123 = 0.5L * (m12 + m23);
    long double mid = 0.5L * (m012 + m123);
    return bern_ok(b0, m01, m012, mid, thresh, depth - 1) && bern_ok(mid, m123, m23, b3, thresh, depth - 1);
}

int main(void) {
    long double T_ld, X_ld, B, one_m_p0, pn, h0;
    int n, L;
    if (scanf("%Lf %d %Lf %d %Lf %Lf %Lf %Lf", &T_ld, &n, &X_ld, &L, &B, &one_m_p0, &pn, &h0) != 8) return 2;
    int N = 1 << L;
    cpx *F = calloc((size_t)N, sizeof(cpx));
    cpx *G = calloc((size_t)N, sizeof(cpx));
    if (!F || !G) return 3;
    long double d = (T_ld - 1.0L) / (long double)n;
    for (int j = 0; j <= n; ++j) {
        long double cv;
        if (scanf("%Lf", &cv) != 1) return 2;
        long double tj = 1.0L + (long double)j * d;
        F[j].re = cv; F[j].im = 0.0L;
        G[j].re = cv * tj; G[j].im = 0.0L;
    }
    fft(F, N);
    fft(G, N);

    const long double PI = acosl(-1.0L);
    const long double twopi = 2.0L * PI;
    long double delta = 1.0L / ((long double)N * d);
    int K = (int)(X_ld / delta) + 1;
    if (K >= N) return 4;
    long double sigma = twopi * T_ld;
    long double sd = sigma * delta;
    long double kappa4 = (sd * sd * sd * sd) / 384.0L;
    /* Subtract 1e-11L safety margin (~40,000x smaller than 4.83e-7 peak slack, >> 1e-18 long double eps) */
    long double thresh4 = B * (1.0L - kappa4) - 1e-11L;

    long double *hv = malloc((size_t)(K + 1) * sizeof(long double));
    long double *dv = malloc((size_t)(K + 1) * sizeof(long double));
    hv[0] = h0; dv[0] = 0.0L;
    for (int k = 1; k <= K; ++k) {
        long double w = twopi * (long double)k * delta;
        long double cw = cosl(w), sw = sinl(w);
        long double wT = w * T_ld, cT = cosl(wT), sT = sinl(wT);
        long double S = cw * F[k].re + sw * F[k].im;
        long double Sp = cw * G[k].im - sw * G[k].re;
        long double P = one_m_p0 * sw + pn * sT;
        long double Pp = one_m_p0 * cw + pn * T_ld * cT;
        long double w2 = w * w;
        hv[k] = 2.0L * P / w + 2.0L * S / w2;
        dv[k] = twopi * (2.0L * Pp / w - 2.0L * P / w2 + 2.0L * Sp / w2 - 4.0L * S / (w2 * w));
    }

    int fail = 0;
    long double max_h = 0.0L, max_x = 0.0L;
    for (int k = 0; k < K; ++k) {
        if (fabsl(hv[k]) > max_h) { max_h = fabsl(hv[k]); max_x = (long double)k * delta; }
        long double b0 = hv[k], b1 = hv[k] + delta * dv[k] / 3.0L;
        long double b2 = hv[k + 1] - delta * dv[k + 1] / 3.0L, b3 = hv[k + 1];
        if (!bern_ok(b0, b1, b2, b3, thresh4, 14)) { fail++; }
    }
    free(F); free(G); free(hv); free(dv);
    if (fail == 0) {
        printf("PASS N=2^%d cells=%d max|h|=%.12Lf at x=%.5Lf <= thresh=%.12Lf\n", L, K, max_h, max_x, thresh4);
        return 0;
    }
    printf("FAIL cells_exceed=%d max|h|=%.12Lf at x=%.5Lf > thresh=%.12Lf\n", fail, max_h, max_x, thresh4);
    return 1;
}
