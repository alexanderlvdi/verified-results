#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <gmp.h>
#include <omp.h>

/*
 * Ultra-fast multi-modular exact integer determinant for 2620x2620 matrix via CRT + GMP.
 * Uses 24-bit primes (p < 2^24) so inner loop has ZERO modulo instructions and vectorizes!
 * Max accumulation: 2620 * 2^48 < 2^60 << 2^63 (exact in int64_t).
 */

static int is_prime(uint32_t n) {
    if (n < 2) return 0;
    if (n % 2 == 0) return n == 2;
    for (uint32_t d = 3; d * d <= n; d += 2) {
        if (n % d == 0) return 0;
    }
    return 1;
}

static uint32_t modinv32(uint32_t a, uint32_t p) {
    uint64_t res = 1, x = a % p, b = p - 2;
    while (b) {
        if (b & 1) res = (res * x) % p;
        x = (x * x) % p;
        b >>= 1;
    }
    return (uint32_t)res;
}

static uint32_t det_mod_24(const int64_t *M, int r, uint32_t p, int64_t *A) {
    int64_t P = (int64_t)p;
    for (size_t i = 0; i < (size_t)r * r; i++) {
        int64_t x = M[i] % P;
        if (x < 0) x += P;
        A[i] = x;
    }
    uint64_t det = 1;
    for (int col = 0; col < r; col++) {
        int piv = -1;
        for (int row = col; row < r; row++) {
            int64_t v = A[(size_t)row * r + col] % P;
            if (v < 0) v += P;
            A[(size_t)row * r + col] = v;
            if (v != 0 && piv == -1) { piv = row; break; }
        }
        if (piv == -1) return 0;
        if (piv != col) {
            int64_t *r1 = A + (size_t)col * r;
            int64_t *r2 = A + (size_t)piv * r;
            for (int j = col; j < r; j++) { int64_t t = r1[j]; r1[j] = r2[j]; r2[j] = t; }
            det = (det == 0) ? 0 : (p - det);
        }
        int64_t * restrict prow = A + (size_t)col * r;
        for (int j = col; j < r; j++) {
            int64_t x = prow[j] % P;
            if (x < 0) x += P;
            prow[j] = x;
        }
        uint32_t pv = (uint32_t)prow[col];
        det = (det * pv) % p;
        uint32_t inv = modinv32(pv, p);
        for (int row = col + 1; row < r; row++) {
            int64_t * restrict crow = A + (size_t)row * r;
            int64_t v = crow[col] % P;
            if (v < 0) v += P;
            if (v == 0) continue;
            uint64_t mul = ((uint64_t)v * inv) % p;
            for (int j = col + 1; j < r; j++) {
                crow[j] -= (int64_t)(mul * (uint64_t)prow[j]);
            }
        }
    }
    return (uint32_t)det;
}

// Binary-tree CRT: combines (rem[L..R-1], mod[L..R-1]) -> (out_r, out_m)
static void crt_tree(const uint32_t *primes, const uint32_t *rems, int L, int R, mpz_t out_r, mpz_t out_m) {
    if (R - L == 1) {
        mpz_set_ui(out_r, rems[L]);
        mpz_set_ui(out_m, primes[L]);
        return;
    }
    int mid = (L + R) / 2;
    mpz_t r1, m1, r2, m2, inv, diff, k;
    mpz_inits(r1, m1, r2, m2, inv, diff, k, NULL);
    crt_tree(primes, rems, L, mid, r1, m1);
    crt_tree(primes, rems, mid, R, r2, m2);
    // out_r = r1 + m1 * ((r2 - r1) * m1^{-1} mod m2)
    mpz_invert(inv, m1, m2);
    mpz_sub(diff, r2, r1);
    mpz_mod(diff, diff, m2);
    mpz_mul(k, diff, inv);
    mpz_mod(k, k, m2);
    mpz_mul(out_r, m1, k);
    mpz_add(out_r, out_r, r1);
    mpz_mul(out_m, m1, m2);
    mpz_clears(r1, m1, r2, m2, inv, diff, k, NULL);
}

int main(int argc, char **argv) {
    const char *binfile = argc > 1 ? argv[1] : "gt_n9_S1.bin";
    int r = argc > 2 ? atoi(argv[2]) : 2620;
    const char *outfile = argc > 3 ? argv[3] : "gt_n9_d1_crt.txt";
    double t0 = omp_get_wtime();

    FILE *f = fopen(binfile, "rb");
    if (!f) { perror("fopen"); return 1; }
    int64_t *M = malloc((size_t)r * r * sizeof(int64_t));
    if (fread(M, sizeof(int64_t), (size_t)r * r, f) != (size_t)r * r) {
        fprintf(stderr, "short read\n"); return 1;
    }
    fclose(f);

    // Exact Hadamard bound
    double log2_had = 0.0;
    for (int i = 0; i < r; i++) {
        double n2 = 0.0;
        for (int j = 0; j < r; j++) {
            double v = (double)M[(size_t)i * r + j];
            n2 += v * v;
        }
        log2_had += 0.5 * log2(n2 > 0 ? n2 : 1.0);
    }
    int need_bits = (int)ceil(log2_had) + 32; // extra margin for sign & safety
    printf("Matrix %dx%d: Hadamard log2=%.1f, need %d bits\n", r, r, log2_had, need_bits);

    // Collect enough 24-bit primes (< 2^24 = 16777216)
    int maxP = 1000;
    uint32_t *primes = malloc((size_t)maxP * sizeof(uint32_t));
    int nP = 0;
    double acc_bits = 0.0;
    for (uint32_t p = 16777213; p > 10000000 && acc_bits < need_bits; p -= 2) {
        if (is_prime(p)) {
            primes[nP++] = p;
            acc_bits += log2((double)p);
        }
    }
    printf("Selected %d primes (%.1f bits). Computing modular dets...\n", nP, acc_bits);
    fflush(stdout);

    uint32_t *rems = malloc((size_t)nP * sizeof(uint32_t));
    int done = 0;
    #pragma omp parallel
    {
        int64_t *A = malloc((size_t)r * r * sizeof(int64_t));
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < nP; i++) {
            rems[i] = det_mod_24(M, r, primes[i], A);
            #pragma omp atomic
            done++;
            if (done % 50 == 0 || done == nP) {
                #pragma omp critical
                {
                    printf("  CRT progress: %d/%d primes (%.1fs)\n", done, nP, omp_get_wtime() - t0);
                    fflush(stdout);
                }
            }
        }
        free(A);
    }

    mpz_t d, mod, half;
    mpz_inits(d, mod, half, NULL);
    crt_tree(primes, rems, 0, nP, d, mod);
    mpz_fdiv_q_2exp(half, mod, 1);
    if (mpz_cmp(d, half) > 0) mpz_sub(d, d, mod);

    printf("CRT reconstructed in %.2fs, |d| has %zu digits (base 10)\n",
           omp_get_wtime() - t0, mpz_sizeinbase(d, 10));
    FILE *fo = fopen(outfile, "w");
    mpz_out_str(fo, 10, d);
    fprintf(fo, "\n");
    fclose(fo);

    // Trial divide small primes up to 100000
    mpz_t absd, q;
    mpz_inits(absd, q, NULL);
    mpz_abs(absd, d);
    printf("Factorization (primes <= 100000):\n");
    for (unsigned long p = 2; p <= 100000; p++) {
        if (p > 2 && (p % 2 == 0 || !is_prime((uint32_t)p))) continue;
        if (mpz_cmp_ui(absd, 1) == 0) break;
        int exp = 0;
        while (mpz_divisible_ui_p(absd, p)) {
            mpz_divexact_ui(absd, absd, p);
            exp++;
        }
        if (exp > 0) printf("  %lu^%d\n", p, exp);
    }
    printf("Cofactor has %zu digits (is_1=%d)\n",
           mpz_sizeinbase(absd, 10), mpz_cmp_ui(absd, 1) == 0);
    if (mpz_sizeinbase(absd, 10) <= 100) {
        gmp_printf("Cofactor = %Zd\n", absd);
    }

    mpz_clears(d, mod, half, absd, q, NULL);
    free(primes); free(rems); free(M);
    return 0;
}
