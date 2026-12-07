#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <gmp.h>

/*
 * Fast exact integer determinant (CRT + GMP) and mod-p minor certificate generator
 * for n=9 Grinberg Z-GT saturation, using gt_n9_words.txt and gt_n9_pivcols_orb.txt.
 * Each command finishes in <20s.
 */

static int N_val, C_val, R_val = 2620;
static uint32_t *XT;
static uint32_t *rep_perm_glob;

static inline int pair_idx(int a, int k) { return k * (k - 1) / 2 + a; }

static void build_group_9(void) {
    int n = 9;
    N_val = 362880;
    uint8_t *perms = malloc((size_t)N_val * n);
    uint8_t p[9] = {0,1,2,3,4,5,6,7,8};
    for (int idx = 0; idx < N_val; idx++) {
        memcpy(perms + (size_t)idx * n, p, n);
        int i = n - 2;
        while (i >= 0 && p[i] >= p[i + 1]) i--;
        if (i >= 0) {
            int j = n - 1;
            while (p[j] <= p[i]) j--;
            uint8_t t = p[i]; p[i] = p[j]; p[j] = t;
            int l = i + 1, r = n - 1;
            while (l < r) { t = p[l]; p[l] = p[r]; p[r] = t; l++; r--; }
        }
    }
    int fact[10]; fact[0] = 1;
    for (int i = 1; i <= 9; i++) fact[i] = fact[i - 1] * i;
    #define PIDX(arr, out) do { \
        int _idx = 0; \
        for (int _i = 0; _i < 9; _i++) { \
            int _cnt = 0; \
            for (int _j = _i + 1; _j < 9; _j++) if ((arr)[_j] < (arr)[_i]) _cnt++; \
            _idx += _cnt * fact[8 - _i]; \
        } \
        (out) = _idx; \
    } while(0)

    uint32_t *orb_id = malloc((size_t)N_val * sizeof(uint32_t));
    rep_perm_glob = malloc((size_t)N_val * sizeof(uint32_t));
    C_val = 0;
    for (int idx = 0; idx < N_val; idx++) {
        uint8_t *q = perms + (size_t)idx * 9;
        uint8_t invp[9];
        for (int i = 0; i < 9; i++) invp[q[i]] = (uint8_t)i;
        int j; PIDX(invp, j);
        if (idx <= j) {
            orb_id[idx] = (uint32_t)C_val;
            orb_id[j] = (uint32_t)C_val;
            rep_perm_glob[C_val] = (uint32_t)idx;
            C_val++;
        }
    }
    XT = malloc((size_t)36 * C_val * sizeof(uint32_t));
    for (int k = 1; k < 9; k++) {
        for (int a = 0; a < k; a++) {
            uint32_t *row = XT + (size_t)pair_idx(a, k) * C_val;
            for (int c = 0; c < C_val; c++) {
                uint8_t q[9];
                memcpy(q, perms + (size_t)rep_perm_glob[c] * 9, 9);
                for (int i = 0; i < 9; i++) {
                    if (q[i] == a) q[i] = (uint8_t)k;
                    else if (q[i] == k) q[i] = (uint8_t)a;
                }
                int j; PIDX(q, j);
                row[c] = orb_id[j];
            }
        }
    }
    free(perms);
    free(orb_id);
}

static void mul_X(int k, const int64_t *v, int64_t *out) {
    memset(out, 0, (size_t)C_val * sizeof(int64_t));
    for (int a = 0; a < k; a++) {
        const uint32_t *map = XT + (size_t)pair_idx(a, k) * C_val;
        for (int c = 0; c < C_val; c++) out[c] += v[map[c]];
    }
}

static int64_t **load_G(const char *words_file) {
    FILE *f = fopen(words_file, "r");
    if (!f) { perror("fopen words"); exit(1); }
    int64_t **G = malloc((size_t)R_val * sizeof(int64_t *));
    // Build words via memoized parent prefix? In BFS order, each word is a prefix of length L-1 plus k,
    // or just multiply from e0! Wait: avg deg ~ 7, 2620 * 7 = 18000 mul_X calls -> ~2s.
    // Even faster: cache prefixes! A word of length L shares prefix of length L-1 with an earlier word!
    int words[2620][32];
    int wlen[2620];
    char line[512];
    int nG = 0;
    while (fgets(line, sizeof(line), f) && nG < R_val) {
        int len = 0;
        char *p = line;
        while (*p) {
            while (*p == ' ' || *p == '\t' || *p == '\n') p++;
            if (!*p) break;
            words[nG][len++] = (int)strtol(p, &p, 10);
        }
        wlen[nG] = len;
        nG++;
    }
    fclose(f);
    if (nG != R_val) { fprintf(stderr, "Expected %d words, got %d\n", R_val, nG); exit(1); }

    G[0] = calloc((size_t)C_val, sizeof(int64_t));
    G[0][0] = 1;
    for (int i = 1; i < R_val; i++) {
        int L = wlen[i];
        int parent = -1;
        for (int j = i - 1; j >= 0; j--) {
            if (wlen[j] == L - 1 && memcmp(words[j], words[i], (size_t)(L - 1) * sizeof(int)) == 0) {
                parent = j; break;
            }
        }
        G[i] = malloc((size_t)C_val * sizeof(int64_t));
        if (parent >= 0) {
            mul_X(words[i][L - 1], G[parent], G[i]);
        } else {
            // fallback multiply from e0
            int64_t *cur = malloc((size_t)C_val * sizeof(int64_t));
            int64_t *nxt = malloc((size_t)C_val * sizeof(int64_t));
            memcpy(cur, G[0], (size_t)C_val * sizeof(int64_t));
            for (int t = 0; t < L; t++) {
                mul_X(words[i][t], cur, nxt);
                memcpy(cur, nxt, (size_t)C_val * sizeof(int64_t));
            }
            memcpy(G[i], cur, (size_t)C_val * sizeof(int64_t));
            free(cur); free(nxt);
        }
    }
    return G;
}

static uint64_t modinv64(uint64_t a, uint64_t p) {
    uint64_t res = 1, b = p - 2;
    a %= p;
    while (b) {
        if (b & 1) res = (unsigned __int128)res * a % p;
        a = (unsigned __int128)a * a % p;
        b >>= 1;
    }
    return res;
}

// Compute exact det(M) mod p for r x r matrix M (r = 2620), p < 2^62
static uint64_t det_mod_p(const int64_t *M_flat, int r, uint64_t p) {
    uint64_t *A = malloc((size_t)r * r * sizeof(uint64_t));
    for (size_t i = 0; i < (size_t)r * r; i++) {
        int64_t x = M_flat[i] % (int64_t)p;
        if (x < 0) x += (int64_t)p;
        A[i] = (uint64_t)x;
    }
    uint64_t det = 1;
    for (int col = 0; col < r; col++) {
        int piv = -1;
        for (int row = col; row < r; row++) {
            if (A[(size_t)row * r + col] != 0) { piv = row; break; }
        }
        if (piv == -1) { free(A); return 0; }
        if (piv != col) {
            uint64_t *r1 = A + (size_t)col * r;
            uint64_t *r2 = A + (size_t)piv * r;
            for (int j = col; j < r; j++) { uint64_t t = r1[j]; r1[j] = r2[j]; r2[j] = t; }
            det = (det == 0) ? 0 : (p - det);
        }
        uint64_t pv = A[(size_t)col * r + col];
        det = (unsigned __int128)det * pv % p;
        uint64_t inv = modinv64(pv, p);
        uint64_t *prow = A + (size_t)col * r;
        for (int row = col + 1; row < r; row++) {
            uint64_t *crow = A + (size_t)row * r;
            uint64_t f = crow[col];
            if (f == 0) continue;
            uint64_t mul = (unsigned __int128)f * inv % p;
            for (int j = col + 1; j < r; j++) {
                uint64_t sub = (unsigned __int128)mul * prow[j] % p;
                uint64_t v = crow[j] + p - sub;
                if (v >= p) v -= p;
                crow[j] = v;
            }
        }
    }
    free(A);
    return det;
}

// Faster det_mod_p for primes p < 2^31 using deferred modulo in int64? Wait: for 61-bit prime p < 2^61,
// above uses __int128; let's benchmark how fast one 2620x2620 det_mod_p is!

// Rank check mod p (using full K=30000 cols with 32-checksum fast rejection) + save minor cert gt_n9_p{p}.json
static void check_prime_rank(int64_t **G, uint32_t p, int K) {
    clock_t t1 = clock();
    const int NCHK = 32;
    int r = R_val;
    int *piv_col = malloc((size_t)r * sizeof(int));
    uint32_t *rows = malloc((size_t)r * K * sizeof(uint32_t));
    uint32_t *piv_sub = malloc((size_t)r * r * sizeof(uint32_t));
    uint32_t *chk_sub = malloc((size_t)r * NCHK * sizeof(uint32_t));
    uint32_t *chk_wt = malloc((size_t)K * NCHK * sizeof(uint32_t));
    int64_t *w = malloc((size_t)K * sizeof(int64_t));
    int64_t *coeffs = malloc((size_t)r * sizeof(int64_t));
    int *lab_i = malloc((size_t)r * sizeof(int));
    int *lab_k = malloc((size_t)r * sizeof(int));

    uint64_t rng = 987654321ULL + p * 1000003ULL;
    for (int j = 0; j < K; j++) {
        uint32_t *wt = chk_wt + (size_t)j * NCHK;
        for (int t = 0; t < NCHK; t++) {
            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
            wt[t] = (uint32_t)((rng >> 32) % p);
        }
    }

    int rank = 0;
    int64_t *buf = malloc((size_t)C_val * sizeof(int64_t));

    // Helper macro/loop for testing a vector v with label (li, lk)
    for (int phase = 0; phase < 2 && rank < r; phase++) {
        int i_max = r;
        for (int i = 0; i < i_max && rank < r; i++) {
            int k_start = (phase == 0) ? -1 : 1;
            int k_end = (phase == 0) ? -1 : 8;
            for (int k = k_start; k <= k_end && rank < r; k++) {
                const int64_t *v;
                if (k == -1) {
                    v = G[i];
                } else {
                    mul_X(k, G[i], buf);
                    v = buf;
                }
                int64_t wpiv[2620];
                int64_t wchk[32] = {0};
                for (int j = 0; j < K; j++) {
                    int64_t val = v[j];
                    if (val == 0) { w[j] = 0; continue; }
                    int64_t x = val % (int64_t)p;
                    if (x < 0) x += (int64_t)p;
                    w[j] = x;
                    if (x == 0) continue;
                    const uint32_t * restrict wt = chk_wt + (size_t)j * NCHK;
                    for (int t = 0; t < NCHK; t++) wchk[t] += x * (int64_t)wt[t];
                }
                for (int t = 0; t < NCHK; t++) wchk[t] %= (int64_t)p;
                for (int m = 0; m < rank; m++) wpiv[m] = w[piv_col[m]];
                for (int r0 = 0; r0 < rank; r0++) {
                    int64_t c = wpiv[r0] % (int64_t)p;
                    if (c < 0) c += (int64_t)p;
                    coeffs[r0] = c;
                    if (c == 0) continue;
                    const uint32_t * restrict psub = piv_sub + (size_t)r0 * r;
                    for (int m = r0 + 1; m < rank; m++) wpiv[m] -= c * (int64_t)psub[m];
                    const uint32_t * restrict csub = chk_sub + (size_t)r0 * NCHK;
                    for (int t = 0; t < NCHK; t++) wchk[t] -= c * (int64_t)csub[t];
                }
                int chk_nz = 0;
                for (int t = 0; t < NCHK; t++) if ((wchk[t] % (int64_t)p) != 0) { chk_nz = 1; break; }
                if (!chk_nz) continue;

                for (int r0 = 0; r0 < rank; r0++) {
                    int64_t c = coeffs[r0];
                    if (c == 0) continue;
                    const uint32_t * restrict erow = rows + (size_t)r0 * K;
                    for (int j = 0; j < K; j++) w[j] -= c * (int64_t)erow[j];
                }
                int nz = -1;
                for (int j = 0; j < K; j++) {
                    int64_t x = w[j] % (int64_t)p;
                    if (x < 0) x += (int64_t)p;
                    w[j] = x;
                    if (x != 0 && nz == -1) nz = j;
                }
                if (nz == -1) continue;
                uint64_t inv = modinv64((uint64_t)w[nz], (uint64_t)p);
                uint32_t * restrict dst = rows + (size_t)rank * K;
                for (int j = 0; j < K; j++) dst[j] = (uint32_t)(((uint64_t)w[j] * inv) % (uint64_t)p);
                for (int r0 = 0; r0 < rank; r0++) piv_sub[(size_t)r0 * r + rank] = rows[(size_t)r0 * K + nz];
                for (int m = 0; m <= rank; m++) {
                    int col = (m < rank) ? piv_col[m] : nz;
                    piv_sub[(size_t)rank * r + m] = dst[col];
                }
                uint64_t acc[32] = {0};
                for (int j = 0; j < K; j++) {
                    uint64_t dj = dst[j];
                    if (dj == 0) continue;
                    const uint32_t * restrict wt = chk_wt + (size_t)j * NCHK;
                    for (int t = 0; t < NCHK; t++) acc[t] += dj * (uint64_t)wt[t];
                }
                for (int t = 0; t < NCHK; t++) chk_sub[(size_t)rank * NCHK + t] = (uint32_t)(acc[t] % (uint64_t)p);
                piv_col[rank] = nz;
                lab_i[rank] = i;
                lab_k[rank] = k;
                rank++;
            }
        }
    }
    printf("p=%u: rank on K=%d = %d / %d (%.2fs)\n", p, K, rank, r, (double)(clock() - t1) / CLOCKS_PER_SEC);
    fflush(stdout);
    if (rank == r) {
        char fname[128];
        snprintf(fname, sizeof(fname), "gt_n9_p%u.json", p);
        FILE *fp = fopen(fname, "w");
        fprintf(fp, "{\"n\":9,\"p\":%u,\"r\":%d,\"labels\":[", p, r);
        for (int j = 0; j < r; j++) fprintf(fp, "%s[%d,%d]", j ? "," : "", lab_i[j], lab_k[j]);
        fprintf(fp, "],\"cols\":[");
        for (int j = 0; j < r; j++) fprintf(fp, "%s%u", j ? "," : "", rep_perm_glob[piv_col[j]]);
        fprintf(fp, "]}\n");
        fclose(fp);
        printf("  Saved %s\n", fname);
    }
    free(piv_col); free(rows); free(piv_sub); free(chk_sub); free(chk_wt);
    free(w); free(coeffs); free(lab_i); free(lab_k); free(buf);
}

int main(int argc, char **argv) {
    const char *mode = argc > 1 ? argv[1] : "info";
    clock_t t0 = clock();
    build_group_9();
    int64_t **G = load_G("gt_n9_words.txt");
    printf("Loaded G[2620] in %.2fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    fflush(stdout);

    int S[2620];
    FILE *fs = fopen("gt_n9_pivcols_orb.txt", "r");
    for (int i = 0; i < R_val; i++) {
        if (fscanf(fs, "%d", &S[i]) != 1) { fprintf(stderr, "bad S\n"); return 1; }
    }
    fclose(fs);

    if (strcmp(mode, "rankp") == 0) {
        for (int a = 2; a < argc; a++) {
            uint32_t p = (uint32_t)atoi(argv[a]);
            check_prime_rank(G, p, 30000);
        }
    } else if (strcmp(mode, "info") == 0) {
        int64_t *M = malloc((size_t)R_val * R_val * sizeof(int64_t));
        double log2_had = 0.0;
        int64_t max_e = 0;
        for (int i = 0; i < R_val; i++) {
            double norm2 = 0.0;
            for (int j = 0; j < R_val; j++) {
                int64_t v = G[i][S[j]];
                M[(size_t)i * R_val + j] = v;
                norm2 += (double)v * (double)v;
                if (v < 0) v = -v;
                if (v > max_e) max_e = v;
            }
            log2_had += 0.5 * log2(norm2 > 0 ? norm2 : 1.0);
        }
        printf("Submatrix G|_S1: max_entry=%lld, Hadamard bound log2=%.1f bits (~%.0f primes of 60 bits)\n",
               (long long)max_e, log2_had, ceil(log2_had / 60.0));
        // Save binary M for ultra-fast CRT runs!
        FILE *fm = fopen("gt_n9_S1.bin", "wb");
        fwrite(M, sizeof(int64_t), (size_t)R_val * R_val, fm);
        fclose(fm);

        // Quick check mod one 60-bit prime + small primes
        uint64_t P0 = (1ULL << 60) - 93ULL; // check primality? Let's use known 60-bit primes: 1152921504606846883
        uint64_t ptest = 1152921504606846883ULL;
        clock_t t1 = clock();
        uint64_t d0 = det_mod_p(M, R_val, ptest);
        printf("det mod %llu = %llu (1 det took %.2fs)\n",
               (unsigned long long)ptest, (unsigned long long)d0,
               (double)(clock() - t1) / CLOCKS_PER_SEC);
        free(M);
    }
    for (int i = 0; i < R_val; i++) free(G[i]);
    free(G);
    free(XT);
    free(rep_perm_glob);
    return 0;
}
