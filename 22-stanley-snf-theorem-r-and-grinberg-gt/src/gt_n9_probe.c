#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

/*
 * Fast exact probe for Grinberg's Z-Gelfand-Tsetlin saturation A_n <= Z[S_n].
 * Uses lossless involution projection iota: sigma -> sigma^{-1},
 * and pivot-only + 32-checksum fast rejection for 10x speedup.
 */

static int N_val, C_val, R_target;
static uint32_t *XT; // [n*(n-1)/2][C_val]

static inline int pair_idx(int a, int k) {
    return k * (k - 1) / 2 + a;
}

static void build_group(int n) {
    N_val = 1;
    for (int i = 2; i <= n; i++) N_val *= i;

    uint8_t *perms = malloc((size_t)N_val * n);
    uint8_t p[16];
    for (int i = 0; i < n; i++) p[i] = (uint8_t)i;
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

    int fact[16];
    fact[0] = 1;
    for (int i = 1; i <= n; i++) fact[i] = fact[i - 1] * i;

    #define PERM_IDX(arr, out) do { \
        int _idx = 0; \
        for (int _i = 0; _i < n; _i++) { \
            int _cnt = 0; \
            for (int _j = _i + 1; _j < n; _j++) if ((arr)[_j] < (arr)[_i]) _cnt++; \
            _idx += _cnt * fact[n - 1 - _i]; \
        } \
        (out) = _idx; \
    } while(0)

    uint32_t *orb_id = malloc((size_t)N_val * sizeof(uint32_t));
    uint32_t *rep_perm = malloc((size_t)N_val * sizeof(uint32_t));
    int r_inv = 0;
    C_val = 0;

    for (int idx = 0; idx < N_val; idx++) {
        uint8_t *q = perms + (size_t)idx * n;
        uint8_t invp[16];
        for (int i = 0; i < n; i++) invp[q[i]] = (uint8_t)i;
        int j;
        PERM_IDX(invp, j);
        if (idx <= j) {
            if (idx == j) r_inv++;
            orb_id[idx] = (uint32_t)C_val;
            orb_id[j] = (uint32_t)C_val;
            rep_perm[C_val] = (uint32_t)idx;
            C_val++;
        }
    }
    R_target = r_inv;

    int num_pairs = n * (n - 1) / 2;
    XT = malloc((size_t)num_pairs * C_val * sizeof(uint32_t));
    for (int k = 1; k < n; k++) {
        for (int a = 0; a < k; a++) {
            int pid = pair_idx(a, k);
            uint32_t *row = XT + (size_t)pid * C_val;
            for (int c = 0; c < C_val; c++) {
                uint8_t q[16];
                memcpy(q, perms + (size_t)rep_perm[c] * n, n);
                for (int i = 0; i < n; i++) {
                    if (q[i] == a) q[i] = (uint8_t)k;
                    else if (q[i] == k) q[i] = (uint8_t)a;
                }
                int j;
                PERM_IDX(q, j);
                row[c] = orb_id[j];
            }
        }
    }
    free(perms);
    free(orb_id);
    free(rep_perm);
}

static void mul_X(int k, const int64_t *v, int64_t *out, int64_t *max_abs) {
    memset(out, 0, (size_t)C_val * sizeof(int64_t));
    for (int a = 0; a < k; a++) {
        const uint32_t *map = XT + (size_t)pair_idx(a, k) * C_val;
        for (int c = 0; c < C_val; c++) {
            out[c] += v[map[c]];
        }
    }
    int64_t mx = 0;
    for (int c = 0; c < C_val; c++) {
        int64_t val = out[c];
        if (val < 0) val = -val;
        if (val > mx) mx = val;
    }
    *max_abs = mx;
}

static uint64_t modinv(uint64_t a, uint64_t p) {
    uint64_t res = 1, b = p - 2;
    a %= p;
    while (b) {
        if (b & 1) res = (unsigned __int128)res * a % p;
        a = (unsigned __int128)a * a % p;
        b >>= 1;
    }
    return res;
}

#define NCHK 32

typedef struct {
    int K;
    uint32_t P;
    int rank;
    int *piv_col;
    uint32_t *rows;    // [R_target][K] full rows on K cols
    uint32_t *piv_sub; // [R_target][R_target] echelon entries on piv_col[0..rank-1]
    uint32_t *chk_sub; // [R_target][NCHK] echelon entries on NCHK random checksums
    uint32_t *chk_wt;  // [K][NCHK] random weights in [0, P) (transposed for sequential scan)
    int64_t *tmp;      // [K]
    int64_t *coeffs;   // [R_target]
} Echelon;

static Echelon *ech_new(int K, uint32_t P) {
    Echelon *e = malloc(sizeof(Echelon));
    e->K = K;
    e->P = P;
    e->rank = 0;
    e->piv_col = malloc((size_t)R_target * sizeof(int));
    e->rows = malloc((size_t)R_target * K * sizeof(uint32_t));
    e->piv_sub = malloc((size_t)R_target * R_target * sizeof(uint32_t));
    e->chk_sub = malloc((size_t)R_target * NCHK * sizeof(uint32_t));
    e->chk_wt = malloc((size_t)K * NCHK * sizeof(uint32_t));
    e->tmp = malloc((size_t)K * sizeof(int64_t));
    e->coeffs = malloc((size_t)R_target * sizeof(int64_t));
    uint64_t rng = 987654321ULL + P * 1000003ULL;
    for (int j = 0; j < K; j++) {
        uint32_t *wt = e->chk_wt + (size_t)j * NCHK;
        for (int t = 0; t < NCHK; t++) {
            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
            wt[t] = (uint32_t)((rng >> 32) % P);
        }
    }
    return e;
}

static void ech_free(Echelon *e) {
    free(e->piv_col);
    free(e->rows);
    free(e->piv_sub);
    free(e->chk_sub);
    free(e->chk_wt);
    free(e->tmp);
    free(e->coeffs);
    free(e);
}

static int ech_add(Echelon *e, const int64_t *v, const int *cols) {
    int64_t P = (int64_t)e->P;
    int K = e->K;
    int r = e->rank;
    int nchk = (P >= 65521) ? 8 : NCHK;

    // Stage 1: reduce v mod P once into w, compute nchk checksums in single pass
    int64_t * restrict w = e->tmp;
    int64_t wpiv[3000];
    int64_t wchk[NCHK] = {0};
    for (int j = 0; j < K; j++) {
        int64_t val = v[cols[j]];
        if (val == 0) { w[j] = 0; continue; } // fast skip for sparse vectors!
        int64_t x = val % P;
        if (x < 0) x += P;
        w[j] = x;
        if (x == 0) continue;
        const uint32_t * restrict wt = e->chk_wt + (size_t)j * NCHK;
        for (int t = 0; t < nchk; t++) {
            wchk[t] += x * (int64_t)wt[t];
        }
    }
    for (int t = 0; t < nchk; t++) wchk[t] %= P;
    for (int k = 0; k < r; k++) wpiv[k] = w[e->piv_col[k]];

    for (int i = 0; i < r; i++) {
        int64_t c = wpiv[i] % P;
        if (c < 0) c += P;
        e->coeffs[i] = c;
        if (c == 0) continue;
        const uint32_t * restrict psub = e->piv_sub + (size_t)i * R_target;
        for (int k = i + 1; k < r; k++) {
            wpiv[k] -= c * (int64_t)psub[k];
        }
        const uint32_t * restrict csub = e->chk_sub + (size_t)i * NCHK;
        for (int t = 0; t < nchk; t++) {
            wchk[t] -= c * (int64_t)csub[t];
        }
    }

    int chk_nz = 0;
    for (int t = 0; t < nchk; t++) {
        if ((wchk[t] % P) != 0) { chk_nz = 1; break; }
    }
    if (!chk_nz) return 0; // Dependent with prob >= 1 - P^{-nchk}

    // Stage 2: Accepted! w already has v[cols[j]] % P
    for (int i = 0; i < r; i++) {
        int64_t c = e->coeffs[i];
        if (c == 0) continue;
        const uint32_t * restrict erow = e->rows + (size_t)i * K;
        for (int j = 0; j < K; j++) {
            w[j] -= c * (int64_t)erow[j];
        }
    }
    int nz = -1;
    for (int j = 0; j < K; j++) {
        int64_t x = w[j] % P;
        if (x < 0) x += P;
        w[j] = x;
        if (x != 0 && nz == -1) nz = j;
    }
    if (nz == -1) return 0;

    uint64_t inv = modinv((uint64_t)w[nz], (uint64_t)P);
    uint32_t * restrict dst = e->rows + (size_t)r * K;
    for (int j = 0; j < K; j++) {
        dst[j] = (uint32_t)(((uint64_t)w[j] * inv) % (uint64_t)P);
    }

    // Update piv_sub and chk_sub
    for (int i = 0; i < r; i++) {
        e->piv_sub[(size_t)i * R_target + r] = e->rows[(size_t)i * K + nz];
    }
    for (int k = 0; k <= r; k++) {
        int col = (k < r) ? e->piv_col[k] : nz;
        e->piv_sub[(size_t)r * R_target + k] = dst[col];
    }
    for (int t = 0; t < nchk; t++) e->chk_sub[(size_t)r * NCHK + t] = 0;
    uint64_t acc[NCHK] = {0};
    for (int j = 0; j < K; j++) {
        uint64_t dj = dst[j];
        if (dj == 0) continue;
        const uint32_t * restrict wt = e->chk_wt + (size_t)j * NCHK;
        for (int t = 0; t < nchk; t++) acc[t] += dj * (uint64_t)wt[t];
    }
    for (int t = 0; t < nchk; t++) e->chk_sub[(size_t)r * NCHK + t] = (uint32_t)(acc[t] % (uint64_t)P);

    e->piv_col[r] = nz;
    e->rank++;
    return 1;
}

int main(int argc, char **argv) {
    int n = argc > 1 ? atoi(argv[1]) : 8;
    int K_req = argc > 2 ? atoi(argv[2]) : 20542;
    clock_t t0 = clock();
    build_group(n);
    printf("n=%d N=%d C=%d r_target=%d (group built in %.2fs)\n",
           n, N_val, C_val, R_target, (double)(clock() - t0) / CLOCKS_PER_SEC);
    fflush(stdout);

    int K = K_req < C_val ? K_req : C_val;
    int *cols = malloc((size_t)K * sizeof(int));
    for (int j = 0; j < K; j++) cols[j] = j;

    uint32_t P_big = 65521U;
    Echelon *ech = ech_new(K, P_big);

    int64_t **G = malloc((size_t)R_target * sizeof(int64_t *));
    int words[3000][32];
    int word_len[3000];
    int nG = 0;

    int64_t *e0 = calloc((size_t)C_val, sizeof(int64_t));
    e0[0] = 1;
    G[0] = e0;
    word_len[0] = 0;
    ech_add(ech, e0, cols);
    nG = 1;

    int64_t *buf = malloc((size_t)C_val * sizeof(int64_t));
    int64_t global_max = 1;
    int q = 0;
    while (q < nG && nG < R_target) {
        for (int k = 1; k < n && nG < R_target; k++) {
            int64_t mx = 0;
            mul_X(k, G[q], buf, &mx);
            if (mx > global_max) global_max = mx;
            if (mx >= (1LL << 56)) {
                fprintf(stderr, "OVERFLOW RISK mx=%lld\n", (long long)mx);
                return 2;
            }
            if (ech_add(ech, buf, cols)) {
                G[nG] = malloc((size_t)C_val * sizeof(int64_t));
                memcpy(G[nG], buf, (size_t)C_val * sizeof(int64_t));
                word_len[nG] = word_len[q] + 1;
                memcpy(words[nG], words[q], word_len[q] * sizeof(int));
                words[nG][word_len[q]] = k;
                nG++;
                if (nG % 250 == 0 || nG == R_target) {
                    printf("  BFS basis nG=%d/%d (deg=%d, max_abs=%lld, %.1fs)\n",
                           nG, R_target, word_len[nG-1], (long long)global_max,
                           (double)(clock() - t0) / CLOCKS_PER_SEC);
                    fflush(stdout);
                }
            }
        }
        q++;
    }

    if (nG != R_target) {
        printf("FAILED to reach R_target=%d on K=%d columns (got %d)! Increase K.\n", R_target, K, nG);
        return 1;
    }

    if (n == 9) {
        FILE *fw = fopen("gt_n9_words.txt", "w");
        for (int i = 0; i < nG; i++) {
            for (int j = 0; j < word_len[i]; j++) {
                fprintf(fw, "%s%d", j ? " " : "", words[i][j]);
            }
            fprintf(fw, "\n");
        }
        fclose(fw);
        FILE *fs = fopen("gt_n9_pivcols_orb.txt", "w");
        for (int i = 0; i < nG; i++) {
            fprintf(fs, "%d\n", cols[ech->piv_col[i]]);
        }
        fclose(fs);
        printf("  Saved gt_n9_words.txt and gt_n9_pivcols_orb.txt\n");
        fflush(stdout);
    }

    // Check mod p ranks for small primes
    int primes[] = {2, 3, 5, 7, 11, 13};
    int nprimes = 6;
    for (int pi = 0; pi < nprimes; pi++) {
        uint32_t p = (uint32_t)primes[pi];
        Echelon *ep = ech_new(K, p);
        for (int i = 0; i < nG && ep->rank < R_target; i++) {
            ech_add(ep, G[i], cols);
        }
        for (int i = 0; i < nG && ep->rank < R_target; i++) {
            for (int k = 1; k < n && ep->rank < R_target; k++) {
                int64_t mx = 0;
                mul_X(k, G[i], buf, &mx);
                ech_add(ep, buf, cols);
            }
        }
        printf("  prime p=%2u: rank on K=%d cols = %d / %d (%.1fs)\n",
               p, K, ep->rank, R_target,
               (double)(clock() - t0) / CLOCKS_PER_SEC);
        fflush(stdout);
        ech_free(ep);
    }

    ech_free(ech);
    free(buf);
    for (int i = 0; i < nG; i++) free(G[i]);
    free(G);
    free(cols);
    free(XT);
    return 0;
}
