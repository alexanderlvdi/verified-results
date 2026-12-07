#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for GF(2^409) (NIST B-409) and GF(2^571) (NIST B-571) multipliers."""
import ctypes
import glob
import gzip
import hashlib
import lzma
import os
import random
import subprocess
import tempfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))

TARGETS = [
    ("WIN_gf2_409", 409, (1 << 409) | (1 << 87) | 1, 11649, 60372),
    ("WIN_gf2_571", 571, (1 << 571) | (1 << 10) | (1 << 5) | (1 << 2) | 1, 16617, 104832),
]

def gf2_deg(a: int) -> int:
    return a.bit_length() - 1

def gf2_rem(a: int, p: int) -> int:
    dp = gf2_deg(p)
    while a >= (1 << dp):
        a ^= p << (gf2_deg(a) - dp)
    return a

def gf2_mul_mod(a: int, b: int, p: int) -> int:
    res = 0
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
    return gf2_rem(res, p)

def gf2_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, gf2_rem(a, b)
    return a

def is_irreducible_gf2(p: int, n: int) -> bool:
    if p < (1 << n) or p >= (1 << (n + 1)) or (p & 1) == 0:
        return False
    primes = set()
    t = n
    d = 2
    while d * d <= t:
        while t % d == 0:
            primes.add(d)
            t //= d
        d += 1
    if t > 1:
        primes.add(t)
    xp = 2
    for _ in range(n):
        xp = gf2_mul_mod(xp, xp, p)
    if xp != 2:
        return False
    for q in primes:
        x_q = 2
        for _ in range(n // q):
            x_q = gf2_mul_mod(x_q, x_q, p)
        if gf2_gcd(p, x_q ^ 2) != 1:
            return False
    return True

def build_x_pow_packed(n: int, p: int):
    ncw = (n + 63) // 64
    arr = (ctypes.c_uint64 * ((2 * n - 1) * ncw))()
    for t in range(2 * n - 1):
        val = gf2_rem(1 << t, p)
        for kw in range(ncw):
            arr[t * ncw + kw] = (val >> (64 * kw)) & 0xFFFFFFFFFFFFFFFF
    return arr, ncw

C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static inline int pop64(uint64_t x) { return __builtin_popcountll(x); }

int verify_cert_tensor(int n, int r, int nw, const uint64_t *rows_packed, const uint64_t *xp_packed, int ncw) {
    int nb = (r + 7) / 8;
    uint64_t *tab = (uint64_t *)calloc((size_t)nb * 256 * (size_t)ncw, sizeof(uint64_t));
    if (!tab) return -1;

    uint64_t col_c[8][16];
    for (int b = 0; b < nb; ++b) {
        int base = b * 8;
        memset(col_c, 0, sizeof(col_c));
        for (int bit = 0; bit < 8; ++bit) {
            int t = base + bit;
            if (t >= r) break;
            int w = t >> 6;
            uint64_t mask = 1ULL << (t & 63);
            for (int k = 0; k < n; ++k) {
                if (rows_packed[(2 * n + k) * nw + w] & mask) {
                    col_c[bit][k >> 6] |= (1ULL << (k & 63));
                }
            }
        }
        uint64_t *tb = &tab[(size_t)b * 256 * (size_t)ncw];
        for (int v = 1; v < 256; ++v) {
            int lsb = __builtin_ctz(v);
            int prev = v ^ (1 << lsb);
            const uint64_t *pptr = &tb[prev * ncw];
            uint64_t *dptr = &tb[v * ncw];
            for (int kw = 0; kw < ncw; ++kw) {
                dptr[kw] = pptr[kw] ^ col_c[lsb][kw];
            }
        }
    }

    uint64_t *u = (uint64_t *)malloc((size_t)nw * sizeof(uint64_t));
    if (!u) { free(tab); return -2; }

    int err = 0;
    for (int i = 0; i < n && !err; ++i) {
        const uint64_t *Ai = &rows_packed[(size_t)i * nw];
        for (int j = 0; j < n; ++j) {
            const uint64_t *Bj = &rows_packed[(size_t)(n + j) * nw];
            for (int w = 0; w < nw; ++w) u[w] = Ai[w] & Bj[w];
            uint64_t acc[16] = {0};
            for (int b = 0; b < nb; ++b) {
                uint8_t byte_val = (uint8_t)((u[b >> 3] >> ((b & 7) * 8)) & 0xFFU);
                if (byte_val) {
                    const uint64_t *tp = &tab[((size_t)b * 256 + byte_val) * (size_t)ncw];
                    for (int kw = 0; kw < ncw; ++kw) acc[kw] ^= tp[kw];
                }
            }
            const uint64_t *exp = &xp_packed[(size_t)(i + j) * (size_t)ncw];
            for (int kw = 0; kw < ncw; ++kw) {
                if (acc[kw] != exp[kw]) { err = 1; break; }
            }
            if (err) break;
        }
    }
    free(u);
    free(tab);
    return err;
}

int compute_clifford_from_packed(int m, int nw, const uint64_t *rows_packed,
                               int32_t *lin_z8, int32_t *cz_r, int32_t *cz_c, int max_cz) {
    for (int b = 0; b < m; ++b) {
        int cnt = 0;
        const uint64_t *row = &rows_packed[(size_t)b * nw];
        for (int w = 0; w < nw; ++w) cnt += pop64(row[w]);
        if (cnt & 1) return -1;
        lin_z8[b] = (8 - (cnt % 8)) % 8;
    }
    int n_cz = 0;
    for (int i = 0; i < m; ++i) {
        const uint64_t *ri = &rows_packed[(size_t)i * nw];
        for (int j = i + 1; j < m; ++j) {
            const uint64_t *rj = &rows_packed[(size_t)j * nw];
            int inter = 0;
            for (int w = 0; w < nw; ++w) inter += pop64(ri[w] & rj[w]);
            int rem = (2 * inter) % 8;
            if (rem != 0 && rem != 4) return -2;
            if (rem == 4) {
                if (n_cz >= max_cz) return -3;
                cz_r[n_cz] = i;
                cz_c[n_cz] = j;
                n_cz++;
            }
        }
    }
    return n_cz;
}

int eval_cert_z8_batch(int n, int r, int nw, const uint64_t *rows_packed,
                       const int32_t *lin_z8, const int32_t *cz_rows, const int32_t *cz_cols, int n_cz,
                       const uint64_t *inputs_abc, const uint64_t *expected_c_xor, int n_tests) {
    int m = 3 * n;
    int m_words = (m + 63) / 64;
    int ncw = (n + 63) / 64;
    uint8_t *par = (uint8_t *)malloc((size_t)r);
    if (!par) return -1;
    for (int t = 0; t < n_tests; ++t) {
        const uint64_t *inp = &inputs_abc[(size_t)t * (size_t)m_words];
        memset(par, 0, (size_t)r);
        int32_t z8 = 0;
        for (int b = 0; b < m; ++b) {
            if ((inp[b >> 6] >> (b & 63)) & 1ULL) {
                z8 = (z8 + lin_z8[b]) & 7;
                const uint64_t *row = &rows_packed[(size_t)b * nw];
                for (int col = 0; col < r; ++col) {
                    if ((row[col >> 6] >> (col & 63)) & 1ULL) par[col] ^= 1;
                }
            }
        }
        for (int col = 0; col < r; ++col) z8 = (z8 + par[col]) & 7;
        for (int e = 0; e < n_cz; ++e) {
            int a = cz_rows[e], b = cz_cols[e];
            int ba = (int)((inp[a >> 6] >> (a & 63)) & 1ULL);
            int bb = (int)((inp[b >> 6] >> (b & 63)) & 1ULL);
            if (ba & bb) z8 = (z8 + 4) & 7;
        }
        int32_t exp_par = 0;
        const uint64_t *ec = &expected_c_xor[(size_t)t * (size_t)ncw];
        for (int k = 0; k < n; ++k) {
            int ck = (int)((inp[(2 * n + k) >> 6] >> ((2 * n + k) & 63)) & 1ULL);
            int ek = (int)((ec[k >> 6] >> (k & 63)) & 1ULL);
            exp_par ^= (ck & ek);
        }
        if (z8 != 4 * exp_par) {
            free(par);
            return 1 + t;
        }
    }
    free(par);
    return 0;
}

int verify_qasm_z8_cubic(int n, int r, int nw, const uint64_t *pos_rows, const uint64_t *neg_rows,
                         const int32_t *lin_z8, const uint8_t *cz_acc, const uint64_t *xp_packed, int ncw) {
    int m = 3 * n;
    for (int b = 0; b < m; ++b) {
        int pc = 0, nc = 0;
        const uint64_t *pr = &pos_rows[(size_t)b * nw];
        const uint64_t *nr = &neg_rows[(size_t)b * nw];
        for (int w = 0; w < nw; ++w) { pc += pop64(pr[w]); nc += pop64(nr[w]); }
        int rem = ((pc - nc + lin_z8[b]) % 8 + 8) % 8;
        if (rem != 0) return 100 + b;
    }
    for (int i = 0; i < m; ++i) {
        const uint64_t *pi = &pos_rows[(size_t)i * nw];
        const uint64_t *ni = &neg_rows[(size_t)i * nw];
        for (int j = i + 1; j < m; ++j) {
            const uint64_t *pj = &pos_rows[(size_t)j * nw];
            const uint64_t *nj = &neg_rows[(size_t)j * nw];
            int ip = 0, in = 0;
            for (int w = 0; w < nw; ++w) { ip += pop64(pi[w] & pj[w]); in += pop64(ni[w] & nj[w]); }
            int cz = cz_acc[(size_t)i * m + j] ? 4 : 0;
            int rem = ((2 * ip - 2 * in + cz) % 8 + 8) % 8;
            if (rem != 0) return 10000;
        }
    }
    uint64_t *all_rows = (uint64_t *)malloc((size_t)m * nw * sizeof(uint64_t));
    if (!all_rows) return -1;
    for (size_t idx = 0; idx < (size_t)m * nw; ++idx) all_rows[idx] = pos_rows[idx] ^ neg_rows[idx];
    int rc = verify_cert_tensor(n, r, nw, all_rows, xp_packed, ncw);
    free(all_rows);
    return rc == 0 ? 0 : 20000;
}

static inline int is_basis_singleton(const uint64_t *vec, int mw) {
    int found = -1;
    for (int w = 0; w < mw; ++w) {
        if (vec[w]) {
            if (found >= 0 || (vec[w] & (vec[w] - 1ULL)) != 0) return -1;
            found = (w << 6) + __builtin_ctzll(vec[w]);
        }
    }
    return found;
}

int parse_and_verify_qasm_c(const char *buf, size_t len, int n, int expected_t,
                            const uint64_t *xp_packed, int ncw,
                            int32_t *out_t, int32_t *out_cz, int64_t *out_cx) {
    int m = 3 * n;
    int mw = (m + 63) / 64;
    uint64_t *basis = (uint64_t *)calloc((size_t)m * mw, sizeof(uint64_t));
    uint8_t *h_open = (uint8_t *)calloc((size_t)m, 1);
    uint8_t *h_close = (uint8_t *)calloc((size_t)m, 1);
    int32_t *lin_z8 = (int32_t *)calloc((size_t)m, sizeof(int32_t));
    uint8_t *cz_acc = (uint8_t *)calloc((size_t)m * m, 1);
    int cap_t = expected_t > 0 ? expected_t + 64 : 32768;
    uint64_t *t_masks = (uint64_t *)malloc((size_t)cap_t * mw * sizeof(uint64_t));
    int8_t *t_sgn = (int8_t *)malloc((size_t)cap_t);
    if (!basis || !h_open || !h_close || !lin_z8 || !cz_acc || !t_masks || !t_sgn) return -1;

    for (int i = 0; i < m; ++i) basis[(size_t)i * mw + (i >> 6)] = 1ULL << (i & 63);

    int t_cnt = 0, cz_cnt = 0;
    int64_t cx_cnt = 0;
    size_t pos = 0;

    auto fail_free = [&](int code) -> int {
        free(basis); free(h_open); free(h_close); free(lin_z8); free(cz_acc); free(t_masks); free(t_sgn);
        return code;
    };

    while (pos < len) {
        while (pos < len && (buf[pos] == ' ' || buf[pos] == '\t' || buf[pos] == '\r' || buf[pos] == '\n')) pos++;
        if (pos >= len) break;
        size_t eol = pos;
        while (eol < len && buf[eol] != '\n') eol++;
        size_t end = eol;
        while (end > pos && (buf[end - 1] == ' ' || buf[end - 1] == '\t' || buf[end - 1] == '\r')) end--;
        size_t slen = end - pos;
        if (slen == 0) { pos = eol + 1; continue; }
        if ((slen >= 2 && buf[pos] == '/' && buf[pos + 1] == '/') ||
            (slen >= 8 && memcmp(buf + pos, "OPENQASM", 8) == 0) ||
            (slen >= 7 && memcmp(buf + pos, "include", 7) == 0) ||
            (slen >= 4 && memcmp(buf + pos, "qreg", 4) == 0)) {
            pos = eol + 1;
            continue;
        }
        if (buf[end - 1] != ';') return fail_free(-2);

        const char *p = buf + pos;
        const char *pe = buf + end - 1;
        auto parse_q = [&](int *qout) -> int {
            while (p < pe && (*p == ' ' || *p == ',' || *p == '\t')) p++;
            if (p + 3 >= pe || p[0] != 'q' || p[1] != '[') return -1;
            p += 2;
            int val = 0;
            if (p >= pe || *p < '0' || *p > '9') return -1;
            while (p < pe && *p >= '0' && *p <= '9') { val = val * 10 + (*p - '0'); p++; }
            if (p >= pe || *p != ']') return -1;
            p++;
            if (val < 0 || val >= m) return -1;
            *qout = val;
            return 0;
        };

        if (p + 3 < pe && p[0] == 'c' && p[1] == 'x' && (p[2] == ' ' || p[2] == '\t')) {
            p += 3;
            int c, t;
            if (parse_q(&c) || parse_q(&t) || c == t) return fail_free(-3);
            uint64_t *bc = &basis[(size_t)c * mw];
            uint64_t *bt = &basis[(size_t)t * mw];
            for (int w = 0; w < mw; ++w) bt[w] ^= bc[w];
            cx_cnt++;
        } else if (p + 2 < pe && p[0] == 't' && (p[1] == ' ' || p[1] == '\t')) {
            p += 2;
            int q;
            if (parse_q(&q)) return fail_free(-4);
            if (t_cnt >= cap_t) {
                cap_t *= 2;
                t_masks = (uint64_t *)realloc(t_masks, (size_t)cap_t * mw * sizeof(uint64_t));
                t_sgn = (int8_t *)realloc(t_sgn, (size_t)cap_t);
                if (!t_masks || !t_sgn) return fail_free(-1);
            }
            memcpy(&t_masks[(size_t)t_cnt * mw], &basis[(size_t)q * mw], (size_t)mw * sizeof(uint64_t));
            t_sgn[t_cnt++] = 1;
        } else if (p + 4 < pe && memcmp(p, "tdg", 3) == 0 && (p[3] == ' ' || p[3] == '\t')) {
            p += 4;
            int q;
            if (parse_q(&q)) return fail_free(-5);
            if (t_cnt >= cap_t) {
                cap_t *= 2;
                t_masks = (uint64_t *)realloc(t_masks, (size_t)cap_t * mw * sizeof(uint64_t));
                t_sgn = (int8_t *)realloc(t_sgn, (size_t)cap_t);
                if (!t_masks || !t_sgn) return fail_free(-1);
            }
            memcpy(&t_masks[(size_t)t_cnt * mw], &basis[(size_t)q * mw], (size_t)mw * sizeof(uint64_t));
            t_sgn[t_cnt++] = -1;
        } else if (p + 3 < pe && p[0] == 'c' && p[1] == 'z' && (p[2] == ' ' || p[2] == '\t')) {
            p += 3;
            int q1, q2;
            if (parse_q(&q1) || parse_q(&q2)) return fail_free(-6);
            int i1 = is_basis_singleton(&basis[(size_t)q1 * mw], mw);
            int i2 = is_basis_singleton(&basis[(size_t)q2 * mw], mw);
            if (i1 < 0 || i2 < 0 || i1 == i2) return fail_free(-7);
            int a = i1 < i2 ? i1 : i2, b = i1 < i2 ? i2 : i1;
            cz_acc[(size_t)a * m + b] ^= 1;
            cz_cnt++;
        } else if (p + 2 < pe && p[0] == 'h' && (p[1] == ' ' || p[1] == '\t')) {
            p += 2;
            int q;
            if (parse_q(&q) || q < 2 * n) return fail_free(-8);
            if (!h_open[q]) h_open[q] = 1;
            else if (!h_close[q]) {
                if (is_basis_singleton(&basis[(size_t)q * mw], mw) != q) return fail_free(-9);
                h_close[q] = 1;
            } else return fail_free(-10);
        } else if (p + 2 < pe && (p[0] == 's' || p[0] == 'z') && (p[1] == ' ' || p[1] == '\t')) {
            int add = (p[0] == 's') ? 2 : 4;
            p += 2;
            int q;
            if (parse_q(&q) || is_basis_singleton(&basis[(size_t)q * mw], mw) != q) return fail_free(-11);
            lin_z8[q] = (lin_z8[q] + add) & 7;
        } else if (p + 4 < pe && memcmp(p, "sdg", 3) == 0 && (p[3] == ' ' || p[3] == '\t')) {
            p += 4;
            int q;
            if (parse_q(&q) || is_basis_singleton(&basis[(size_t)q * mw], mw) != q) return fail_free(-12);
            lin_z8[q] = (lin_z8[q] + 6) & 7;
        } else {
            return fail_free(-13);
        }
        pos = eol + 1;
    }

    for (int q = 2 * n; q < 3 * n; ++q) if (!h_open[q] || !h_close[q]) return fail_free(-14);
    for (int q = 0; q < m; ++q) if (is_basis_singleton(&basis[(size_t)q * mw], mw) != q) return fail_free(-15);
    if (expected_t >= 0 && t_cnt != expected_t) return fail_free(-16);

    int nw = (t_cnt + 63) / 64;
    if (nw == 0) nw = 1;
    uint64_t *pos_rows = (uint64_t *)calloc((size_t)m * nw, sizeof(uint64_t));
    uint64_t *neg_rows = (uint64_t *)calloc((size_t)m * nw, sizeof(uint64_t));
    if (!pos_rows || !neg_rows) return fail_free(-1);
    for (int t = 0; t < t_cnt; ++t) {
        uint64_t *dst = (t_sgn[t] == 1) ? pos_rows : neg_rows;
        int w = t >> 6;
        uint64_t bit = 1ULL << (t & 63);
        const uint64_t *tm = &t_masks[(size_t)t * mw];
        for (int b = 0; b < m; ++b) {
            if ((tm[b >> 6] >> (b & 63)) & 1ULL) dst[(size_t)b * nw + w] |= bit;
        }
    }
    int rc = verify_qasm_z8_cubic(n, t_cnt, nw, pos_rows, neg_rows, lin_z8, cz_acc, xp_packed, ncw);
    free(pos_rows); free(neg_rows);
    *out_t = t_cnt; *out_cz = cz_cnt; *out_cx = cx_cnt;
    return fail_free(rc);
}
"""

def load_cert_gz(path: str, n: int):
    with gzip.open(path, "rt") as f:
        header = f.readline().strip().split()
        r, m = int(header[0]), int(header[1])
        assert m == 3 * n, f"bad m={m} vs {3*n}"
        rows = [line.strip() for line in f if line.strip()]
    assert len(rows) == r, f"row count {len(rows)} != {r}"
    for s in rows:
        assert len(s) == m and set(s) <= {"0", "1"}
    return r, m, rows

def load_qasm_bytes(base_no_ext: str) -> bytes:
    xz_path = base_no_ext + ".qasm.xz"
    gz_path = base_no_ext + ".qasm.gz"
    if os.path.exists(xz_path):
        return lzma.open(xz_path, "rb").read()
    parts = sorted(glob.glob(base_no_ext + ".qasm.xz.part*"))
    if parts:
        raw = b"".join(open(p, "rb").read() for p in parts)
        return lzma.decompress(raw)
    if os.path.exists(gz_path):
        return gzip.open(gz_path, "rb").read()
    raise FileNotFoundError(f"Missing compressed QASM for {base_no_ext}")

def check_cert_full(lib, n: int, p: int, rows, n_rand: int = 200):
    r = len(rows)
    m = 3 * n
    nw = (r + 63) // 64
    packed = (ctypes.c_uint64 * (m * nw))()
    for t, s in enumerate(rows):
        w = t >> 6
        bit = 1 << (t & 63)
        for b, ch in enumerate(s):
            if ch == "1":
                packed[b * nw + w] |= bit
    xp_packed, ncw = build_x_pow_packed(n, p)
    rc = lib.verify_cert_tensor(n, r, nw, packed, xp_packed, ncw)
    assert rc == 0, f"Cubic tensor check failed rc={rc}"

    lin_z8 = (ctypes.c_int32 * m)()
    max_cz = m * (m - 1) // 2
    cz_r_arr = (ctypes.c_int32 * max_cz)()
    cz_c_arr = (ctypes.c_int32 * max_cz)()
    n_cz = lib.compute_clifford_from_packed(m, nw, packed, lin_z8, cz_r_arr, cz_c_arr, max_cz)
    assert n_cz >= 0, f"Clifford check failed rc={n_cz}"

    rng = random.Random(20261207 + n)
    m_words = (m + 63) // 64
    inp_arr = (ctypes.c_uint64 * (n_rand * m_words))()
    exp_arr = (ctypes.c_uint64 * (n_rand * ncw))()
    for t in range(n_rand):
        a = rng.getrandbits(n)
        b = rng.getrandbits(n)
        c = rng.getrandbits(n)
        full = a | (b << n) | (c << (2 * n))
        for mw in range(m_words):
            inp_arr[t * m_words + mw] = (full >> (64 * mw)) & 0xFFFFFFFFFFFFFFFF
        prod = gf2_mul_mod(a, b, p)
        for kw in range(ncw):
            exp_arr[t * ncw + kw] = (prod >> (64 * kw)) & 0xFFFFFFFFFFFFFFFF
    rc2 = lib.eval_cert_z8_batch(n, r, nw, packed, lin_z8, cz_r_arr, cz_c_arr, n_cz, inp_arr, exp_arr, n_rand)
    assert rc2 == 0, f"Z8 batch eval failed at test {rc2 - 1}"
    return n_cz

def parse_and_verify_qasm(lib, n: int, p: int, qbytes: bytes, expected_t=None):
    xp_packed, ncw = build_x_pow_packed(n, p)
    out_t = ctypes.c_int32()
    out_cz = ctypes.c_int32()
    out_cx = ctypes.c_int64()
    exp_t = -1 if expected_t is None else int(expected_t)
    rc = lib.parse_and_verify_qasm_c(qbytes, len(qbytes), n, exp_t, xp_packed, ncw,
                                     ctypes.byref(out_t), ctypes.byref(out_cz), ctypes.byref(out_cx))
    assert rc == 0, f"QASM C verify failed rc={rc}"
    return out_t.value, out_cz.value, out_cx.value

def main():
    t0 = time.time()
    sums_p = os.path.join(ROOT, "SHA256SUMS")
    if os.path.exists(sums_p):
        lines = [ln.strip() for ln in open(sums_p) if ln.strip()]
        for line in lines:
            dig, rel = line.split(None, 1)
            got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
            assert got == dig, f"SHA256 mismatch on {rel}"
        print(f"[PASS] SHA256SUMS verified ({len(lines)} files)", flush=True)

    with tempfile.TemporaryDirectory() as tmpd:
        c_path = os.path.join(tmpd, "v.cpp")
        so_path = os.path.join(tmpd, "v.so")
        open(c_path, "w").write("extern \"C\" {\n" + C_SRC + "\n}\n")
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", c_path, "-o", so_path], check=True)
        lib = ctypes.CDLL(so_path)
        lib.verify_cert_tensor.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.c_int]
        lib.compute_clifford_from_packed.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.c_int]
        lib.eval_cert_z8_batch.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.c_int]
        lib.parse_and_verify_qasm_c.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int64)]

        for name, n, p, exp_t, sota_t in TARGETS:
            assert is_irreducible_gf2(p, n), f"{name}: reducible poly"
            r, m, rows = load_cert_gz(os.path.join(ROOT, f"certs/{name}.txt.gz"), n)
            assert r == exp_t and r < sota_t
            cz_cnt = check_cert_full(lib, n, p, rows, n_rand=200)
            qbytes = load_qasm_bytes(os.path.join(ROOT, f"circuits/{name}"))
            qt, qcz, qcx = parse_and_verify_qasm(lib, n, p, qbytes, expected_t=exp_t)
            print(f"[PASS] {name}: n={n}, qubits={3*n}, T={qt} (< SOTA {sota_t}), CZ={cz_cnt}, CX={qcx}, Z8/cubic/Rabin OK", flush=True)

        _, _, rows409 = load_cert_gz(os.path.join(ROOT, "certs/WIN_gf2_409.txt.gz"), 409)
        qbytes409 = load_qasm_bytes(os.path.join(ROOT, "circuits/WIN_gf2_409"))
        p409 = (1 << 409) | (1 << 87) | 1

        def expect_fail(label, fn):
            try:
                fn()
            except Exception as e:
                print(f"[NEG PASS] {label} -> REJECTED ({type(e).__name__}: {e})", flush=True)
                return
            raise AssertionError(f"NEGATIVE CONTROL PASSED UNEXPECTEDLY: {label}")

        expect_fail("NC1_cert_bitflip", lambda: check_cert_full(lib, 409, p409, [rows409[0][:-1] + ("0" if rows409[0][-1]=="1" else "1")] + rows409[1:], 10))
        expect_fail("NC2_cert_drop_row", lambda: check_cert_full(lib, 409, p409, rows409[1:], 10))
        expect_fail("NC3_reducible_poly", lambda: None if is_irreducible_gf2((1<<409)|(1<<87)|(1<<1)|1, 409) else (_ for _ in ()).throw(AssertionError("reducible")))
        expect_fail("NC4_wrong_irred_poly", lambda: check_cert_full(lib, 409, (1<<409)|(1<<15)|(1<<6)|(1<<1)|1, rows409, 10))
        expect_fail("NC5_swap_a_c", lambda: check_cert_full(lib, 409, p409, [r[818:] + r[409:818] + r[:409] for r in rows409], 10))
        expect_fail("NC6_qasm_tamper_t_tdg", lambda: parse_and_verify_qasm(lib, 409, p409, qbytes409.replace(b"\nt ", b"\ntdg ", 1), 11649))
        expect_fail("NC7_qasm_drop_cz", lambda: parse_and_verify_qasm(lib, 409, p409, qbytes409.replace(b"\ncz ", b"\n// cz ", 1), 11649))
        expect_fail("NC8_qasm_drop_cx", lambda: parse_and_verify_qasm(lib, 409, p409, qbytes409.replace(b"\ncx ", b"\n// cx ", 1), 11649))

    print(f"ALL_VERIFICATIONS_PASSED in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
