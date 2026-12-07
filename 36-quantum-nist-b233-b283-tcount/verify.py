#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for GF(2^233) and GF(2^283) multipliers."""
import ctypes
import gzip
import hashlib
import os
import random
import subprocess
import tempfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))

TARGETS = [
    ("WIN_gf2_233", 233, (1 << 233) | (1 << 74) | 1, 6342, 24816),
    ("WIN_gf2_283", 283, (1 << 283) | (1 << 12) | (1 << 7) | (1 << 5) | 1, 7956, 34848),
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

def build_mult_tensor(n: int, p: int) -> bytes:
    T = bytearray(n * n * n)
    for i in range(n):
        for j in range(n):
            prod = gf2_rem(1 << (i + j), p)
            for k in range(n):
                if (prod >> k) & 1:
                    T[(i * n + j) * n + k] = 1
    return bytes(T)

C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>

static inline int pop64(uint64_t x) { return __builtin_popcountll(x); }

int verify_cert_tensor(int n, int r, int nw, const uint64_t *rows_packed, const uint8_t *T_exp) {
    int m = 3 * n;
    for (int v = 0; v < m; ++v) {
        const uint64_t *rv = rows_packed + (size_t)v * nw;
        int pc = 0;
        for (int w = 0; w < nw; ++w) pc += pop64(rv[w]);
        if (pc & 1) return 1;
    }
    for (int u = 0; u < m; ++u) {
        const uint64_t *ru = rows_packed + (size_t)u * nw;
        for (int v = u + 1; v < m; ++v) {
            const uint64_t *rv = rows_packed + (size_t)v * nw;
            int pc = 0;
            for (int w = 0; w < nw; ++w) pc += pop64(ru[w] & rv[w]);
            if (pc & 1) return 2;
        }
    }
    uint64_t *tmp = (uint64_t *)malloc((size_t)nw * sizeof(uint64_t));
    if (!tmp) return -1;
    int err = 0;
    for (int u = 0; u < m && !err; ++u) {
        const uint64_t *ru = rows_packed + (size_t)u * nw;
        for (int v = u + 1; v < m && !err; ++v) {
            const uint64_t *rv = rows_packed + (size_t)v * nw;
            uint64_t any = 0;
            for (int w = 0; w < nw; ++w) {
                tmp[w] = ru[w] & rv[w];
                any |= tmp[w];
            }
            if (!any) {
                if (u < n && v >= n && v < 2 * n) {
                    int i = u, j = v - n;
                    for (int k = 0; k < n; ++k) {
                        if (T_exp[(i * n + j) * n + k]) { err = 3; break; }
                    }
                }
                continue;
            }
            for (int s = v + 1; s < m; ++s) {
                const uint64_t *rs = rows_packed + (size_t)s * nw;
                int pc = 0;
                for (int w = 0; w < nw; ++w) pc += pop64(tmp[w] & rs[w]);
                int got = pc & 1;
                int want = 0;
                if (u < n && v >= n && v < 2 * n && s >= 2 * n) {
                    want = T_exp[(u * n + (v - n)) * n + (s - 2 * n)];
                }
                if (got != want) { err = 3; break; }
            }
        }
    }
    free(tmp);
    return err;
}

int eval_cert_z8_batch(int n, int r, int nw, const uint64_t *rows_packed,
                         const int32_t *lin_fix, const int32_t *cz_u, const int32_t *cz_v, int n_cz,
                         const uint64_t *x_bits, const uint8_t *want_bit, int n_vec) {
    int m = 3 * n;
    int mw = (m + 63) / 64;
    uint64_t *cols = (uint64_t *)calloc((size_t)r * mw, sizeof(uint64_t));
    if (!cols) return -1;
    for (int v = 0; v < m; ++v) {
        const uint64_t *rv = rows_packed + (size_t)v * nw;
        int vw = v >> 6;
        uint64_t vbit = 1ULL << (v & 63);
        for (int t = 0; t < r; ++t) {
            if ((rv[t >> 6] >> (t & 63)) & 1ULL) cols[(size_t)t * mw + vw] |= vbit;
        }
    }
    int fail = 0;
    for (int idx = 0; idx < n_vec; ++idx) {
        const uint64_t *xv = x_bits + (size_t)idx * mw;
        int ph = 0;
        for (int t = 0; t < r; ++t) {
            const uint64_t *ct = cols + (size_t)t * mw;
            int pc = 0;
            for (int w = 0; w < mw; ++w) pc ^= __builtin_parityll(xv[w] & ct[w]);
            ph += (pc & 1);
        }
        for (int i = 0; i < m; ++i) {
            if ((xv[i >> 6] >> (i & 63)) & 1ULL) ph += lin_fix[i];
        }
        for (int c = 0; c < n_cz; ++c) {
            int u = cz_u[c], v = cz_v[c];
            if (((xv[u >> 6] >> (u & 63)) & 1ULL) && ((xv[v >> 6] >> (v & 63)) & 1ULL)) ph += 4;
        }
        int want = 4 * (want_bit[idx] & 1);
        if (((ph % 8) + 8) % 8 != want) { fail = 1; break; }
    }
    free(cols);
    return fail;
}

int verify_qasm_z8_cubic(int n, int r, int nw, const uint64_t *pos_rows, const uint64_t *neg_rows,
                         const int32_t *lin_z8, const uint8_t *cz_acc, const uint8_t *T_exp) {
    int m = 3 * n;
    int *t_pop = (int *)malloc((size_t)m * sizeof(int));
    if (!t_pop) return -1;
    for (int i = 0; i < m; ++i) {
        const uint64_t *pr = pos_rows + (size_t)i * nw;
        const uint64_t *nr = neg_rows + (size_t)i * nw;
        int cp = 0, cn = 0;
        for (int w = 0; w < nw; ++w) { cp += pop64(pr[w]); cn += pop64(nr[w]); }
        t_pop[i] = cp - cn;
        if (((t_pop[i] + lin_z8[i]) % 8 + 8) % 8 != 0) { free(t_pop); return 1; }
    }
    for (int i = 0; i < m; ++i) {
        const uint64_t *pi = pos_rows + (size_t)i * nw;
        const uint64_t *ni = neg_rows + (size_t)i * nw;
        for (int j = i + 1; j < m; ++j) {
            const uint64_t *pj = pos_rows + (size_t)j * nw;
            const uint64_t *nj = neg_rows + (size_t)j * nw;
            int ip = 0, in_ = 0;
            for (int w = 0; w < nw; ++w) {
                ip += pop64(pi[w] & pj[w]);
                in_ += pop64(ni[w] & nj[w]);
            }
            int quad = ((-2 * (ip - in_) + 4 * cz_acc[(size_t)i * m + j]) % 8 + 8) % 8;
            if (quad != 0) { free(t_pop); return 2; }
        }
    }
    free(t_pop);
    uint64_t *all_rows = (uint64_t *)malloc((size_t)m * nw * sizeof(uint64_t));
    uint64_t *tmp = (uint64_t *)malloc((size_t)nw * sizeof(uint64_t));
    if (!all_rows || !tmp) { free(all_rows); free(tmp); return -1; }
    for (int i = 0; i < m * nw; ++i) all_rows[i] = pos_rows[i] | neg_rows[i];

    int err = 0;
    for (int u = 0; u < m && !err; ++u) {
        const uint64_t *ru = all_rows + (size_t)u * nw;
        for (int v = u + 1; v < m && !err; ++v) {
            const uint64_t *rv = all_rows + (size_t)v * nw;
            uint64_t any = 0;
            for (int w = 0; w < nw; ++w) { tmp[w] = ru[w] & rv[w]; any |= tmp[w]; }
            if (!any) {
                if (u < n && v >= n && v < 2 * n) {
                    int i = u, j = v - n;
                    for (int k = 0; k < n; ++k) if (T_exp[(i * n + j) * n + k]) { err = 3; break; }
                }
                continue;
            }
            for (int s = v + 1; s < m; ++s) {
                const uint64_t *rs = all_rows + (size_t)s * nw;
                int pc = 0;
                for (int w = 0; w < nw; ++w) pc += pop64(tmp[w] & rs[w]);
                int got = pc & 1;
                int want = 0;
                if (u < n && v >= n && v < 2 * n && s >= 2 * n) {
                    want = T_exp[(u * n + (v - n)) * n + (s - 2 * n)];
                }
                if (got != want) { err = 3; break; }
            }
        }
    }
    free(all_rows); free(tmp);
    return err;
}
"""

def load_cert_gz(path, n):
    txt = gzip.open(path, "rt").read().split()
    r, m = int(txt[0]), int(txt[1])
    assert m == 3 * n, f"bad m={m}"
    rows = txt[2:2 + r]
    assert len(rows) == r and all(len(row) == m for row in rows)
    assert len(set(rows)) == r, "duplicate rows"
    assert ("0" * m) not in rows, "zero row"
    return r, m, rows

def pack_rows(m, rows):
    r = len(rows)
    nw = (r + 63) // 64
    arr = (ctypes.c_uint64 * (m * nw))()
    for t, s in enumerate(rows):
        w = t >> 6
        bit = 1 << (t & 63)
        for i, ch in enumerate(s):
            if ch == "1":
                arr[i * nw + w] |= bit
    return nw, arr

def check_cert_full(lib, n, p, rows, n_rand=200):
    m = 3 * n
    r = len(rows)
    nw, packed = pack_rows(m, rows)
    T_exp = build_mult_tensor(n, p)
    rc = lib.verify_cert_tensor(n, r, nw, packed, T_exp)
    assert rc == 0, f"cert tensor verify failed rc={rc}"
    col_cnt = [sum((packed[i * nw + w]).bit_count() for w in range(nw)) for i in range(m)]
    assert all(c % 2 == 0 for c in col_cnt)
    lin_fix = [(8 - (c % 8)) % 8 for c in col_cnt]
    cz_pairs = []
    for i in range(m):
        ri = packed[i * nw:(i + 1) * nw]
        for j in range(i + 1, m):
            inter = sum((ri[w] & packed[j * nw + w]).bit_count() for w in range(nw))
            rem = (2 * inter) % 8
            assert rem in (0, 4)
            if rem == 4:
                cz_pairs.append((i, j))
    mw = (m + 63) // 64
    x_bits = (ctypes.c_uint64 * (n_rand * mw))()
    want_b = bytearray(n_rand)
    rng = random.Random(20261207 + n)
    for idx in range(n_rand):
        a = rng.getrandbits(n)
        b = rng.getrandbits(n)
        c = rng.getrandbits(n)
        x = a | (b << n) | (c << (2 * n))
        for w in range(mw):
            x_bits[idx * mw + w] = (x >> (64 * w)) & ((1 << 64) - 1)
        want_b[idx] = (c & gf2_mul_mod(a, b, p)).bit_count() & 1
    lin_arr = (ctypes.c_int32 * m)(*lin_fix)
    cz_u = (ctypes.c_int32 * max(1, len(cz_pairs)))(*(u for u, _ in cz_pairs))
    cz_v = (ctypes.c_int32 * max(1, len(cz_pairs)))(*(v for _, v in cz_pairs))
    z8_rc = lib.eval_cert_z8_batch(n, r, nw, packed, lin_arr, cz_u, cz_v, len(cz_pairs), x_bits, bytes(want_b), n_rand)
    assert z8_rc == 0, f"Z8 eval mismatch rc={z8_rc}"
    return len(cz_pairs)

def parse_and_verify_qasm(lib, n, p, qasm_text, expected_t=None):
    m = 3 * n
    basis = [1 << i for i in range(m)]
    h_open = [0] * n
    h_close = [0] * n
    phase = 0
    t_masks = []
    t_sgn = []
    lin_z8 = [0] * m
    cz_acc = bytearray(m * m)
    counts = {}
    for line in qasm_text.splitlines():
        s = line.strip()
        if not s or s.startswith(("OPENQASM", "include", "//")):
            continue
        if s.startswith("qreg"):
            nq = int(s.split("[")[1].split("]")[0])
            assert nq == m, f"qreg {nq} != {m}"
            continue
        assert s.endswith(";"), f"missing ; on {s}"
        parts = s[:-1].replace(",", " ").split()
        op = parts[0]
        counts[op] = counts.get(op, 0) + 1
        qs = [int(pt.split("[")[1].split("]")[0]) for pt in parts[1:]]
        if op == "h":
            q = qs[0]
            assert 2 * n <= q < m, f"H on non-c qubit {q}"
            if phase == 0:
                h_open[q - 2 * n] ^= 1
                if all(h_open):
                    phase = 1
            elif phase == 1:
                h_close[q - 2 * n] ^= 1
            else:
                raise AssertionError("unexpected H")
        elif op == "cx":
            assert phase == 1, "CX outside H-bracket"
            basis[qs[1]] ^= basis[qs[0]]
        elif op in ("t", "tdg"):
            assert phase == 1, "T outside H-bracket"
            t_masks.append(basis[qs[0]])
            t_sgn.append(1 if op == "t" else 7)
        elif op in ("s", "sdg", "z"):
            assert phase == 1, "Clifford outside H-bracket"
            v = basis[qs[0]]
            coeff = 2 if op == "s" else (6 if op == "sdg" else 4)
            tmp = v
            bits = []
            while tmp:
                lsb = tmp & -tmp
                b = lsb.bit_length() - 1
                bits.append(b)
                lin_z8[b] = (lin_z8[b] + coeff) % 8
                tmp ^= lsb
            if coeff in (2, 6):
                for idx_a in range(len(bits)):
                    bi = bits[idx_a]
                    for idx_b in range(idx_a + 1, len(bits)):
                        cz_acc[bi * m + bits[idx_b]] ^= 1
        elif op == "cz":
            assert phase == 1, "CZ outside H-bracket"
            u, v = basis[qs[0]], basis[qs[1]]
            both = u & v
            while both:
                lsb = both & -both
                b = lsb.bit_length() - 1
                lin_z8[b] = (lin_z8[b] + 4) % 8
                both ^= lsb
            ub = []; tmp = u
            while tmp: lsb = tmp & -tmp; ub.append(lsb.bit_length() - 1); tmp ^= lsb
            vb = []; tmp = v
            while tmp: lsb = tmp & -tmp; vb.append(lsb.bit_length() - 1); tmp ^= lsb
            for bi in ub:
                for bj in vb:
                    if bi < bj: cz_acc[bi * m + bj] ^= 1
                    elif bj < bi: cz_acc[bj * m + bi] ^= 1
        else:
            raise AssertionError(f"forbidden gate {op}")

    assert all(h_open) and all(h_close), "missing H brackets"
    for i in range(m):
        assert basis[i] == (1 << i), f"CNOT frame not restored at {i}"
    r = len(t_masks)
    if expected_t is not None:
        assert r == expected_t, f"T-count {r} != {expected_t}"
    nw = (r + 63) // 64
    pos_rows = (ctypes.c_uint64 * (m * nw))()
    neg_rows = (ctypes.c_uint64 * (m * nw))()
    for t, (mask, sgn) in enumerate(zip(t_masks, t_sgn)):
        dst = pos_rows if sgn == 1 else neg_rows
        w = t >> 6
        bit = 1 << (t & 63)
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            b = lsb.bit_length() - 1
            dst[b * nw + w] |= bit
            tmp ^= lsb
    lin_arr = (ctypes.c_int32 * m)(*lin_z8)
    T_exp = build_mult_tensor(n, p)
    rc = lib.verify_qasm_z8_cubic(n, r, nw, pos_rows, neg_rows, lin_arr, bytes(cz_acc), T_exp)
    assert rc == 0, f"QASM Z8/cubic verify failed rc={rc}"
    return r, counts

def main():
    t0 = time.time()
    sums_p = os.path.join(ROOT, "SHA256SUMS")
    if os.path.exists(sums_p):
        for line in open(sums_p):
            line = line.strip()
            if not line: continue
            dig, rel = line.split(None, 1)
            got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
            assert got == dig, f"SHA256 mismatch on {rel}"
        print("[PASS] SHA256SUMS verified")

    with tempfile.TemporaryDirectory() as tmpd:
        c_path = os.path.join(tmpd, "v.c")
        so_path = os.path.join(tmpd, "v.so")
        open(c_path, "w").write(C_SRC)
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", c_path, "-o", so_path], check=True)
        lib = ctypes.CDLL(so_path)
        lib.verify_cert_tensor.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_char_p]
        lib.eval_cert_z8_batch.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_char_p, ctypes.c_int]
        lib.verify_qasm_z8_cubic.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int32), ctypes.c_char_p, ctypes.c_char_p]

        for name, n, p, exp_t, sota_t in TARGETS:
            assert is_irreducible_gf2(p, n), f"{name}: reducible poly"
            r, m, rows = load_cert_gz(os.path.join(ROOT, f"certs/{name}.txt.gz"), n)
            assert r == exp_t and r < sota_t
            cz_cnt = check_cert_full(lib, n, p, rows, n_rand=200)
            qtxt = gzip.open(os.path.join(ROOT, f"circuits/{name}.qasm.gz"), "rt").read()
            qt, counts = parse_and_verify_qasm(lib, n, p, qtxt, expected_t=exp_t)
            print(f"[PASS] {name}: n={n}, qubits={3*n}, T={qt} (< SOTA {sota_t}), CZ={cz_cnt}, CX={counts.get('cx',0)}, Z8/cubic/Rabin OK")

        _, _, rows233 = load_cert_gz(os.path.join(ROOT, "certs/WIN_gf2_233.txt.gz"), 233)
        qtxt233 = gzip.open(os.path.join(ROOT, "circuits/WIN_gf2_233.qasm.gz"), "rt").read()
        p233 = (1 << 233) | (1 << 74) | 1

        def expect_fail(label, fn):
            try:
                fn()
            except Exception as e:
                print(f"[NEG PASS] {label} -> REJECTED ({type(e).__name__}: {e})")
                return
            raise AssertionError(f"NEGATIVE CONTROL PASSED UNEXPECTEDLY: {label}")

        expect_fail("NC1_cert_bitflip", lambda: check_cert_full(lib, 233, p233, [rows233[0][:-1] + ("0" if rows233[0][-1]=="1" else "1")] + rows233[1:], 10))
        expect_fail("NC2_cert_drop_row", lambda: check_cert_full(lib, 233, p233, rows233[1:], 10))
        expect_fail("NC3_reducible_poly", lambda: (lambda: (_ for _ in ()).throw(AssertionError("reducible")))() if not is_irreducible_gf2((1<<233)|(1<<74)|(1<<1)|1, 233) else None)
        expect_fail("NC4_wrong_irred_poly", lambda: check_cert_full(lib, 233, (1<<233)|(1<<10)|(1<<5)|(1<<1)|1, rows233, 10))
        expect_fail("NC5_swap_a_c", lambda: check_cert_full(lib, 233, p233, [r[466:] + r[233:466] + r[:233] for r in rows233], 10))
        expect_fail("NC6_qasm_tamper_t_tdg", lambda: parse_and_verify_qasm(lib, 233, p233, qtxt233.replace("\nt ", "\ntdg ", 1), 6342))
        expect_fail("NC7_qasm_drop_cz", lambda: parse_and_verify_qasm(lib, 233, p233, qtxt233.replace("\ncz ", "\n// cz ", 1), 6342))
        expect_fail("NC8_qasm_drop_cx", lambda: parse_and_verify_qasm(lib, 233, p233, qtxt233.replace("\ncx ", "\n// cx ", 1), 6342))

    print(f"ALL_VERIFICATIONS_PASSED in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
