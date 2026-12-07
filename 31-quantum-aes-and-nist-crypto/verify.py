#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for 31-quantum-aes-and-nist-crypto."""
import cmath
import ctypes
import gzip
import hashlib
import os
import random
import subprocess
import tempfile
import time
import numpy as np

WINS_DIR = os.path.dirname(os.path.abspath(__file__))

# Pure-Python Rabin irreducibility + polynomial multiplication in GF(2^n)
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

    x_pow = 2
    for _ in range(n):
        x_pow = gf2_mul_mod(x_pow, x_pow, p)
    if x_pow != 2:
        return False

    for q in primes:
        xp = 2
        for _ in range(n // q):
            xp = gf2_mul_mod(xp, xp, p)
        if gf2_gcd(p, xp ^ 2) != 1:
            return False
    return True

def build_mult_tensor(n: int, p: int) -> bytes:
    """Returns n*n*n byte array T[i*n*n + j*n + k] in {0,1}."""
    T = bytearray(n * n * n)
    for i in range(n):
        for j in range(n):
            prod = gf2_rem(1 << (i + j), p)
            for k in range(n):
                if (prod >> k) & 1:
                    T[(i * n + j) * n + k] = 1
    return bytes(T)

C_HELPER_SRC = r"""
#include <stdint.h>
#include <stdlib.h>

static inline int pop64(uint64_t x) { return __builtin_popcountll(x); }

/* Verify GF(2^n) phase-polynomial certificate:
 * rows_packed: m rows, each nw uint64_t words (bit r is 1 iff term r has var v)
 * T_exp: n*n*n bytes (0 or 1)
 * Returns 0 on EXACT match, nonzero error code otherwise:
 *   1 = linear parity mismatch (S1 odd)
 *   2 = quadratic parity mismatch (S2 odd)
 *   3 = cubic tensor mismatch (S3 != target)
 */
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

/* Verify Clifford+T OpenQASM gate stream for GF(2^n) multiplier:
 * Gate opcodes:
 *   0 = H(q), 1 = CX(c,t), 2 = T(q), 3 = TDG(q), 4 = S(q), 5 = SDG(q), 6 = Z(q), 7 = CZ(a,b)
 * Returns 0 on EXACT match, nonzero error code otherwise.
 */
int verify_qasm_symbolic(int n, int n_gates, const int32_t *ops, const int32_t *a1, const int32_t *a2, const uint8_t *T_exp, int *out_tcount) {
    int m = 3 * n;
    if (n_gates < 2 * n) return 10;
    int seen_init_h[1024] = {0}, seen_fin_h[1024] = {0};
    int idx = 0;
    while (idx < n_gates && ops[idx] == 0) {
        int q = a1[idx];
        if (q < 2 * n || q >= m || seen_init_h[q]) return 10;
        seen_init_h[q] = 1;
        idx++;
    }
    for (int q = 2 * n; q < m; ++q) if (!seen_init_h[q]) return 10;

    int end_idx = n_gates;
    while (end_idx > idx && ops[end_idx - 1] == 0) {
        end_idx--;
        int q = a1[end_idx];
        if (q < 2 * n || q >= m || seen_fin_h[q]) return 10;
        seen_fin_h[q] = 1;
    }
    for (int q = 2 * n; q < m; ++q) if (!seen_fin_h[q]) return 10;
    for (int k = idx; k < end_idx; ++k) if (ops[k] == 0) return 10;

    int mw = (m + 63) / 64;
    uint64_t *M = (uint64_t *)calloc((size_t)m * mw, sizeof(uint64_t));
    for (int q = 0; q < m; ++q) M[q * mw + (q >> 6)] |= 1ULL << (q & 63);

    uint8_t *L = (uint8_t *)calloc((size_t)m, 1);
    uint8_t *Q = (uint8_t *)calloc((size_t)m * m, 1);

    int t_cnt = 0;
    for (int k = idx; k < end_idx; ++k) {
        if (ops[k] == 2 || ops[k] == 3) t_cnt++;
    }
    *out_tcount = t_cnt;
    int nw = (t_cnt > 0) ? ((t_cnt + 63) / 64) : 1;
    uint64_t *rows_packed = (uint64_t *)calloc((size_t)m * nw, sizeof(uint64_t));
    int *active = (int *)malloc((size_t)m * sizeof(int));
    int *active2 = (int *)malloc((size_t)m * sizeof(int));
    int t_seen = 0;

    for (int k = idx; k < end_idx; ++k) {
        int op = ops[k];
        if (op == 1) {
            int c = a1[k], t = a2[k];
            if (c == t || c < 0 || c >= m || t < 0 || t >= m) {
                free(M); free(L); free(Q); free(rows_packed); free(active); free(active2); return 11;
            }
            for (int w = 0; w < mw; ++w) M[t * mw + w] ^= M[c * mw + w];
        } else if (op >= 2 && op <= 6) {
            int q = a1[k];
            int w_mod8 = (op == 2) ? 1 : (op == 3) ? 7 : (op == 4) ? 2 : (op == 5) ? 6 : 4;
            int cnt = 0;
            for (int p = 0; p < m; ++p) {
                if ((M[q * mw + (p >> 6)] >> (p & 63)) & 1ULL) active[cnt++] = p;
            }
            for (int i = 0; i < cnt; ++i) {
                int p = active[i];
                L[p] = (L[p] + w_mod8) & 7;
                if (op == 2 || op == 3) {
                    rows_packed[(size_t)p * nw + (t_seen >> 6)] |= 1ULL << (t_seen & 63);
                }
                int qd = (6 * w_mod8) & 7;
                for (int j = i + 1; j < cnt; ++j) {
                    int r = active[j];
                    Q[p * m + r] = (Q[p * m + r] + qd) & 7;
                }
            }
            if (op == 2 || op == 3) t_seen++;
        } else if (op == 7) {
            int qa = a1[k], qb = a2[k];
            int ca = 0, cb = 0;
            for (int p = 0; p < m; ++p) {
                if ((M[qa * mw + (p >> 6)] >> (p & 63)) & 1ULL) active[ca++] = p;
                if ((M[qb * mw + (p >> 6)] >> (p & 63)) & 1ULL) active2[cb++] = p;
            }
            for (int i = 0; i < ca; ++i) {
                int pa = active[i];
                for (int j = 0; j < cb; ++j) {
                    int pb = active2[j];
                    if (pa == pb) L[pa] = (L[pa] + 4) & 7;
                    else if (pa < pb) Q[pa * m + pb] = (Q[pa * m + pb] + 4) & 7;
                    else Q[pb * m + pa] = (Q[pb * m + pa] + 4) & 7;
                }
            }
        }
    }

    int err = 0;
    for (int q = 0; q < m && !err; ++q) {
        for (int p = 0; p < m; ++p) {
            int bit = (M[q * mw + (p >> 6)] >> (p & 63)) & 1ULL;
            if (bit != (p == q ? 1 : 0)) { err = 11; break; }
        }
    }
    for (int p = 0; p < m && !err; ++p) if (L[p] != 0) err = 12;
    for (int p = 0; p < m && !err; ++p)
        for (int r = p + 1; r < m; ++r)
            if (Q[p * m + r] != 0) { err = 13; break; }

    if (!err) {
        uint64_t *tmp = (uint64_t *)malloc((size_t)nw * sizeof(uint64_t));
        for (int u = 0; u < m && !err; ++u) {
            const uint64_t *ru = rows_packed + (size_t)u * nw;
            for (int v = u + 1; v < m && !err; ++v) {
                const uint64_t *rv = rows_packed + (size_t)v * nw;
                uint64_t any = 0;
                for (int w = 0; w < nw; ++w) { tmp[w] = ru[w] & rv[w]; any |= tmp[w]; }
                if (!any) {
                    if (u < n && v >= n && v < 2 * n) {
                        for (int s = 0; s < n; ++s)
                            if (T_exp[(u * n + (v - n)) * n + s]) { err = 14; break; }
                    }
                    continue;
                }
                for (int s = v + 1; s < m; ++s) {
                    const uint64_t *rs = rows_packed + (size_t)s * nw;
                    int pc = 0;
                    for (int w = 0; w < nw; ++w) pc += pop64(tmp[w] & rs[w]);
                    int got = pc & 1;
                    int want = 0;
                    if (u < n && v >= n && v < 2 * n && s >= 2 * n)
                        want = T_exp[(u * n + (v - n)) * n + (s - 2 * n)];
                    if (got != want) { err = 14; break; }
                }
            }
        }
        free(tmp);
    }

    free(M); free(L); free(Q); free(rows_packed); free(active); free(active2);
    return err;
}
"""

def compile_c_helper(tmpdir: str):
    c_path = os.path.join(tmpdir, "vhelper.c")
    so_path = os.path.join(tmpdir, "vhelper.so")
    with open(c_path, "w") as f:
        f.write(C_HELPER_SRC)
    subprocess.run(["gcc", "-O3", "-shared", "-fPIC", c_path, "-o", so_path], check=True)
    lib = ctypes.CDLL(so_path)
    lib.verify_cert_tensor.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint8)
    ]
    lib.verify_cert_tensor.restype = ctypes.c_int
    lib.verify_qasm_symbolic.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int)
    ]
    lib.verify_qasm_symbolic.restype = ctypes.c_int
    return lib

def parse_cert(path: str):
    with open(path, "r") as f:
        header = f.readline().strip().split()
        if len(header) != 2:
            raise ValueError("Invalid header")
        r, m = int(header[0]), int(header[1])
        lines = [line.strip() for line in f if line.strip()]
    if len(lines) != r:
        raise ValueError(f"Expected {r} rows, got {len(lines)}")
    for idx, ln in enumerate(lines):
        if len(ln) != m or set(ln) - {"0", "1"}:
            raise ValueError(f"Malformed row {idx}")
    return r, m, lines

def verify_gf_cert(lib, path: str, n: int, poly: int, sota_t: int, rng_checks: int = 200):
    if not is_irreducible_gf2(poly, n):
        raise AssertionError(f"Polynomial 0x{poly:x} is NOT irreducible over GF(2)^{n}")
    r, m, lines = parse_cert(path)
    if m != 3 * n:
        raise AssertionError(f"Expected m={3*n}, got {m}")
    if r >= sota_t or r <= 0:
        raise AssertionError(f"T-count {r} does not strictly beat SOTA {sota_t}")

    T_bytes = build_mult_tensor(n, poly)
    nw = (r + 63) // 64
    rows = np.zeros((m, nw), dtype=np.uint64)
    for t, ln in enumerate(lines):
        w = t >> 6
        bit = np.uint64(1 << (t & 63))
        for v, ch in enumerate(ln):
            if ch == "1":
                rows[v, w] |= bit
    T_arr = np.frombuffer(T_bytes, dtype=np.uint8)
    rc = lib.verify_cert_tensor(
        n, r, nw,
        rows.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        T_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
    )
    if rc != 0:
        raise AssertionError(f"Cert tensor check failed with code {rc}")

    rng = random.Random(20261207 + n)
    row_ints = [int(ln[::-1], 2) for ln in lines]
    col_ints = [int("".join(ln[v] for ln in lines), 2) for v in range(m)]
    L_fix = [(-ci.bit_count()) & 7 for ci in col_ints]
    cz_pairs = [(u, v) for u in range(m) for v in range(u + 1, m) if ((col_ints[u] & col_ints[v]).bit_count() & 3) == 2]
    for _ in range(rng_checks):
        a = rng.getrandbits(n)
        b = rng.getrandbits(n)
        c = rng.getrandbits(n)
        u = a | (b << n) | (c << (2 * n))
        ab = gf2_mul_mod(a, b, poly)
        expect = 4 * ((ab & c).bit_count() & 1)
        t_sum = sum((ri & u).bit_count() & 1 for ri in row_ints)
        l_sum = sum(L_fix[v] for v in range(m) if (u >> v) & 1)
        q_sum = 4 * sum(1 for p, q in cz_pairs if ((u >> p) & 1) and ((u >> q) & 1))
        got = (t_sum + l_sum + q_sum) & 7
        if got != expect:
            raise AssertionError(f"Random Z8 phase check failed: got {got}, expected {expect}")
    return r

OP_MAP = {"h": 0, "cx": 1, "t": 2, "tdg": 3, "s": 4, "sdg": 5, "z": 6, "cz": 7}

def read_qasm_text(path: str) -> str:
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return f.read()
    with open(path, "r", encoding="utf-8") as f:
        return f.read()

def verify_gf_qasm(lib, path: str, n: int, poly: int, expected_t: int):
    txt = read_qasm_text(path)
    ops, a1, a2 = [], [], []
    n_q = None
    for raw in txt.splitlines():
        ln = raw.strip()
        if not ln or ln.startswith("//") or ln.startswith("OPENQASM") or ln.startswith("include"):
            continue
        if ln.startswith("qreg"):
            n_q = int(ln.split("[")[1].split("]")[0])
            continue
        if ln.endswith(";"):
            ln = ln[:-1]
        parts = ln.replace(",", " ").split()
        g = parts[0]
        if g not in OP_MAP:
            raise AssertionError(f"Forbidden/non-Clifford+T gate in GF QASM: {g}")
        qs = [int(p.split("[")[1].split("]")[0]) for p in parts[1:]]
        ops.append(OP_MAP[g])
        a1.append(qs[0])
        a2.append(qs[1] if len(qs) > 1 else -1)
    if n_q != 3 * n:
        raise AssertionError(f"Expected qreg q[{3*n}], got {n_q}")
    T_bytes = build_mult_tensor(n, poly)
    ops_arr = np.array(ops, dtype=np.int32)
    a1_arr = np.array(a1, dtype=np.int32)
    a2_arr = np.array(a2, dtype=np.int32)
    T_arr = np.frombuffer(T_bytes, dtype=np.uint8)
    out_t = ctypes.c_int(0)
    rc = lib.verify_qasm_symbolic(
        n, len(ops),
        ops_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        a1_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        a2_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        T_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        ctypes.byref(out_t)
    )
    if rc != 0:
        raise AssertionError(f"QASM symbolic check failed with code {rc}")
    if out_t.value != expected_t:
        raise AssertionError(f"QASM T-count {out_t.value} != expected {expected_t}")
    return len(ops), out_t.value

def pow_gf2(base: int, exp: int, poly: int) -> int:
    res = 1
    while exp:
        if exp & 1:
            res = gf2_mul_mod(res, base, poly)
        base = gf2_mul_mod(base, base, poly)
        exp >>= 1
    return res

def fips197_sbox_table():
    table = []
    for x in range(256):
        inv = 0 if x == 0 else pow_gf2(x, 254, 0x11B)
        y = 0x63
        for i in range(8):
            bit = ((inv >> i) ^ (inv >> ((i + 4) % 8)) ^ (inv >> ((i + 5) % 8)) ^ (inv >> ((i + 6) % 8)) ^ (inv >> ((i + 7) % 8))) & 1
            y ^= bit << i
        table.append(y)
    return table

ALLOWED_AES_GATES = {"h", "cx", "cz", "s", "sdg", "z", "x", "t", "tdg"}

def verify_aes_sbox_qasm(path: str, sota_t: int):
    txt = read_qasm_text(path)
    n_q = None
    gates = []
    for raw in txt.splitlines():
        ln = raw.strip()
        if not ln or ln.startswith("//") or ln.startswith("OPENQASM") or ln.startswith("include"):
            continue
        if ln.startswith("qreg"):
            n_q = int(ln.split("[")[1].split("]")[0])
            continue
        if ln.endswith(";"):
            ln = ln[:-1]
        parts = ln.replace(",", " ").split()
        g = parts[0]
        if g not in ALLOWED_AES_GATES:
            raise AssertionError(f"Forbidden/non-unitary gate '{g}' in AES S-box QASM")
        qs = tuple(int(p.split("[")[1].split("]")[0]) for p in parts[1:])
        gates.append((g,) + qs)
    if n_q is None or n_q < 16:
        raise AssertionError(f"Invalid qubit count {n_q}")
    t_cnt = sum(1 for g in gates if g[0] in ("t", "tdg"))
    if t_cnt >= sota_t or t_cnt <= 0:
        raise AssertionError(f"AES S-box T-count {t_cnt} does not beat SOTA {sota_t}")

    INV_SQRT2 = 1.0 / (2.0 ** 0.5)
    PHASES = {
        "t": cmath.exp(1j * cmath.pi / 4.0),
        "tdg": cmath.exp(-1j * cmath.pi / 4.0),
        "s": 1j,
        "sdg": -1j,
    }
    sbox = fips197_sbox_table()

    for x in range(256):
        sv = {x: 1.0 + 0j}
        for gate in gates:
            op = gate[0]
            if op == "x":
                m = 1 << gate[1]
                sv = {st ^ m: amp for st, amp in sv.items()}
            elif op == "cx":
                mc, mt = 1 << gate[1], 1 << gate[2]
                sv = {(st ^ mt) if (st & mc) else st: amp for st, amp in sv.items()}
            elif op == "z":
                m = 1 << gate[1]
                for st in sv:
                    if st & m:
                        sv[st] = -sv[st]
            elif op == "cz":
                m12 = (1 << gate[1]) | (1 << gate[2])
                for st in sv:
                    if (st & m12) == m12:
                        sv[st] = -sv[st]
            elif op in PHASES:
                m = 1 << gate[1]
                ph = PHASES[op]
                for st in sv:
                    if st & m:
                        sv[st] *= ph
            elif op == "h":
                m = 1 << gate[1]
                nsv = {}
                for st, amp in sv.items():
                    s0 = st & ~m
                    s1 = st | m
                    sgn = -1.0 if (st & m) else 1.0
                    nsv[s0] = nsv.get(s0, 0j) + amp * INV_SQRT2
                    nsv[s1] = nsv.get(s1, 0j) + sgn * amp * INV_SQRT2
                sv = {k: v for k, v in nsv.items() if abs(v) > 1e-10}
        if len(sv) != 1:
            raise AssertionError(f"AES S-box input {x}: non-deterministic superposition size {len(sv)}")
        out_st, out_amp = next(iter(sv.items()))
        if abs(out_amp - 1.0) > 1e-7:
            raise AssertionError(f"AES S-box input {x}: phase error amp={out_amp}")
        in_out = out_st & 0xFF
        s_out = (out_st >> 8) & 0xFF
        anc = out_st >> 16
        if in_out != x or s_out != sbox[x] or anc != 0:
            raise AssertionError(f"AES S-box mismatch on x={x}: got in={in_out}, s={s_out} (want {sbox[x]}), anc={anc}")

    # Also verify non-zero y-register XOR behavior |x, y, 0^anc> -> |x, y^S(x), 0^anc>
    for y_mask in (0xA5, 0xFF):
        for x in (0, 1, 83, 255):
            sv = {x | (y_mask << 8): 1.0 + 0j}
            for gate in gates:
                op = gate[0]
                if op == "x":
                    m = 1 << gate[1]
                    sv = {st ^ m: amp for st, amp in sv.items()}
                elif op == "cx":
                    mc, mt = 1 << gate[1], 1 << gate[2]
                    sv = {(st ^ mt) if (st & mc) else st: amp for st, amp in sv.items()}
                elif op == "z":
                    m = 1 << gate[1]
                    for st in sv:
                        if st & m:
                            sv[st] = -sv[st]
                elif op == "cz":
                    m12 = (1 << gate[1]) | (1 << gate[2])
                    for st in sv:
                        if (st & m12) == m12:
                            sv[st] = -sv[st]
                elif op in PHASES:
                    m = 1 << gate[1]
                    ph = PHASES[op]
                    for st in sv:
                        if st & m:
                            sv[st] *= ph
                elif op == "h":
                    m = 1 << gate[1]
                    nsv = {}
                    for st, amp in sv.items():
                        s0 = st & ~m
                        s1 = st | m
                        sgn = -1.0 if (st & m) else 1.0
                        nsv[s0] = nsv.get(s0, 0j) + amp * INV_SQRT2
                        nsv[s1] = nsv.get(s1, 0j) + sgn * amp * INV_SQRT2
                    sv = {k: v for k, v in nsv.items() if abs(v) > 1e-10}
            out_st, out_amp = next(iter(sv.items()))
            want_st = x | ((y_mask ^ sbox[x]) << 8)
            if len(sv) != 1 or out_st != want_st or abs(out_amp - 1.0) > 1e-7:
                raise AssertionError(f"AES S-box multi-y mismatch (x={x}, y={y_mask:#x})")
    return n_q, t_cnt, len(gates)

def run_negative_controls(lib, tmpdir: str):
    controls = []

    def expect_reject(name, fn):
        try:
            fn()
        except Exception as e:
            print(f"[NEG PASS] {name} -> REJECTED ({e})")
            controls.append((name, True, str(e)))
            return
        raise AssertionError(f"NEGATIVE CONTROL FAILED (accepted invalid input!): {name}")

    gf128_cert = os.path.join(WINS_DIR, "WIN_gf2_128.txt")
    gf163_cert = os.path.join(WINS_DIR, "WIN_gf2_163.txt")
    gf128_qasm = os.path.join(WINS_DIR, "circuits", "WIN_gf2_128.qasm.gz")
    if not os.path.exists(gf128_qasm):
        gf128_qasm = os.path.join(WINS_DIR, "circuits", "WIN_gf2_128.qasm")
    aes_qasm = os.path.join(WINS_DIR, "circuits", "aes_sbox_30q_T187_opt.qasm")

    p128 = (1 << 128) | (1 << 7) | (1 << 2) | 2 | 1
    p163 = (1 << 163) | (1 << 7) | (1 << 6) | (1 << 3) | 1

    r, m, lines = parse_cert(gf128_cert)
    nc1 = os.path.join(tmpdir, "nc1_bitflip.txt")
    bad = list(lines)
    bad[0] = ("1" if bad[0][0] == "0" else "0") + bad[0][1:]
    with open(nc1, "w") as f:
        f.write(f"{r} {m}\n" + "\n".join(bad) + "\n")
    expect_reject("NC1: GF(2^128) single bit-flip", lambda: verify_gf_cert(lib, nc1, 128, p128, 11545, rng_checks=20))

    nc2 = os.path.join(tmpdir, "nc2_drop.txt")
    with open(nc2, "w") as f:
        f.write(f"{r-1} {m}\n" + "\n".join(lines[1:]) + "\n")
    expect_reject("NC2: GF(2^128) dropped row", lambda: verify_gf_cert(lib, nc2, 128, p128, 11545, rng_checks=20))

    r163, m163, lines163 = parse_cert(gf163_cert)
    nc3 = os.path.join(tmpdir, "nc3_dup.txt")
    with open(nc3, "w") as f:
        f.write(f"{r163+1} {m163}\n" + "\n".join(lines163 + [lines163[0]]) + "\n")
    expect_reject("NC3: GF(2^163) duplicate row", lambda: verify_gf_cert(lib, nc3, 163, p163, 14420, rng_checks=20))

    expect_reject("NC4: GF(2^163) reducible poly x^163+1", lambda: verify_gf_cert(lib, gf163_cert, 163, (1 << 163) | 1, 14420, rng_checks=20))

    nc5 = os.path.join(tmpdir, "nc5_swapbc.txt")
    swapped = [ln[:128] + ln[256:384] + ln[128:256] for ln in lines]
    with open(nc5, "w") as f:
        f.write(f"{r} {m}\n" + "\n".join(swapped) + "\n")
    expect_reject("NC5: GF(2^128) swapped b<->c blocks", lambda: verify_gf_cert(lib, nc5, 128, p128, 11545, rng_checks=20))

    expect_reject("NC6: GF(2^128) sub-SOTA tie rejected", lambda: verify_gf_cert(lib, gf128_cert, 128, p128, r, rng_checks=10))

    nc7 = os.path.join(tmpdir, "nc7_gf128_tamper.qasm")
    qtxt = read_qasm_text(gf128_qasm).replace("\nt q[", "\ns q[", 1)
    with open(nc7, "w") as f:
        f.write(qtxt)
    expect_reject("NC7: GF(2^128) QASM gate t->s tamper", lambda: verify_gf_qasm(lib, nc7, 128, p128, r))

    nc8 = os.path.join(tmpdir, "nc8_aes_tamper.qasm")
    atxt = read_qasm_text(aes_qasm).replace("\nt q[", "\ntdg q[", 1)
    with open(nc8, "w") as f:
        f.write(atxt)
    expect_reject("NC8: AES S-box QASM gate t->tdg tamper", lambda: verify_aes_sbox_qasm(nc8, 256))

    nc9 = os.path.join(tmpdir, "nc9_aes_meas.qasm")
    with open(nc9, "w") as f:
        f.write(read_qasm_text(aes_qasm) + "measure q[0] -> c[0];\n")
    expect_reject("NC9: AES S-box non-unitary measure rejected", lambda: verify_aes_sbox_qasm(nc9, 256))

    return controls

def verify_sha256sums():
    sum_path = os.path.join(WINS_DIR, "SHA256SUMS")
    if not os.path.exists(sum_path):
        raise AssertionError("SHA256SUMS not found")
    checked = 0
    with open(sum_path, "r", encoding="utf-8") as f:
        for raw in f:
            ln = raw.strip()
            if not ln:
                continue
            digest, rel = ln.split(None, 1)
            target = os.path.join(WINS_DIR, rel)
            if not os.path.exists(target):
                raise AssertionError(f"Missing file listed in SHA256SUMS: {rel}")
            h = hashlib.sha256()
            with open(target, "rb") as tf:
                for chunk in iter(lambda: tf.read(1 << 16), b""):
                    h.update(chunk)
            if h.hexdigest() != digest:
                raise AssertionError(f"SHA256 mismatch for {rel}: got {h.hexdigest()}, expected {digest}")
            checked += 1
    if checked < 6:
        raise AssertionError(f"Too few files in SHA256SUMS: {checked}")
    return checked

def main():
    t0 = time.time()
    p128 = (1 << 128) | (1 << 7) | (1 << 2) | 2 | 1
    p163 = (1 << 163) | (1 << 7) | (1 << 6) | (1 << 3) | 1

    with tempfile.TemporaryDirectory() as tmpdir:
        lib = compile_c_helper(tmpdir)

        print("=== POSITIVE VERIFICATIONS ===")
        n_sha = verify_sha256sums()
        print(f"[PASS] SHA256SUMS: verified {n_sha} packaged files")
        r128 = verify_gf_cert(lib, os.path.join(WINS_DIR, "WIN_gf2_128.txt"), 128, p128, 11545)
        print(f"[PASS] WIN_gf2_128.txt: n=128 poly=0x{p128:x} (irreducible) T={r128} < SOTA(11545 / 4704)")

        q128 = os.path.join(WINS_DIR, "circuits", "WIN_gf2_128.qasm.gz")
        if not os.path.exists(q128):
            q128 = os.path.join(WINS_DIR, "circuits", "WIN_gf2_128.qasm")
        g128, qt128 = verify_gf_qasm(lib, q128, 128, p128, r128)
        print(f"[PASS] {os.path.basename(q128)}: 384 qubits, gates={g128}, T={qt128}, exact symbolic Z8 match")

        r163 = verify_gf_cert(lib, os.path.join(WINS_DIR, "WIN_gf2_163.txt"), 163, p163, 14420)
        print(f"[PASS] WIN_gf2_163.txt: n=163 poly=0x{p163:x} (irreducible) T={r163} < SOTA(14420)")

        q163 = os.path.join(WINS_DIR, "circuits", "WIN_gf2_163.qasm.gz")
        if not os.path.exists(q163):
            q163 = os.path.join(WINS_DIR, "circuits", "WIN_gf2_163.qasm")
        g163, qt163 = verify_gf_qasm(lib, q163, 163, p163, r163)
        print(f"[PASS] {os.path.basename(q163)}: 489 qubits, gates={g163}, T={qt163}, exact symbolic Z8 match")

        for fname in ("aes_sbox_30q_T187_opt.qasm", "aes_sbox_25q_T193_opt.qasm"):
            ap = os.path.join(WINS_DIR, "circuits", fname)
            nq, ta, ga = verify_aes_sbox_qasm(ap, 256)
            print(f"[PASS] {fname}: {nq} qubits, gates={ga}, T={ta} < SOTA(256 / 364), 256/256 exact FIPS-197 match")

        print("\n=== PLANTED NEGATIVE CONTROLS ===")
        ctrls = run_negative_controls(lib, tmpdir)
        print(f"\nALL POSITIVE CHECKS AND {len(ctrls)}/{len(ctrls)} NEGATIVE CONTROLS PASSED in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
