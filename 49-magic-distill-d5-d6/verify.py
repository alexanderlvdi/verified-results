#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for generalized triorthogonal MSD codes & OpenQASM 2.0 circuits."""
import ctypes
import hashlib
import json
import os
import random
import subprocess
import tempfile
import time
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical195

ROOT = os.path.dirname(os.path.abspath(__file__))

C_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct { uint64_t g0; uint32_t g1; uint16_t i, j; } PEntry;

static int cmp_pentry(const void *a, const void *b) {
    uint64_t x = ((const PEntry *)a)->g0;
    uint64_t y = ((const PEntry *)b)->g0;
    return (x > y) - (x < y);
}

// Exact combinatorial proof that no v != 0 with G0*v=0, G1*v!=0 has weight <= 4 (or <= 5).
int exact_mitm_dz_ge(int n, int k, int r, const uint64_t *col_g0, const uint32_t *col_g1, int d_target) {
    if (d_target <= 1) return 0;
    for (int i = 0; i < n; ++i) if (col_g0[i] == 0) return -1;
    if (d_target <= 2) return 0;
    size_t np = (size_t)n * (n - 1) / 2;
    PEntry *pairs = (PEntry *)malloc(np * sizeof(PEntry));
    if (!pairs) return -99;
    size_t pi = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (col_g0[i] == col_g0[j]) { free(pairs); return -2; }
            pairs[pi++] = (PEntry){col_g0[i] ^ col_g0[j], col_g1[i] ^ col_g1[j], (uint16_t)i, (uint16_t)j};
        }
    }
    if (d_target <= 3) { free(pairs); return 0; }
    qsort(pairs, np, sizeof(PEntry), cmp_pentry);
    // weight 3
    for (int l = 0; l < n; ++l) {
        PEntry key = {col_g0[l], 0, 0, 0};
        PEntry *hit = (PEntry *)bsearch(&key, pairs, np, sizeof(PEntry), cmp_pentry);
        if (hit) {
            while (hit > pairs && (hit - 1)->g0 == col_g0[l]) --hit;
            while (hit < pairs + np && hit->g0 == col_g0[l]) {
                if (hit->j < l && (hit->g1 ^ col_g1[l]) != 0) { free(pairs); return -3; }
                ++hit;
            }
        }
    }
    if (d_target <= 4) { free(pairs); return 0; }
    // weight 4
    for (size_t s = 0; s < np;) {
        size_t e = s + 1;
        while (e < np && pairs[e].g0 == pairs[s].g0) ++e;
        for (size_t p = s; p < e; ++p) {
            for (size_t q = p + 1; q < e; ++q) {
                int i1 = pairs[p].i, j1 = pairs[p].j, i2 = pairs[q].i, j2 = pairs[q].j;
                if (i1 != i2 && i1 != j2 && j1 != i2 && j1 != j2) {
                    if ((pairs[p].g1 ^ pairs[q].g1) != 0) { free(pairs); return -4; }
                }
            }
        }
        s = e;
    }
    if (d_target <= 5) { free(pairs); return 0; }
    // weight 5 via hash table on pairs
    const uint32_t HT_SZ = 1u << 17;
    uint32_t *head = (uint32_t *)malloc(HT_SZ * sizeof(uint32_t));
    uint32_t *nxt = (uint32_t *)malloc(np * sizeof(uint32_t));
    if (!head || !nxt) { free(pairs); free(head); free(nxt); return -99; }
    memset(head, 0xff, HT_SZ * sizeof(uint32_t));
    auto h64 = [](uint64_t x) -> uint32_t {
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27;
        return (uint32_t)(x & ((1u << 17) - 1));
    };
    for (uint32_t idx = 0; idx < (uint32_t)np; ++idx) {
        uint32_t b = h64(pairs[idx].g0);
        nxt[idx] = head[b];
        head[b] = idx;
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            uint64_t x2 = col_g0[i] ^ col_g0[j];
            uint32_t g12 = col_g1[i] ^ col_g1[j];
            for (int l = j + 1; l < n; ++l) {
                uint64_t x3 = x2 ^ col_g0[l];
                uint32_t g123 = g12 ^ col_g1[l];
                uint32_t b = h64(x3);
                for (uint32_t idx = head[b]; idx != 0xffffffffu; idx = nxt[idx]) {
                    const PEntry *pr = &pairs[idx];
                    if (pr->g0 == x3 && pr->i != i && pr->i != j && pr->i != l && pr->j != i && pr->j != j && pr->j != l) {
                        if ((g123 ^ pr->g1) != 0) { free(pairs); free(head); free(nxt); return -5; }
                    }
                }
            }
        }
    }
    free(pairs); free(head); free(nxt);
    return 0;
}

// Exhaustive Z8 evaluation across ALL 2^N basis states (for N <= 20)
int verify_z8_exhaustive(int N, int k, int n, const uint64_t *t_masks, const int8_t *t_sgn,
                         const int32_t *lin_z8, const uint64_t *cz_adj) {
    uint64_t total = 1ULL << N;
    for (uint64_t x = 0; x < total; ++x) {
        int32_t z8 = 0;
        for (int q = 0; q < N; ++q) {
            if ((x >> q) & 1ULL) {
                z8 = (z8 + lin_z8[q]) & 7;
                if (cz_adj[q] & x) {
                    int cnt = __builtin_popcountll(cz_adj[q] & x);
                    z8 = (z8 + 4 * cnt) & 7;
                }
            }
        }
        for (int t = 0; t < n; ++t) {
            if (__builtin_parityll(x & t_masks[t])) {
                z8 = (z8 + t_sgn[t]) & 7;
            }
        }
        int32_t exp_z8 = __builtin_popcountll(x & ((1ULL << k) - 1ULL)) & 7;
        if (z8 != exp_z8) return 1 + (int)x;
    }
    return 0;
}
"""

def gf2_rank(rows_str):
    if not rows_str:
        return 0
    A = [int(s[::-1], 2) for s in rows_str]
    rk = 0
    for row in A:
        v = row
        while v:
            lsb = v & -v
            # pivot check
            break
    # Standard Gaussian elimination over Python ints
    basis = {}
    for row in A:
        v = row
        while v:
            p = v.bit_length() - 1
            if p in basis:
                v ^= basis[p]
            else:
                basis[p] = v
                rk += 1
                break
    return rk

def verify_triorth_algebra(cert):
    n, k, r, N, d_z = cert["n"], cert["k"], cert["r"], cert["N"], cert["d_Z"]
    assert N == k + r
    G1, G0 = cert["G1"], cert["G0"]
    assert len(G1) == k and len(G0) == r
    for row in G1 + G0:
        assert len(row) == n and set(row) <= {"0", "1"}
    assert gf2_rank(G0) == r, "G0 not full row rank"
    assert gf2_rank(G1 + G0) == k + r, "[G1; G0] not full row rank"

    rows_int = [int(s[::-1], 2) for s in (G1 + G0)]
    for a in range(k, N):
        assert rows_int[a].bit_count() % 2 == 0, f"stabilizer {a-k} odd weight"
        for b in range(N):
            assert (rows_int[a] & rows_int[b]).bit_count() % 2 == 0, f"odd pair ({a},{b})"
            for c in range(b, N):
                assert (rows_int[a] & rows_int[b] & rows_int[c]).bit_count() % 2 == 0, f"odd triple ({a},{b},{c})"
    # Verify pure T^{\otimes k} output gate
    for i in range(k):
        assert rows_int[i].bit_count() % 2 == 1, f"logical {i} even weight"
        for j in range(i + 1, k):
            assert (rows_int[i] & rows_int[j]).bit_count() % 2 == 0, f"logical pair ({i},{j}) CS term"
            for l in range(j + 1, k):
                assert (rows_int[i] & rows_int[j] & rows_int[l]).bit_count() % 2 == 0, f"logical triple ({i},{j},{l}) CCZ term"

def verify_distance_sat_and_mitm(lib, cert):
    n, k, r, d_z = cert["n"], cert["k"], cert["r"], cert["d_Z"]
    G1, G0 = cert["G1"], cert["G0"]
    # 1. C MITM proof
    col_g0 = (ctypes.c_uint64 * n)()
    col_g1 = (ctypes.c_uint32 * n)()
    for c in range(n):
        g0v = 0
        for b in range(r):
            if G0[b][c] == "1":
                g0v |= (1 << b)
        g1v = 0
        for b in range(k):
            if G1[b][c] == "1":
                g1v |= (1 << b)
        col_g0[c] = g0v
        col_g1[c] = g1v
    rc = lib.exact_mitm_dz_ge(n, k, r, col_g0, col_g1, d_z)
    assert rc == 0, f"MITM distance proof failed rc={rc} (found logical weight < {d_z})"

    # 2. Independent Cadical195 SAT UNSAT proof for 1 <= wt(v) <= d_z - 1
    s = Cadical195()
    v = [i + 1 for i in range(n)]
    nxt = n + 1
    def add_xor(idxs, rhs):
        nonlocal nxt
        if not idxs:
            if rhs: s.add_clause([])
            return None
        cur = v[idxs[0]]
        for idx in idxs[1:]:
            nv = nxt; nxt += 1
            b = v[idx]
            s.add_clause([-cur, -b, -nv])
            s.add_clause([cur, b, -nv])
            s.add_clause([cur, -b, nv])
            s.add_clause([-cur, b, nv])
            cur = nv
        if rhs is not None:
            s.add_clause([cur if rhs else -cur])
        return cur
    for row in G0:
        add_xor([j for j in range(n) if row[j] == "1"], 0)
    log_bits = [add_xor([j for j in range(n) if row[j] == "1"], None) for row in G1]
    log_bits = [b for b in log_bits if b is not None]
    assert log_bits, "All zero G1"
    s.add_clause(log_bits)
    s.add_clause(v)
    cnf = CardEnc.atmost(lits=v, bound=d_z - 1, top_id=nxt - 1, encoding=EncType.seqcounter)
    for cl in cnf.clauses:
        s.add_clause(cl)
    sat = s.solve()
    s.delete()
    assert not sat, f"Cadical195 found logical operator of weight <= {d_z - 1}!"

    # 3. Verify explicit min_weight_logical_witness proving d_Z <= d_z (exact equality!)
    wit = cert["min_weight_logical_witness"]
    assert len(wit) == d_z and len(set(wit)) == d_z and all(0 <= idx < n for idx in wit)
    for row in G0:
        assert sum(int(row[idx]) for idx in wit) % 2 == 0, "witness fails G0*v=0"
    assert any(sum(int(row[idx]) for idx in wit) % 2 == 1 for row in G1), "witness fails G1*v!=0"

def verify_qasm_circuit(lib, cert, qtxt):
    n, k, N = cert["n"], cert["k"], cert["N"]
    basis = [1 << i for i in range(N)]
    t_masks, t_sgn = [], []
    lin_z8 = [0] * N
    cz_adj = [0] * N
    counts = {}

    for raw in qtxt.splitlines():
        line = raw.strip()
        if not line or line.startswith("//") or line.startswith("OPENQASM") or line.startswith("include") or line.startswith("qreg"):
            continue
        assert line.endswith(";")
        body = line[:-1].strip()
        op, argstr = body.split(None, 1)
        counts[op] = counts.get(op, 0) + 1
        args = [int(a.strip()[2:-1]) for a in argstr.split(",")]
        if op == "cx":
            c, t = args
            assert c != t and 0 <= c < N and 0 <= t < N
            basis[t] ^= basis[c]
        elif op == "t":
            t_masks.append(basis[args[0]])
            t_sgn.append(1)
        elif op == "tdg":
            t_masks.append(basis[args[0]])
            t_sgn.append(-1)
        elif op in ("s", "z", "sdg"):
            q = args[0]
            assert basis[q] == (1 << q)
            lin_z8[q] = (lin_z8[q] + {"s": 2, "z": 4, "sdg": 6}[op]) % 8
        elif op == "cz":
            q1, q2 = args
            b1, b2 = basis[q1], basis[q2]
            assert (b1 & (b1 - 1)) == 0 and (b2 & (b2 - 1)) == 0 and b1 != b2
            i1, i2 = b1.bit_length() - 1, b2.bit_length() - 1
            cz_adj[i1] ^= (1 << i2)
            cz_adj[i2] ^= (1 << i1)
        else:
            raise AssertionError(f"forbidden gate {op}")

    for i in range(N):
        assert basis[i] == (1 << i), f"CNOT frame not restored at {i}"
    assert len(t_masks) == n, f"T-count {len(t_masks)} != {n}"

    # Verify exact Z8 polynomial match against sum_{i=0}^{k-1} x_i (mod 8)
    if N <= 20:
        tm_arr = (ctypes.c_uint64 * n)(*t_masks)
        ts_arr = (ctypes.c_int8 * n)(*t_sgn)
        lz_arr = (ctypes.c_int32 * N)(*lin_z8)
        ca_arr = (ctypes.c_uint64 * N)(*cz_adj)
        rc = lib.verify_z8_exhaustive(N, k, n, tm_arr, ts_arr, lz_arr, ca_arr)
        assert rc == 0, f"Exhaustive 2^{N} Z8 check failed at x={rc - 1}"
    else:
        # Symbolic S1, S2, S3 mod 8 + 20,000 random states
        pos_r = [0] * N
        neg_r = [0] * N
        for idx, (m, sg) in enumerate(zip(t_masks, t_sgn)):
            dst = pos_r if sg == 1 else neg_r
            for b in range(N):
                if (m >> b) & 1:
                    dst[b] |= (1 << idx)
        for b in range(N):
            target = 1 if b < k else 0
            assert (pos_r[b].bit_count() - neg_r[b].bit_count() + lin_z8[b] - target) % 8 == 0
        for i in range(N):
            for j in range(i + 1, N):
                ip = (pos_r[i] & pos_r[j]).bit_count()
                in_ = (neg_r[i] & neg_r[j]).bit_count()
                cz = 4 if ((cz_adj[i] >> j) & 1) else 0
                assert (2 * ip - 2 * in_ + cz) % 8 == 0
        all_r = [pos_r[b] | neg_r[b] for b in range(N)]
        for a in range(k, N):
            for b in range(N):
                for c in range(b, N):
                    assert (all_r[a] & all_r[b] & all_r[c]).bit_count() % 2 == 0
        for i in range(k):
            for j in range(i + 1, k):
                for l in range(j + 1, k):
                    assert (all_r[i] & all_r[j] & all_r[l]).bit_count() % 2 == 0
        rng = random.Random(20261207)
        for _ in range(20000):
            x = rng.getrandbits(N)
            z8 = 0
            for q in range(N):
                if (x >> q) & 1:
                    z8 = (z8 + lin_z8[q]) & 7
                    z8 = (z8 + 2 * (cz_adj[q] & x).bit_count()) & 7  # symmetric double count * 2 = 4 per pair
            for m, sg in zip(t_masks, t_sgn):
                if (x & m).bit_count() & 1:
                    z8 = (z8 + sg) & 7
            assert z8 == ((x & ((1 << k) - 1)).bit_count() & 7)
    return counts

def main():
    t0 = time.time()
    sums_p = os.path.join(ROOT, "SHA256SUMS")
    if os.path.exists(sums_p):
        lines = [ln.strip() for ln in open(sums_p) if ln.strip()]
        for ln in lines:
            dig, rel = ln.split(None, 1)
            assert hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest() == dig, f"SHA256 mismatch {rel}"
        print(f"[PASS] SHA256SUMS verified ({len(lines)} files)", flush=True)

    with tempfile.TemporaryDirectory() as tmpd:
        c_path = os.path.join(tmpd, "v.cpp")
        so_path = os.path.join(tmpd, "v.so")
        open(c_path, "w").write("extern \"C\" {\n" + C_SRC + "\n}\n")
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", c_path, "-o", so_path], check=True)
        lib = ctypes.CDLL(so_path)
        lib.exact_mitm_dz_ge.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint32), ctypes.c_int]
        lib.verify_z8_exhaustive.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int8), ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint64)]

        certs = {}
        qtxts = {}
        for fn in sorted(os.listdir(os.path.join(ROOT, "certs"))):
            if not fn.endswith(".json"): continue
            cert = json.load(open(os.path.join(ROOT, "certs", fn)))
            name = cert["name"]
            verify_triorth_algebra(cert)
            verify_distance_sat_and_mitm(lib, cert)
            qtxt = open(os.path.join(ROOT, "circuits", f"{name}.qasm")).read()
            counts = verify_qasm_circuit(lib, cert, qtxt)
            certs[name] = cert
            qtxts[name] = qtxt
            print(f"[PASS] {name}: [[{cert['n']}, {cert['k']}, {cert['d_Z']}]] N={cert['N']} (CX={counts.get('cx',0)}, CZ={counts.get('cz',0)}, S/Z={counts.get('s',0)+counts.get('sdg',0)+counts.get('z',0)}), MITM+Cadical195+QASM OK", flush=True)

        # 7 Planted Negative Controls on triorth_66_2_5
        c66 = certs["triorth_66_2_5"]
        q66 = qtxts["triorth_66_2_5"]

        def expect_fail(label, fn):
            try:
                fn()
            except Exception as e:
                print(f"[NEG PASS] {label} -> REJECTED ({type(e).__name__}: {e})", flush=True)
                return
            raise AssertionError(f"NEGATIVE CONTROL PASSED UNEXPECTEDLY: {label}")

        def mut_bit(rows, r, c):
            out = list(rows)
            s = out[r]
            out[r] = s[:c] + ("0" if s[c] == "1" else "1") + s[c+1:]
            return out

        expect_fail("NC1_flip_stabilizer_bit", lambda: verify_triorth_algebra({**c66, "G0": mut_bit(c66["G0"], 0, 0)}))
        expect_fail("NC2_drop_stabilizer_row_cuts_dZ", lambda: verify_distance_sat_and_mitm(lib, {**c66, "r": c66["r"] - 1, "N": c66["N"] - 1, "G0": c66["G0"][:-1]}))
        expect_fail("NC3_flip_logical_bit", lambda: verify_triorth_algebra({**c66, "G1": mut_bit(c66["G1"], 0, 5)}))
        expect_fail("NC4_duplicate_G0_col", lambda: verify_distance_sat_and_mitm(lib, {**c66, "G0": [row[:-1] + row[0] for row in c66["G0"]]}))
        expect_fail("NC5_puncture_col_breaks_triorth", lambda: verify_triorth_algebra({**c66, "n": c66["n"] - 1, "G1": [row[:-1] for row in c66["G1"]], "G0": [row[:-1] for row in c66["G0"]]}))
        expect_fail("NC6_claim_fake_higher_d6", lambda: verify_distance_sat_and_mitm(lib, {**c66, "d_Z": 6}))
        expect_fail("NC7_qasm_tamper_t_tdg", lambda: verify_qasm_circuit(lib, c66, q66.replace("\nt ", "\ntdg ", 1)))

    print(f"ALL_VERIFICATIONS_PASSED in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
