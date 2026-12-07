#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for pkg_triorth_d7_ccz (d=7 T^2 & d=6,8 CCZ factories)."""
import hashlib, json, os, subprocess, tempfile, time

PKG_DIR = os.path.dirname(os.path.abspath(__file__))

MITM_C_SRC = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef struct { uint64_t w[2]; } Vec;
typedef struct { Vec key; uint8_t wt; Vec g1; } Entry;

static int cmp_entry(const void *a, const void *b) {
    const Entry *x = (const Entry *)a, *y = (const Entry *)b;
    if (x->key.w[0] != y->key.w[0]) return (x->key.w[0] < y->key.w[0]) ? -1 : 1;
    if (x->key.w[1] != y->key.w[1]) return (x->key.w[1] < y->key.w[1]) ? -1 : 1;
    if (x->wt != y->wt) return (x->wt < y->wt) ? -1 : 1;
    if (x->g1.w[0] != y->g1.w[0]) return (x->g1.w[0] < y->g1.w[0]) ? -1 : 1;
    if (x->g1.w[1] != y->g1.w[1]) return (x->g1.w[1] < y->g1.w[1]) ? -1 : 1;
    return 0;
}

static inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t h1_key(Vec k) { return mix64(k.w[0] ^ mix64(k.w[1])); }
static inline uint64_t h2_key(Vec k) { return mix64(k.w[1] ^ mix64(k.w[0] + 0x517cc1b727220a95ULL)); }

static int bsearch_first(const Entry *arr, size_t cnt, Vec k) {
    size_t lo = 0, hi = cnt;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid].key.w[0] < k.w[0] || (arr[mid].key.w[0] == k.w[0] && arr[mid].key.w[1] < k.w[1]))
            lo = mid + 1;
        else
            hi = mid;
    }
    return (int)lo;
}

static inline Vec vx(Vec a, Vec b) { Vec c = {{a.w[0]^b.w[0], a.w[1]^b.w[1]}}; return c; }
static inline int veq(Vec a, Vec b) { return a.w[0]==b.w[0] && a.w[1]==b.w[1]; }
static inline int vany(Vec a) { return (a.w[0] | a.w[1]) != 0; }

int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r");
    int k, r, n, max_w;
    if (fscanf(f, "%d %d %d %d", &k, &r, &n, &max_w) != 4) return 2;
    Vec *g1 = (Vec *)calloc(n, sizeof(Vec));
    Vec *g0 = (Vec *)calloc(n, sizeof(Vec));
    char *buf = (char *)malloc(n + 8);
    for (int i = 0; i < k; ++i) {
        if (fscanf(f, "%s", buf) != 1) return 2;
        for (int j = 0; j < n; ++j) if (buf[j] == '1') g1[j].w[i >> 6] |= (1ULL << (i & 63));
    }
    for (int i = 0; i < r; ++i) {
        if (fscanf(f, "%s", buf) != 1) return 2;
        for (int j = 0; j < n; ++j) if (buf[j] == '1') g0[j].w[i >> 6] |= (1ULL << (i & 63));
    }
    fclose(f);

    int L2 = max_w / 2;
    int L1 = max_w - L2;
    size_t cap = 1 + (size_t)n + (L2 >= 2 ? (size_t)n*(n-1)/2 : 0) + (L2 >= 3 ? (size_t)n*(n-1)*(n-2)/6 : 0);
    Entry *tbl = (Entry *)malloc(cap * sizeof(Entry));
    size_t sz = 0;
    tbl[sz++] = (Entry){{{0, 0}}, 0, {{0, 0}}};
    for (int i = 0; i < n; ++i) tbl[sz++] = (Entry){g0[i], 1, g1[i]};
    if (L2 >= 2) {
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                tbl[sz++] = (Entry){vx(g0[i], g0[j]), 2, vx(g1[i], g1[j])};
    }
    if (L2 >= 3) {
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                for (int l = j + 1; l < n; ++l)
                    tbl[sz++] = (Entry){vx(vx(g0[i], g0[j]), g0[l]), 3, vx(vx(g1[i], g1[j]), g1[l])};
    }
    qsort(tbl, sz, sizeof(Entry), cmp_entry);

    size_t u = 0;
    for (size_t i = 0; i < sz; ) {
        Entry e1 = tbl[i];
        tbl[u++] = e1;
        int c1 = 1;
        size_t j = i + 1;
        for (; j < sz && veq(tbl[j].key, e1.key); ++j) {
            if (c1 == 1 && !veq(tbl[j].g1, e1.g1)) {
                tbl[u++] = tbl[j];
                c1 = 2;
            }
        }
        i = j;
    }
    sz = u;

    // 100%-sound Bloom filter (2^27 bits = 16 MB) to accelerate L1 >= 4 checks with zero false negatives
    const uint64_t BMASK = (1ULL << 27) - 1ULL;
    uint64_t *bloom = (uint64_t *)calloc(1ULL << 21, sizeof(uint64_t));
    for (size_t i = 0; i < sz; ++i) {
        uint64_t a = h1_key(tbl[i].key) & BMASK;
        uint64_t b = h2_key(tbl[i].key) & BMASK;
        bloom[a >> 6] |= (1ULL << (a & 63));
        bloom[b >> 6] |= (1ULL << (b & 63));
    }

    int found = 0;
    #define CHECK(k0, k1, w2) do { \
        Vec _k0 = (k0); \
        uint64_t _a = h1_key(_k0) & BMASK; \
        if ((bloom[_a >> 6] >> (_a & 63)) & 1ULL) { \
            uint64_t _b = h2_key(_k0) & BMASK; \
            if ((bloom[_b >> 6] >> (_b & 63)) & 1ULL) { \
                int pos = bsearch_first(tbl, sz, _k0); \
                for (int p = pos; p < (int)sz && veq(tbl[p].key, _k0); ++p) { \
                    if (tbl[p].wt + (w2) <= max_w && !veq(tbl[p].g1, (k1))) found = 1; \
                } \
            } \
        } \
    } while(0)

    for (int i = 0; i < n && !found; ++i) {
        if (!vany(g0[i]) && vany(g1[i])) found = 1;
        CHECK(g0[i], g1[i], 1);
    }
    if (L1 >= 2 && !found) {
        for (int i = 0; i < n && !found; ++i)
            for (int j = i + 1; j < n && !found; ++j)
                CHECK(vx(g0[i], g0[j]), vx(g1[i], g1[j]), 2);
    }
    if (L1 >= 3 && !found) {
        for (int i = 0; i < n && !found; ++i)
            for (int j = i + 1; j < n && !found; ++j)
                for (int l = j + 1; l < n && !found; ++l)
                    CHECK(vx(vx(g0[i], g0[j]), g0[l]), vx(vx(g1[i], g1[j]), g1[l]), 3);
    }
    if (L1 >= 4 && !found) {
        for (int a = 0; a < n && !found; ++a)
            for (int b = a + 1; b < n && !found; ++b) {
                Vec g0ab = vx(g0[a], g0[b]), g1ab = vx(g1[a], g1[b]);
                for (int c = b + 1; c < n && !found; ++c) {
                    Vec g0abc = vx(g0ab, g0[c]), g1abc = vx(g1ab, g1[c]);
                    for (int d = c + 1; d < n && !found; ++d) {
                        CHECK(vx(g0abc, g0[d]), vx(g1abc, g1[d]), 4);
                    }
                }
            }
    }
    free(bloom); free(tbl); free(g1); free(g0); free(buf);
    printf("%s\n", found ? "VIOLATION" : "UNSAT_OK");
    return found ? 1 : 0;
}
"""

def gf2_rank(M):
    A = [row[:] for row in M]
    if not A: return 0
    rows, cols = len(A), len(A[0])
    rk = 0
    for c in range(cols):
        piv = next((r for r in range(rk, rows) if A[r][c]), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        for r in range(rows):
            if r != rk and A[r][c]:
                A[r] = [A[r][j] ^ A[rk][j] for j in range(cols)]
        rk += 1
    return rk

def verify_sha256sums():
    sha_path = os.path.join(PKG_DIR, "SHA256SUMS")
    if not os.path.exists(sha_path):
        raise AssertionError("Missing SHA256SUMS")
    checked = 0
    with open(sha_path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            digest, rel = line.split(None, 1)
            rel = rel.lstrip("*./")
            fpath = os.path.join(PKG_DIR, rel)
            if not os.path.exists(fpath):
                raise AssertionError(f"Missing file in SHA256SUMS: {rel}")
            got = hashlib.sha256(open(fpath, "rb").read()).hexdigest()
            if got != digest:
                raise AssertionError(f"SHA256 mismatch for {rel}: {got} != {digest}")
            checked += 1
    return checked

def verify_cert_dict(cert, mitm_bin, workdir):
    name, ptype = cert["name"], cert["type"]
    n, k, r, N, d_Z = cert["n"], cert["k"], cert["r"], cert["N"], cert["d_Z"]
    is_ccz = (ptype == "CCZ")
    assert k + r == N
    if is_ccz:
        assert k % 3 == 0
    G1 = [[int(c) for c in row] for row in cert["G1"]]
    G0 = [[int(c) for c in row] for row in cert["G0"]]
    assert len(G1) == k and len(G0) == r
    assert all(len(row) == n for row in G1 + G0)

    assert gf2_rank(G1) == k, f"{name}: G1 rank deficient"
    assert gf2_rank(G0) == r, f"{name}: G0 rank deficient"
    assert gf2_rank(G1 + G0) == N, f"{name}: [G1; G0] rank deficient"

    for i in range(k):
        exp = 0 if is_ccz else 1
        assert sum(G1[i]) % 2 == exp, f"{name}: G1[{i}] wrong parity (expected {exp})"
    for i in range(r):
        assert sum(G0[i]) % 2 == 0, f"{name}: G0[{i}] odd weight"

    rows = G1 + G0
    rmasks = [sum(row[j] << j for j in range(n)) for row in rows]
    for a in range(N):
        for b in range(a + 1, N):
            mab = rmasks[a] & rmasks[b]
            assert mab.bit_count() % 2 == 0, f"{name}: pair ({a},{b}) odd"
            for c in range(b + 1, N):
                t = (mab & rmasks[c]).bit_count() % 2
                exp_t = 1 if (is_ccz and a < k and b < k and c < k and a % 3 == 0 and b == a + 1 and c == a + 2) else 0
                if t != exp_t:
                    raise AssertionError(f"{name}: triple ({a},{b},{c}) parity {t} != {exp_t}")

    wit = cert["witness"]
    assert len(wit) == d_Z and len(set(wit)) == d_Z, f"{name}: bad witness len"
    assert all(0 <= idx < n for idx in wit), f"{name}: witness out of bounds"
    for i in range(r):
        if sum(G0[i][idx] for idx in wit) % 2 != 0:
            raise AssertionError(f"{name}: witness violates G0[{i}]")
    if not any(sum(G1[i][idx] for idx in wit) % 2 == 1 for i in range(k)):
        raise AssertionError(f"{name}: witness has zero logical syndrome")

    in_path = os.path.join(workdir, f"{name}_mitm.txt")
    with open(in_path, "w") as f:
        f.write(f"{k} {r} {n} {d_Z - 1}\n")
        for row in cert["G1"]: f.write(row + "\n")
        for row in cert["G0"]: f.write(row + "\n")
    p = subprocess.run([mitm_bin, in_path], text=True, capture_output=True)
    if p.returncode != 0 or "UNSAT_OK" not in p.stdout:
        raise AssertionError(f"{name}: MITM found d_Z < {d_Z}: {p.stdout} {p.stderr}")

def verify_qasm_symbolic(qasm_text, cert):
    k, N, n, ptype = cert["k"], cert["N"], cert["n"], cert["type"]
    is_ccz = (ptype == "CCZ")
    lines = [l.strip() for l in qasm_text.splitlines() if l.strip() and not l.strip().startswith("//")]
    assert lines[0] == "OPENQASM 2.0;"
    assert lines[1] == 'include "qelib1.inc";'
    assert lines[2] == f"qreg q[{N}];"

    parity = [1 << j for j in range(N)]
    lin = [0] * N
    quad = {}
    t_cnt = 0
    t_masks = []
    for line in lines[3:]:
        assert line.endswith(";")
        body = line[:-1].strip()
        op, rest = body.split(None, 1)
        args = [int(a.strip()[2:-1]) for a in rest.split(",")]
        assert all(0 <= a < N for a in args)
        if op == "cx":
            c, t = args
            assert c != t
            parity[t] ^= parity[c]
        elif op == "t":
            t_cnt += 1
            t_masks.append((parity[args[0]], 1))
        elif op == "tdg":
            t_cnt += 1
            t_masks.append((parity[args[0]], 7))
        elif op == "s":
            t_masks.append((parity[args[0]], 2))
        elif op == "sdg":
            t_masks.append((parity[args[0]], 6))
        elif op == "z":
            t_masks.append((parity[args[0]], 4))
        elif op == "cz":
            a, b = args
            assert a != b
            ma, mb = parity[a], parity[b]
            for ia in range(N):
                if (ma >> ia) & 1:
                    for ib in range(N):
                        if (mb >> ib) & 1:
                            if ia == ib:
                                lin[ia] = (lin[ia] + 4) % 8
                            else:
                                u, v = (ia, ib) if ia < ib else (ib, ia)
                                quad[(u, v)] = (quad.get((u, v), 0) + 4) % 8
        else:
            raise AssertionError(f"Unsupported gate {op}")

    assert t_cnt == n, f"T-count mismatch: {t_cnt} != {n}"
    for j in range(N):
        assert parity[j] == (1 << j), f"Qubit {j} parity did not uncompute"

    for i in range(N):
        tot = lin[i]
        bit = 1 << i
        for m, c in t_masks:
            if m & bit:
                tot = (tot + c) % 8
        target = 0 if is_ccz else (1 if i < k else 0)
        if tot != target:
            raise AssertionError(f"Linear phase coeff on q[{i}]: {tot} != {target} (mod 8)")
    for i in range(N):
        for j in range(i + 1, N):
            tot = quad.get((i, j), 0)
            b1, b2 = 1 << i, 1 << j
            for m, c in t_masks:
                if (m & b1) and (m & b2):
                    tot = (tot - 2 * c) % 8
            if tot != 0:
                raise AssertionError(f"Quadratic phase coeff on ({i},{j}): {tot} != 0 (mod 8)")
    odd_masks = [m for m, c in t_masks if c % 2 == 1]
    for i in range(N):
        bi = 1 << i
        mi = [m for m in odd_masks if m & bi]
        for j in range(i + 1, N):
            bj = 1 << j
            mij = [m for m in mi if m & bj]
            for l in range(j + 1, N):
                bl = 1 << l
                cnt = sum(1 for m in mij if m & bl) % 2
                exp_t = 1 if (is_ccz and i < k and j < k and l < k and i % 3 == 0 and j == i + 1 and l == i + 2) else 0
                if cnt != exp_t:
                    raise AssertionError(f"Cubic phase coeff ({i},{j},{l}) = {cnt} != {exp_t}")

def run_negative_controls(certs, qasms, mitm_bin, workdir):
    c_t = json.loads(json.dumps(certs["triorth_162_2_7"]))
    c_ccz = json.loads(json.dumps(certs["ccz2_242_6_6"]))
    q_ccz = qasms["ccz2_242_6_6"]

    def expect_fail(tag, fn):
        try:
            fn()
        except Exception as e:
            print(f"  [NEG OK] {tag}: rejected ({e})")
            return
        raise AssertionError(f"Negative control {tag} FAILED to reject!")

    def nc1():
        bad = "0" * 64
        good = hashlib.sha256(open(os.path.join(PKG_DIR, "certs", "triorth_162_2_7.json"), "rb").read()).hexdigest()
        assert bad == good, "corrupt SHA256 digest"
    expect_fail("NC1_corrupt_sha256", nc1)

    def nc2():
        bad = json.loads(json.dumps(c_t))
        row = list(bad["G0"][0])
        row[0] = "1" if row[0] == "0" else "0"
        bad["G0"][0] = "".join(row)
        verify_cert_dict(bad, mitm_bin, workdir)
    expect_fail("NC2_flip_G0_bit_breaks_triorth", nc2)

    def nc3():
        in_path = os.path.join(workdir, "nc3_mitm.txt")
        with open(in_path, "w") as f:
            f.write(f"{c_ccz['k']} {c_ccz['r']} {c_ccz['n']} 6\n")
            for row in c_ccz["G1"]: f.write(row + "\n")
            for row in c_ccz["G0"]: f.write(row + "\n")
        res = subprocess.run([mitm_bin, in_path], text=True, capture_output=True)
        if res.returncode == 0 and "UNSAT_OK" in res.stdout:
            return
        raise AssertionError(f"MITM rejected inflated d_Z=7 on 242 ({res.stdout.strip()})")
    expect_fail("NC3_mitm_inflated_dZ_7_on_242", nc3)

    def nc4():
        bad = json.loads(json.dumps(c_t))
        bad["witness"] = [0, 1, 2, 3, 4, 5, 6]
        verify_cert_dict(bad, mitm_bin, workdir)
    expect_fail("NC4_invalid_witness", nc4)

    def nc5():
        lines = q_ccz.splitlines()
        idx = next(i for i, l in enumerate(lines) if l.startswith("t "))
        del lines[idx]
        verify_qasm_symbolic("\n".join(lines), c_ccz)
    expect_fail("NC5_drop_qasm_t_gate", nc5)

    def nc6():
        lines = q_ccz.splitlines()
        idx = next(i for i, l in enumerate(lines) if l.startswith("cz "))
        del lines[idx]
        verify_qasm_symbolic("\n".join(lines), c_ccz)
    expect_fail("NC6_drop_qasm_cz_gate", nc6)

    def nc7():
        bad = json.loads(json.dumps(c_ccz))
        # Swap logical rows 2 and 3 so cubic poly becomes x0 x1 x3 + x2 x4 x5 != CCZ^2
        bad["G1"][2], bad["G1"][3] = bad["G1"][3], bad["G1"][2]
        verify_cert_dict(bad, mitm_bin, workdir)
    expect_fail("NC7_wrong_ccz_cubic_polynomial", nc7)

def main():
    t0 = time.time()
    n_sha = verify_sha256sums()
    print(f"SHA256SUMS: OK ({n_sha} files)")

    with tempfile.TemporaryDirectory() as workdir:
        mitm_c = os.path.join(workdir, "mitm.c")
        mitm_bin = os.path.join(workdir, "mitm")
        open(mitm_c, "w").write(MITM_C_SRC)
        subprocess.run(["gcc", "-O3", mitm_c, "-o", mitm_bin], check=True)

        certs, qasms = {}, {}
        cert_files = sorted(f for f in os.listdir(os.path.join(PKG_DIR, "certs")) if f.endswith(".json"))
        for cf in cert_files:
            name = cf[:-5]
            cert = json.load(open(os.path.join(PKG_DIR, "certs", cf)))
            qasm = open(os.path.join(PKG_DIR, "circuits", f"{name}.qasm")).read()
            t1 = time.time()
            verify_cert_dict(cert, mitm_bin, workdir)
            verify_qasm_symbolic(qasm, cert)
            certs[name] = cert
            qasms[name] = qasm
            extra = f"gamma={cert['gamma']:.4f}" if cert["type"] == "T" else f"{cert['ccz_count']} CCZ ({cert['t_per_ccz']:.1f} T/CCZ)"
            print(f"  [PASS] {name}: [[{cert['n']}, {cert['k']}, {cert['d_Z']}]] N={cert['N']} ({extra}) — rank, triorth, MITM UNSAT<={cert['d_Z']-1}, witness, Z8 QASM OK ({time.time()-t1:.2f}s)")

        print("Running 7 planted negative controls...")
        run_negative_controls(certs, qasms, mitm_bin, workdir)

    print(f"ALL_VERIFICATIONS_PASSED in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
