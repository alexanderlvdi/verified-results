#!/usr/bin/env python3
"""Standalone exact verifier for GF(2^m) ancilla-free multipliers (m in {11,13,16,32,64,128,163}).
Checks SHA256SUMS, Rabin irreducibility over GF(2), exact F2 phase-polynomial signatures (deg 1, 2, 3),
residual S/CZ Clifford + global phase +1 across sampled states mod 8,
prior local & published SOTA beats, and 8 planted negative controls per certificate (56/56 total).
"""
import hashlib
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
import numpy as np

PKG_DIR = os.path.dirname(os.path.abspath(__file__))

SPECS = [
    # (label, relpath, m, P, local_bar, pub_bar, sample_count)
    ("GF(2^11)",  "circuits/gf2_11_T181.txt",   11,  0x805,                                        183,  215,  1 << 14),
    ("GF(2^13)",  "circuits/gf2_13_T219.txt",   13,  0x201B,                                       221,  293,  1 << 14),
    ("GF(2^16)",  "circuits/gf2_16_T267.txt",   16,  0x1100B,                                      273,  383,  1 << 16),
    ("GF(2^32)",  "circuits/gf2_32_T571.txt",   32,  0x11000000D,                                  585,  1177, 1 << 16),
    ("GF(2^64)",  "circuits/gf2_64_T1396.txt",  64,  0x1000000000000001B,                          1454, 2100, 1 << 12),
    ("GF(2^128)", "circuits/gf2_128_T3102.txt", 128, 0x100000000000000000000000000000087,          3223, 4704, 1 << 12),
    ("GF(2^163)", "circuits/gf2_163_T4108.txt", 163, 0x800000000000000000000000000000000000000C9,  4148, 4252, 1 << 12),
]

FC = {}
SIG_CACHE = {}
MEMO = {}


def check_sha256sums():
    sums_path = os.path.join(PKG_DIR, "SHA256SUMS")
    if not os.path.isfile(sums_path):
        raise AssertionError("Missing SHA256SUMS")
    checked = 0
    with open(sums_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split(None, 1)
            rel = rel.lstrip("*").lstrip("./")
            target_path = os.path.join(PKG_DIR, rel)
            if not os.path.isfile(target_path):
                raise AssertionError(f"Missing hashed file: {rel}")
            h = hashlib.sha256()
            with open(target_path, "rb") as tf:
                while True:
                    b = tf.read(65536)
                    if not b:
                        break
                    h.update(b)
            if h.hexdigest() != digest:
                raise AssertionError(f"SHA256 mismatch for {rel}")
            checked += 1
    print(f"SHA256SUMS: OK ({checked} files)", flush=True)


def pmulmod(a, b, P):
    m = P.bit_length() - 1
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if (a >> m) & 1:
            a ^= P
    return r


def pgcd(a, b):
    while b:
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def irreducible(P):
    """Rabin irreducibility test over GF(2)."""
    m = P.bit_length() - 1
    if m < 1 or (P & 1) == 0:
        return False
    def frob(k):
        x = 2 if m > 1 else 2 ^ P
        for _ in range(k):
            x = pmulmod(x, x, P)
        return x
    if frob(m) != (2 if m > 1 else 0):
        return False
    primes = [p for p in range(2, m + 1) if m % p == 0 and all(p % q for q in range(2, p))]
    for p in primes:
        if pgcd(P, frob(m // p) ^ 2) != 1:
            return False
    return True


def target(m, P):
    n = 3 * m
    f = np.zeros((n, n, n), dtype=np.uint8)
    for i in range(m):
        for j in range(m):
            v = 1 << (i + j)
            for s in range(2 * m, m - 1, -1):
                if (v >> s) & 1:
                    v ^= P << (s - m)
            for k in range(m):
                if (v >> k) & 1:
                    a, b, c = sorted((i, m + j, 2 * m + k))
                    f[a, b, c] ^= 1
    return f


def _deg_sigs(R):
    rkey = hashlib.sha256(R.tobytes() + bytes(str(R.shape), "ascii")).hexdigest()
    if rkey in SIG_CACHE:
        return SIG_CACHE[rkey]
    assert len(R) < (1 << 23), "float32 exact sum bound exceeded"
    n = R.shape[1]
    Rf = R.astype(np.float32)
    N1 = Rf.sum(0).astype(np.int64) % 2
    N2 = (Rf.T @ Rf).astype(np.int64) % 2
    N3 = np.zeros((n, n, n), dtype=np.uint8)
    for a in range(n - 2):
        sub = Rf[R[:, a] == 1, a + 1:]
        if len(sub):
            N3a = (sub.T @ sub).astype(np.int64) % 2
            N3[a, a + 1:, a + 1:] = N3a.astype(np.uint8)
    SIG_CACHE[rkey] = (N1, N2, N3)
    return N1, N2, N3


def check_sig(R, m, P, rng, S):
    n = 3 * m
    if R.shape[1] != n:
        return "REJECT width"
    if not irreducible(P):
        return "REJECT P reducible"
    N1, N2, N3 = _deg_sigs(R)
    if N1.any():
        return "REJECT signature mismatch (deg1)"
    iu = np.triu_indices(n, 1)
    if N2[iu].any():
        return "REJECT signature mismatch (deg2)"
    if (m, P) not in FC:
        FC[(m, P)] = target(m, P)
    f = FC[(m, P)]
    tri = np.triu(np.ones((n, n), dtype=bool), 1)
    bad = 0
    for a in range(n - 2):
        sub_t = tri[a + 1:, a + 1:]
        bad += int(((N3[a, a + 1:, a + 1:] != f[a, a + 1:, a + 1:]) & sub_t).sum())
    if bad:
        return f"REJECT signature mismatch (deg3, {bad} triples)"

    # Direct sampled mod-8 phase evaluation vs predicted diagonal S/CZ Clifford residual
    Ri = R.astype(np.int64)
    V = rng.integers(0, 2, size=(S, n), dtype=np.int64)
    V[0] = 0
    ph = ((V @ Ri.T) % 2).sum(1) % 8
    xs = [int("".join(map(str, V[s, :m][::-1])), 2) for s in range(S)]
    ys = [int("".join(map(str, V[s, m:2 * m][::-1])), 2) for s in range(S)]
    zs = [int("".join(map(str, V[s, 2 * m:][::-1])), 2) for s in range(S)]
    fv = np.array([bin(pmulmod(xs[s], ys[s], P) & zs[s]).count("1") & 1 for s in range(S)], dtype=np.int64)
    res = (ph - 4 * fv) % 8
    if (res % 2).any():
        return "REJECT residual odd (non-Clifford)"
    Na = Ri.sum(0)
    U2 = np.triu(Ri.T @ Ri, 1)
    pred = (V @ Na - 2 * ((V @ U2) * V).sum(1)) % 8
    if (pred != res).any():
        return "REJECT residual not S/CZ Clifford"
    if res[0] != 0:
        return "REJECT global phase"
    if len({r.tobytes() for r in R}) != len(R) or not all(r.any() for r in R):
        return "REJECT rows not distinct/nonzero"
    return "OK"


def check(R, m, P, sota, rng, S=4096):
    key = (hashlib.sha256(R.tobytes() + bytes(f"{R.shape}:{S}", "ascii")).hexdigest(), m, P)
    if key not in MEMO:
        MEMO[key] = check_sig(R, m, P, rng, S)
    out = MEMO[key]
    if not out.startswith("OK"):
        return out
    T = len(R)
    if not T < sota:
        return f"REJECT T={T} not < sota {sota}"
    return f"ACCEPT T={T} < sota {sota}; signature exact; residual S/CZ Clifford (+{S} sampled states)"


def load(rel):
    path = os.path.join(PKG_DIR, rel)
    L = open(path).read().split()
    r, n = int(L[0]), int(L[1])
    R = np.array([[int(ch) for ch in s] for s in L[2:2 + r]], dtype=np.uint8)
    assert R.shape == (r, n)
    return R


def run_suite(label, rel, m, P, local_bar, pub_bar, S, rng):
    R = load(rel)
    n = 3 * m
    other = next(p for p in range((1 << m) + 3, 1 << (m + 1), 2) if p != P and irreducible(p))

    def flip(X):
        X = X.copy()
        X[5, 7] ^= 1
        return X

    def swap(X):
        X = X.copy()
        X[:, [0, 2 * m]] = X[:, [2 * m, 0]]
        return X

    def repl(X):
        X = X.copy()
        seen = {row.tobytes() for row in X}
        v = X[3].copy()
        i = 0
        while v.tobytes() in seen:
            v = X[3].copy()
            v[i % n] ^= 1
            v[(i * 7 + 3) % n] ^= 1
            i += 1
        X[3] = v
        return X

    print(f"== {label} ({rel}): rows={len(R)}, distinct={len({r.tobytes() for r in R})}, all_nonzero={all(r.any() for r in R)} ==", flush=True)
    tests = [
        (f"MAIN {label} vs local bar {local_bar}", R, m, P, local_bar, "ACCEPT"),
        (f"MAIN {label} vs published {pub_bar}", R, m, P, pub_bar, "ACCEPT"),
        (f"{label} NC1 parity bitflip", flip(R), m, P, 99999, "REJECT"),
        (f"{label} NC2 dropped T row", R[:-1], m, P, 99999, "REJECT"),
        (f"{label} NC3 duplicated row", np.vstack([R, R[:1]]), m, P, 99999, "REJECT"),
        (f"{label} NC4 wrong irreducible {hex(other)[:18]}", R, m, other, 99999, "REJECT"),
        (f"{label} NC5 reducible P", R, m, (1 << m) | 1, 99999, "REJECT"),
        (f"{label} NC6 x0<->z0 swap", swap(R), m, P, 99999, "REJECT"),
        (f"{label} NC7 replaced row", repl(R), m, P, 99999, "REJECT"),
        (f"{label} NC8 sub-SOTA threshold vs {len(R)}", R, m, P, len(R), "REJECT"),
    ]
    allok = True
    for name, RR, mm, PP, s, exp in tests:
        t1 = time.time()
        out = check(RR, mm, PP, s, rng, S=S)
        ok = out.startswith(exp)
        allok &= ok
        print(f"  {name:48s} T={len(RR):4d} {out} [{'PASS' if ok else 'FAIL'}] ({time.time()-t1:.2f}s)", flush=True)
    return allok


def main():
    t0 = time.time()
    check_sha256sums()
    rng = np.random.default_rng(1)
    allok = True
    for label, rel, m, P, local_bar, pub_bar, S in SPECS:
        allok &= run_suite(label, rel, m, P, local_bar, pub_bar, S, rng)
    print("ALL_CONTROLS_AS_EXPECTED" if allok else "CONTROL_FAILURE", f"total {time.time() - t0:.2f}s")
    if not allok:
        sys.exit(1)


if __name__ == "__main__":
    main()
