#!/usr/bin/env python3
"""Standalone exact verifier for GF(2^16) (T=267) and GF(2^32) (T=571) ancilla-free multipliers.
Checks SHA256SUMS, P irreducibility, exact F2 phase-polynomial signatures (deg 1, 2, 3),
residual S/CZ Clifford + global phase +1 across 65,536 sampled states mod 8,
published SOTA beat, and 8 planted negative controls per certificate (16/16 total).
"""
import hashlib
import itertools
import os
import sys
import time
import numpy as np

PKG_DIR = os.path.dirname(os.path.abspath(__file__))

SPECS = [
    ("GF(2^16)", "circuits/gf2_16_T267.txt", 16, 0x1100B, 273, 383),
    ("GF(2^32)", "circuits/gf2_32_T571.txt", 32, 0x11000000D, 585, 1177),
]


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
            target = os.path.join(PKG_DIR, rel)
            if not os.path.isfile(target):
                raise AssertionError(f"Missing hashed file: {rel}")
            h = hashlib.sha256()
            with open(target, "rb") as tf:
                while True:
                    b = tf.read(65536)
                    if not b:
                        break
                    h.update(b)
            if h.hexdigest() != digest:
                raise AssertionError(f"SHA256 mismatch for {rel}")
            checked += 1
    print(f"SHA256SUMS: OK ({checked} files)", flush=True)


def irreducible(P):
    m = P.bit_length() - 1
    def pmod(a, b):
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        return a
    return all(pmod(P, d) != 0 for d in range(2, 1 << (m // 2 + 1)))


def target(m, P):
    f = np.zeros((3 * m,) * 3, dtype=np.uint8)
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


def check(R, m, P, sota, rng):
    n = 3 * m
    if R.shape[1] != n:
        return "REJECT width"
    if not irreducible(P):
        return "REJECT P reducible"
    Ri = R.astype(np.int64)
    N1 = Ri.sum(0) % 2
    if N1.any():
        return "REJECT signature mismatch (deg1)"
    Nab = Ri.T @ Ri
    N2 = Nab % 2
    iu = np.triu_indices(n, 1)
    if N2[iu].any():
        return "REJECT signature mismatch (deg2)"
    f = target(m, P)
    for a in range(n):
        sub = Ri[Ri[:, a] == 1]
        n3a = (sub.T @ sub) % 2 if len(sub) else np.zeros((n, n), dtype=np.int64)
        for b in range(a + 1, n):
            if not np.array_equal(n3a[b, b + 1:], f[a, b, b + 1:]):
                return "REJECT signature mismatch (deg3)"

    # Direct sampled mod-8 phase check (65,536 basis-assignment states including 0)
    S = 1 << 16
    V = rng.integers(0, 2, size=(S, n), dtype=np.int64)
    V[0] = 0
    ph = ((V @ Ri.T) % 2).sum(1) % 8
    x, y, z = V[:, :m], V[:, m:2 * m], V[:, 2 * m:]
    prod = np.zeros((S, 2 * m - 1), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            prod[:, i + j] ^= x[:, i] & y[:, j]
    for s in range(2 * m - 2, m - 1, -1):
        mask = prod[:, s] == 1
        for k in range(m + 1):
            if (P >> k) & 1:
                prod[mask, s - m + k] ^= 1
    fv = (prod[:, :m] * z).sum(1) % 2
    res = (ph - 4 * fv) % 8
    if (res % 2).any():
        return "REJECT residual odd (non-Clifford)"
    Na = Ri.sum(0)
    U2 = np.triu(Nab, 1)
    pred = (V @ Na - 2 * ((V @ U2) * V).sum(1)) % 8
    if (pred != res).any():
        return "REJECT residual not S/CZ Clifford"
    if res[0] != 0:
        return "REJECT global phase"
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


def run_suite(label, rel, m, P, local_bar, pub_bar, rng):
    R = load(rel)
    n = 3 * m
    other = next(p for p in range((1 << m) + 1, 1 << (m + 1), 2) if p != P and irreducible(p))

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
        S = {row.tobytes() for row in X}
        v = X[3].copy()
        i = 0
        while v.tobytes() in S:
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
        (f"{label} NC1 parity bitflip", flip(R), m, P, 9999, "REJECT"),
        (f"{label} NC2 dropped T row", R[:-1], m, P, 9999, "REJECT"),
        (f"{label} NC3 duplicated row", np.vstack([R, R[:1]]), m, P, 9999, "REJECT"),
        (f"{label} NC4 wrong irreducible {hex(other)}", R, m, other, 9999, "REJECT"),
        (f"{label} NC5 reducible P {hex((1 << m) | 1)}", R, m, (1 << m) | 1, 9999, "REJECT"),
        (f"{label} NC6 x0<->z0 swap", swap(R), m, P, 9999, "REJECT"),
        (f"{label} NC7 replaced row", repl(R), m, P, 9999, "REJECT"),
        (f"{label} NC8 sub-SOTA threshold vs {len(R)}", R, m, P, len(R), "REJECT"),
    ]
    allok = True
    for name, RR, mm, PP, s, exp in tests:
        t1 = time.time()
        out = check(RR, mm, PP, s, rng)
        ok = out.startswith(exp)
        allok &= ok
        print(f"  {name:46s} T={len(RR):3d} P={hex(PP):11s} {out} [{'PASS' if ok else 'FAIL'}] ({time.time()-t1:.2f}s)", flush=True)
    return allok


def main():
    t0 = time.time()
    check_sha256sums()
    rng = np.random.default_rng(1)
    allok = True
    for label, rel, m, P, local_bar, pub_bar in SPECS:
        allok &= run_suite(label, rel, m, P, local_bar, pub_bar, rng)
    print("ALL_CONTROLS_AS_EXPECTED" if allok else "CONTROL_FAILURE", f"total {time.time() - t0:.2f}s")
    if not allok:
        sys.exit(1)


if __name__ == "__main__":
    main()
