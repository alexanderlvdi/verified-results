#!/usr/bin/env python3
"""Standalone exact verifier (no solver code) for GF(2^12) ancilla-free multiplication (T = 189).
Target: U|x,y,z> = (-1)^{z . (x*y mod P)} |x,y,z>, P = 0x1053 (x^12 + x^6 + x^4 + x + 1), 36 qubits.
Checks SHA256SUMS, irreducibility of P, exact F2 degree-1/2/3 signatures (7,140 cubic entries),
+65536 sampled mod-8 phase checks confirming S/CZ Clifford residual with +1 global phase,
strict T=189 < 195 (folder 30) and < 243 (arXiv:2603.29894v2), and 8 planted negative controls."""
import hashlib
import itertools
import os
import sys
import time
import numpy as np


def check_sha256sums(here):
    sums_path = os.path.join(here, "SHA256SUMS")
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
            target_path = os.path.join(here, rel)
            if not os.path.isfile(target_path):
                raise AssertionError(f"Missing hashed file: {rel}")
            h = hashlib.sha256()
            with open(target_path, "rb") as tf:
                while True:
                    chunk = tf.read(65536)
                    if not chunk:
                        break
                    h.update(chunk)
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
                if v >> s & 1:
                    v ^= P << (s - m)
            for k in range(m):
                if v >> k & 1:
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
    N2 = (Ri.T @ Ri) % 2
    N3 = np.einsum("ra,rb,rc->abc", Ri, Ri, Ri) % 2
    if N1.any():
        return "REJECT signature mismatch (deg1)"
    iu = np.triu_indices(n, 1)
    if N2[iu].any():
        return "REJECT signature mismatch (deg2)"
    f = target(m, P)
    for a, b, c in itertools.combinations(range(n), 3):
        if N3[a, b, c] != f[a, b, c]:
            return "REJECT signature mismatch (deg3)"
    S = 1 << 16
    V = rng.integers(0, 2, size=(S, n), dtype=np.int64)
    V[0] = 0
    ph = ((V @ Ri.T) % 2).sum(1) % 8
    x = V[:, :m]
    y = V[:, m : 2 * m]
    z = V[:, 2 * m :]
    prod = np.zeros((S, 2 * m - 1), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            prod[:, i + j] ^= x[:, i] & y[:, j]
    for s in range(2 * m - 2, m - 1, -1):
        mask = prod[:, s] == 1
        for k in range(m + 1):
            if P >> k & 1:
                prod[mask, s - m + k] ^= 1
    fv = (prod[:, :m] * z).sum(1) % 2
    res = (ph - 4 * fv) % 8
    if (res % 2).any():
        return "REJECT residual odd (non-Clifford)"
    Na = Ri.sum(0)
    Nab = Ri.T @ Ri
    pred = (V @ Na - 2 * np.einsum("sa,ab,sb->s", V, np.triu(Nab, 1), V)) % 8
    if (pred != res).any():
        return "REJECT residual not S/CZ Clifford"
    if res[0] != 0:
        return "REJECT global phase"
    T = len(R)
    if not T < sota:
        return f"REJECT T={T} not < sota {sota}"
    return f"ACCEPT T={T} < sota {sota}; signature exact; residual S/CZ Clifford (+{S} sampled states)"


def load(fn):
    L = open(fn).read().split()
    r, n = int(L[0]), int(L[1])
    return np.array([[int(ch) for ch in s] for s in L[2 : 2 + r]], dtype=np.uint8)


if __name__ == "__main__":
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    check_sha256sums(here)
    rng = np.random.default_rng(1)
    allok = True
    mainf = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "gf2_12_T189.txt")
    SOTA = 195  # prior folder 30 record (GF(16)^3 tower); published arXiv:2603.29894v2 Table 1 is 243
    m = 12
    P = 0x1053
    n = 3 * m
    R = load(mainf)
    other = next(p for p in range((1 << 12) + 1, 1 << 13, 2) if p != P and irreducible(p))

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
        S = {r.tobytes() for r in X}
        v = X[3].copy()
        i = 0
        while v.tobytes() in S:
            v = X[3].copy()
            v[i % n] ^= 1
            v[(i * 7 + 3) % n] ^= 1
            i += 1
        X[3] = v
        return X

    distinct = len({r.tobytes() for r in R})
    nonzero = all(r.any() for r in R)
    assert distinct == len(R) and nonzero, "Expected distinct nonzero rows"
    print("rows", len(R), "distinct", distinct, "nonzero", nonzero, flush=True)

    tests = [
        ("MAIN gf2_12_T189.txt vs prior 195", R, m, P, SOTA, "ACCEPT"),
        ("MAIN gf2_12_T189.txt vs published 243", R, m, P, 243, "ACCEPT"),
        ("NC1 parity bitflip", flip(R), m, P, 999, "REJECT"),
        ("NC2 dropped T row", R[:-1], m, P, 999, "REJECT"),
        ("NC3 duplicated row", np.vstack([R, R[:1]]), m, P, 999, "REJECT"),
        (f"NC4 wrong irreducible {hex(other)}", R, m, other, 999, "REJECT"),
        ("NC5 reducible P 0x1001", R, m, 0x1001, 999, "REJECT"),
        ("NC6 x0<->z0 swap", swap(R), m, P, 999, "REJECT"),
        ("NC7 replaced row", repl(R), m, P, 999, "REJECT"),
        (f"NC8 sub-SOTA threshold: T vs {len(R)}", R, m, P, len(R), "REJECT"),
    ]
    for name, RR, mm, PP, s, exp in tests:
        t1 = time.time()
        out = check(RR, mm, PP, s, rng)
        ok = out.startswith(exp)
        allok &= ok
        print(f"{name:45s} T={len(RR)} P={hex(PP)} {out} [{'PASS' if ok else 'FAIL'}] {time.time()-t1:.1f}s", flush=True)

    print("ALL_CONTROLS_AS_EXPECTED" if allok else "CONTROL_FAILURE", f"total {time.time()-t0:.1f}s")
    if not allok:
        sys.exit(1)
