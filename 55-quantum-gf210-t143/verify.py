#!/usr/bin/env python3
"""Standalone exact verifier (no shared solver code) for GF(2^10) ancilla-free multiplication.
Target: U|x,y,z> = (-1)^{z . (x*y mod P)} |x,y,z>, P = 0x409 (x^10 + x^3 + 1), 30 qubits.
Checks SHA256SUMS, Rabin/trial irreducibility of P, exact F2 degree-1/2/3 signatures on both
gf2_10_T143.txt and gf2_10_T150_sym.txt, +65536 sampled mod-8 phase checks, EXHAUSTIVE all-2^30-state
mod-8 phase verification via compiled exh10.cpp, and 11 planted negative controls (8 Python + 3 C++)."""
import os
import sys
import time
import hashlib
import itertools
import tempfile
import subprocess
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
    SOTA = 157  # published GF(2^10) genuine-field best (arXiv:2603.29894v2 Table 1, K col.); prior repo 44- comp1 record is 153
    R143 = load(os.path.join(here, "gf2_10_T143.txt"))
    R150 = load(os.path.join(here, "gf2_10_T150_sym.txt"))
    other = next(p for p in range((1 << 10) + 1, 1 << 11, 2) if p != 0x409 and irreducible(p))

    def flip(R):
        R = R.copy()
        R[5, 7] ^= 1
        return R

    def swap(R):
        R = R.copy()
        R[:, [0, 20]] = R[:, [20, 0]]
        return R

    def repl(R):
        R = R.copy()
        S = {r.tobytes() for r in R}
        v = R[3].copy()
        i = 0
        while v.tobytes() in S:
            v = R[3].copy()
            v[i % 30] ^= 1
            v[(i * 7 + 3) % 30] ^= 1
            i += 1
        R[3] = v
        return R

    tests = [
        ("MAIN gf2_10_T143.txt vs SOTA 157", R143, 10, 0x409, SOTA, "ACCEPT"),
        ("POS_SYM gf2_10_T150_sym.txt vs SOTA 157", R150, 10, 0x409, SOTA, "ACCEPT"),
        ("NC1 parity bitflip", flip(R143), 10, 0x409, 999, "REJECT"),
        ("NC2 dropped T row", R143[:-1], 10, 0x409, 999, "REJECT"),
        ("NC3 duplicated row", np.vstack([R143, R143[:1]]), 10, 0x409, 999, "REJECT"),
        (f"NC4 wrong irreducible {hex(other)}", R143, 10, other, 999, "REJECT"),
        ("NC5 reducible P 0x401", R143, 10, 0x401, 999, "REJECT"),
        ("NC6 x0<->z0 swap", swap(R143), 10, 0x409, 999, "REJECT"),
        ("NC7 replaced row", repl(R143), 10, 0x409, 999, "REJECT"),
        (f"NC8 sub-SOTA threshold: T vs {len(R143)}", R143, 10, 0x409, len(R143), "REJECT"),
    ]
    for name, R, m, P, s, exp in tests:
        t1 = time.time()
        out = check(R, m, P, s, rng)
        ok = out.startswith(exp)
        allok &= ok
        print(f"{name:45s} T={len(R)} P={hex(P)} {out} [{'PASS' if ok else 'FAIL'}] {time.time()-t1:.1f}s", flush=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        exe = os.path.join(tmpdir, "exh10")
        subprocess.run(
            ["g++", "-O3", "-march=native", "-fopenmp", "-o", exe, os.path.join(here, "exh10.cpp")],
            check=True,
        )

        def wr(R):
            fd, fn = tempfile.mkstemp(suffix=".txt", dir=tmpdir)
            os.close(fd)
            with open(fn, "w") as fh:
                fh.write(f"{len(R)} 30\n" + "\n".join("".join(map(str, r)) for r in R) + "\n")
            return fn

        exh_cases = [
            ("EXH MAIN T=143 all 2^30 states", R143, 0x409, "EXACT_ALL"),
            ("EXH SYM  T=150 all 2^30 states", R150, 0x409, "EXACT_ALL"),
            ("EXH NC parity bitflip", flip(R143), 0x409, "FAIL"),
            ("EXH NC dropped row", R143[:-1], 0x409, "FAIL"),
            (f"EXH NC wrong P {hex(other)}", R143, other, "FAIL"),
        ]
        for name, R, P, exp in exh_cases:
            t1 = time.time()
            fn = wr(R)
            o = subprocess.run([exe, fn, hex(P)], capture_output=True, text=True).stdout.strip()
            ok = exp in o
            allok &= ok
            print(f"{name:45s} {o} [{'PASS' if ok else 'FAIL'}] {time.time()-t1:.1f}s", flush=True)

    print("ALL_CONTROLS_AS_EXPECTED" if allok else "CONTROL_FAILURE", f"total {time.time()-t0:.1f}s")
    if not allok:
        sys.exit(1)
