#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 15-stanley-jucys-murphy-snf.

Runs:
1. Minimal counterexample + all-lattice + S^{(5,2)}_{F_2} irreducibility checks + 5 NCs
   (verify_stanley_snf.py --negative-controls).
2. Two-corner / infinite-family controls (verify_infinite_snf_r3.py controls, 7/7 NCs).
3. Direct integer edge-flow check of Theorem A / B* for lambda=(n-2,2), k=n at n=6..12.
"""
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check_two_row_snf_edge_flow(n: int):
    """Exact verification of W_{(n-2,2), n} on integral Specht lattice S^{(n-2,2)}_Z."""
    pairs = list(combinations(range(n), 2))
    idx = {p: i for i, p in enumerate(pairs)}
    m = len(pairs)
    syts = []
    for a in range(1, n):
        for b in range(a + 1, n):
            rem = [x for x in range(n) if x not in (a, b)]
            if len(rem) >= 2 and rem[0] < a and rem[1] < b:
                syts.append((a, b, rem[0], rem[1]))
    fdim = len(syts)
    assert fdim == n * (n - 3) // 2

    E = [[0] * m for _ in range(fdim)]
    for ti, (a, b, r0, r1) in enumerate(syts):
        for sgn, x, y in [(1, r0, r1), (-1, a, r1), (-1, r0, b), (1, a, b)]:
            p = (x, y) if x < y else (y, x)
            E[ti][idx[p]] += sgn

    n1 = n - 1
    W_vecs = []
    for ti in range(fdim):
        out_v = [0] * m
        for pi, val in enumerate(E[ti]):
            if val == 0:
                continue
            x, y = pairs[pi]
            for u in range(n1):
                nx = n1 if x == u else (u if x == n1 else x)
                ny = n1 if y == u else (u if y == n1 else y)
                if nx > ny:
                    nx, ny = ny, nx
                out_v[idx[(nx, ny)]] += val
        W_vecs.append(out_v)

    Aug = [[Fraction(E[r][c]) for r in range(fdim)] + [Fraction(W_vecs[r][c]) for r in range(fdim)] for c in range(m)]
    r_idx = 0
    for col in range(fdim):
        piv = next((r for r in range(r_idx, m) if Aug[r][col] != 0), None)
        assert piv is not None
        Aug[r_idx], Aug[piv] = Aug[piv], Aug[r_idx]
        pv = Aug[r_idx][col]
        for j in range(col, 2 * fdim):
            Aug[r_idx][j] /= pv
        for r in range(m):
            if r != r_idx and Aug[r][col] != 0:
                fac = Aug[r][col]
                for j in range(col, 2 * fdim):
                    Aug[r][j] -= fac * Aug[r_idx][j]
        r_idx += 1

    Wmat = [[0] * fdim for _ in range(fdim)]
    for i in range(fdim):
        for j in range(fdim):
            v = Aug[i][fdim + j]
            assert v.denominator == 1
            Wmat[i][j] = v.numerator

    c_eig = n - 3
    for i in range(fdim):
        for j in range(fdim):
            assert sum(Wmat[i][k] * Wmat[k][j] for k in range(fdim)) == c_eig * Wmat[i][j]

    # 2-adic SNF exponents mod 2^40
    MOD = 1 << 40
    M2 = [[x % MOD for x in row] for row in Wmat]
    exps = []
    for k in range(fdim):
        best = None
        for r in range(k, fdim):
            for c in range(k, fdim):
                val = M2[r][c]
                if val != 0:
                    v2 = (val & -val).bit_length() - 1
                    cand = (v2, r, c)
                    if best is None or cand < best:
                        best = cand
        if best is None:
            exps.extend([None] * (fdim - k))
            break
        ev, pr, pc = best
        exps.append(ev)
        M2[k], M2[pr] = M2[pr], M2[k]
        for r in range(fdim):
            M2[r][k], M2[r][pc] = M2[r][pc], M2[r][k]
        u_inv = pow((M2[k][k] >> ev) % MOD, -1, MOD)
        for r in range(k + 1, fdim):
            if M2[r][k] != 0:
                q = ((M2[r][k] >> ev) * u_inv) % MOD
                for c in range(k, fdim):
                    M2[r][c] = (M2[r][c] - q * M2[k][c]) % MOD
        for c in range(k + 1, fdim):
            M2[k][c] = 0

    counts = Counter(exps)
    c_mult = (n * n - 7 * n + 8) // 2
    if n % 2 == 1:
        v2_m = ((n - 3) & -(n - 3)).bit_length() - 1
        if v2_m == 1:
            assert counts[0] == n - 3 and counts[1] == 1 + c_mult and counts[None] == n - 2
        else:
            assert counts[0] == n - 3 and counts[1] == 1 and counts[v2_m] == c_mult and counts[None] == n - 2
    else:
        assert counts[0] == (n - 2) + c_mult and counts[None] == n - 2 and len(counts) == 2
    print(f"[PASS] (n-2,2) k=n={n}: dim={fdim}, eig={{0,{c_eig}}}, 2-adic counts={dict((str(k),v) for k,v in counts.items())}")


def main():
    t0 = time.time()
    print("=== 1/3 Phase 2 minimal counterexamples + lattice uniqueness + 5 NCs ===")
    p1 = subprocess.run([sys.executable, str(HERE / "verify_stanley_snf.py"), "--negative-controls"], check=True)
    assert p1.returncode == 0

    print("\n=== 2/3 Two-corner infinite-family & head-obstruction controls (7/7 NCs) ===")
    p2 = subprocess.run([sys.executable, str(HERE / "verify_infinite_snf_r3.py"), "controls"], check=True)
    assert p2.returncode == 0

    print("\n=== 3/3 Exact (n-2,2) k=n Theorem A check for n=6..12 ===")
    for n in range(6, 13):
        check_two_row_snf_edge_flow(n)

    print(f"\nALL STANLEY JUCYS-MURPHY SNF CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
