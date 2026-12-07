#!/usr/bin/env python3
"""Standalone exact verifier for 16 Cayley graph degree-diameter records (D in {2, 3, 4}).
Rebuilds each group G and Cay(G, S) from compact group parameters and connection set S,
verifies group axioms, S properties, simplicity/symmetry/regularity, exact BFS diameter <= D,
strict improvement over the CombinatoricsWiki Cayley-graph table, SHA256SUMS, and 10 negative controls.
"""
from collections import deque
import copy
import hashlib
from math import gcd
import os
import random
import sys
import time
import json

PKG_DIR = os.path.dirname(os.path.abspath(__file__))


def build_group(gspec, N):
    """Return (mul_fn, inv_fn, identity, ok, msg) for the compact group specification."""
    gtype = gspec["type"]
    if gtype == "semi":
        m, n, r = gspec["m"], gspec["n"], gspec["r"]
        if m * n != N or m < 1 or n < 1:
            return None, None, 0, False, f"m*n={m*n} != N={N}"
        if m > 1 and (gcd(r, m) != 1 or pow(r, n, m) != 1):
            return None, None, 0, False, f"invalid semidirect params (m={m}, n={n}, r={r})"
        rp = [pow(r, j, m) for j in range(n)]

        def mul(x, y):
            b1, j1 = divmod(x, n)
            b2, j2 = divmod(y, n)
            return ((b1 + rp[j1] * b2) % m) * n + ((j1 + j2) % n)

        def inv(x):
            b, j = divmod(x, n)
            j_inv = (-j) % n
            b_inv = (-rp[j_inv] * b) % m
            return b_inv * n + j_inv

        # Spot-check associativity on random triples
        rng = random.Random(42)
        for _ in range(2000):
            a = rng.randrange(N)
            b = rng.randrange(N)
            c = rng.randrange(N)
            if mul(mul(a, b), c) != mul(a, mul(b, c)):
                return None, None, 0, False, "associativity failed"
        return mul, inv, 0, True, "ok"

    if gtype == "direct_perm_semi":
        gens = [tuple(g) for g in gspec["gens"]]
        deg = len(gens[0])
        e_perm = tuple(range(deg))
        el = [e_perm]
        seen = {e_perm}
        for x in el:
            for g in gens:
                y = tuple(g[i] for i in x)
                if y not in seen:
                    seen.add(y)
                    el.append(y)
        p_idx = {x: i for i, x in enumerate(el)}
        A = len(el)
        m, n, r = gspec["m"], gspec["n"], gspec["r"]
        B = m * n
        if A * B != N:
            return None, None, 0, False, f"A*B={A*B} != N={N}"
        if m > 1 and (gcd(r, m) != 1 or pow(r, n, m) != 1):
            return None, None, 0, False, "invalid semidirect factor"
        P_tab = [[p_idx[tuple(a[t] for t in b)] for b in el] for a in el]
        P_inv = [next(j for j in range(A) if P_tab[i][j] == 0) for i in range(A)]
        rp = [pow(r, j, m) for j in range(n)]

        def mul(x, y):
            a1, u1 = divmod(x, B)
            a2, u2 = divmod(y, B)
            b1, j1 = divmod(u1, n)
            b2, j2 = divmod(u2, n)
            u = ((b1 + rp[j1] * b2) % m) * n + ((j1 + j2) % n)
            return P_tab[a1][a2] * B + u

        def inv(x):
            a, u = divmod(x, B)
            b, j = divmod(u, n)
            j_inv = (-j) % n
            b_inv = (-rp[j_inv] * b) % m
            return P_inv[a] * B + b_inv * n + j_inv

        return mul, inv, 0, True, "ok"

    return None, None, 0, False, f"unknown group type {gtype}"


def bfs_ecc(adj, root):
    N = len(adj)
    dist = [-1] * N
    dist[root] = 0
    q = deque([root])
    reached = 1
    max_d = 0
    while q:
        u = q.popleft()
        du = dist[u] + 1
        for v in adj[u]:
            if dist[v] == -1:
                dist[v] = du
                if du > max_d:
                    max_d = du
                reached += 1
                q.append(v)
    return max_d, reached


def verify_cert(cert):
    N = cert["N"]
    d = cert["d"]
    D = cert["D"]
    prior = cert["prior_cayley_record"]
    S = cert["S"]

    if N <= prior:
        return False, f"N={N} <= prior record {prior}"

    mul, inv, e, ok, msg = build_group(cert["group"], N)
    if not ok:
        return False, f"group: {msg}"

    if len(S) != d:
        return False, f"|S|={len(S)} != d={d}"
    if any(not (0 <= s < N) for s in S):
        return False, "S element out of range"
    S_set = set(S)
    if len(S_set) != d:
        return False, "duplicate element in S"
    if e in S_set:
        return False, "identity in S"
    for s in S:
        if inv(s) not in S_set:
            return False, f"S not inverse-closed (missing inv({s})={inv(s)})"

    adj = [[mul(g, s) for s in S] for g in range(N)]
    for g in range(N):
        row = adj[g]
        if len(set(row)) != d or g in row:
            return False, f"vertex {g} not simple d-regular"

    # Left-multiplication g -> x*g is a graph automorphism of Cay(G, S),
    # so ecc(g) == ecc(0) for all g in G. We verify ecc(0) <= D and spot-check 20 roots.
    max_d, reached = bfs_ecc(adj, 0)
    if reached != N:
        return False, f"disconnected: reached {reached}/{N}"
    if max_d > D:
        return False, f"ecc(0)={max_d} > D={D}"

    rng = random.Random(123)
    roots = list(range(N)) if N <= 250 else [rng.randrange(N) for _ in range(20)]
    for r in roots:
        md, rc = bfs_ecc(adj, r)
        if rc != N or md > D:
            return False, f"ecc({r})={md} > D={D}"

    return True, f"N={N} d={d} D={D} (ecc={max_d}) > prior {prior} [+{N - prior}]"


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


def main():
    t0 = time.time()
    check_sha256sums()
    cdir = os.path.join(PKG_DIR, "certs")
    certs = []
    all_ok = True
    for fn in sorted(os.listdir(cdir)):
        if not fn.endswith(".json"):
            continue
        with open(os.path.join(cdir, fn)) as f:
            c = json.load(f)
        certs.append(c)
        ok, msg = verify_cert(c)
        print(f"MAIN {c['name']}: ok={ok} | {msg}", flush=True)
        all_ok &= ok

    # Negative controls on a D=4 semi cert (N=3924, d=12, D=4)
    base = next(c for c in certs if c["D"] == 4 and c["d"] == 12)
    res_neg = []

    def neg(label, c):
        ok, msg = verify_cert(c)
        passed = not ok
        print(f"NEG {label}: {'PASS' if passed else 'FAIL'} | {msg}", flush=True)
        res_neg.append(passed)

    c = copy.deepcopy(base); c["group"]["r"] += 1; neg("1 non_group_r_plus_1", c)
    c = copy.deepcopy(base); c["S"][0] = 0; neg("2 identity_in_S", c)
    c = copy.deepcopy(base); c["S"][0] = next(x for x in range(1, c["N"]) if x not in c["S"]); neg("3 non_inverse_closed_S", c)
    c = copy.deepcopy(base); c["S"] = c["S"][:-1]; neg("4 wrong_degree_len_S", c)
    c = copy.deepcopy(base); c["D"] -= 1; neg("5 claimed_D_minus_1_bfs_fails", c)

    # Remove one inverse pair and adjust d -> d-2 so only BFS diameter catches it
    c = copy.deepcopy(base)
    mul, inv, _, _, _ = build_group(c["group"], c["N"])
    s0 = c["S"][0]
    s0_inv = inv(s0)
    c["S"] = [x for x in c["S"] if x not in (s0, s0_inv)]
    c["d"] = len(c["S"])
    neg("6 dropped_generator_pair_bfs_fails", c)

    c = copy.deepcopy(base); c["S"][1] = c["S"][0]; neg("7 duplicate_in_S", c)
    c = copy.deepcopy(base); c["prior_cayley_record"] = c["N"]; neg("8 tie_with_record", c)
    c = copy.deepcopy(base); c["prior_cayley_record"] = c["N"] + 1; neg("9 below_record", c)
    c = copy.deepcopy(base); c["S"][0] = c["N"]; neg("10 out_of_range_S", c)

    all_ok &= all(res_neg)
    print(f"ALL_PASS={all_ok} certs={len(certs)} neg={sum(res_neg)}/{len(res_neg)} elapsed={time.time()-t0:.2f}s", flush=True)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
