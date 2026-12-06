#!/usr/bin/env python3
"""Self-contained pure-Python (stdlib only) verifier for Stanley's Conj. 7.4 refutation.

Verifies:
1. Calibration on n=2..4 (0 mismatches) and Stanley's paper example W_{(5,1),5} ~ (1,1,3,3,12).
2. Minimal counterexample to Conj. 7.4 at n=5: lam=(3,1,1), k=3 -> SNF (1,1,1,1,2,2) != (1,1,1,1,1,4),
   plus full n=5 sweep (2/28 mismatches) and exhaustive BFS over all 3 Z_{(2)}[S_5]-invariant
   lattices in S^{(3,1,1)}_Q (all 3 yield (1,1,1,1,2,2)).
3. Full n=6 sweep (5/55 mismatches) and minimal odd-prime counterexample at n=7:
   lam=(4,1,1,1), k=7 -> SNF (1^6, 3^8, 9^6) != (1^{10}, 9^{10}).
4. Refutation of Stanley's weaker remark (arXiv:1602.00166, p. 17: "every SNF diagonal entry is
   (conjecturally) a product of some of the eigenvalues of W_{\\lambda,k}") at n=7:
   lam=(5,2), k=7 and lam=(2,2,1,1,1), k=7 both have eigenvalues {0^5, (+-4)^9} (so every
   eigenvalue product has even 2-adic valuation or is 0), yet SNF = (1^4, 2, 4^4, 0^5) has entry 2.
   Furthermore, exhaustive F_2[S_7] spin over all 2^{14}-1 = 16,383 nonzero vectors proves
   S^{(5,2)}_{F_2} and its dual are irreducible, so S^{(5,2)}_Q has a unique Z_{(2)}[S_7]-invariant
   lattice up to scaling, making v_2(alpha_5) = 1 lattice-independent.
5. Negative controls (--negative-controls) verifying 6 adversarial corruptions fail loudly.
"""

import argparse
import itertools
import math
import sys
import time
from collections import Counter


def gen_partitions(n, max_p=None):
    if max_p is None:
        max_p = n
    if n == 0:
        return [()]
    res = []
    for f in range(min(n, max_p), 0, -1):
        for tail in gen_partitions(n - f, f):
            res.append((f,) + tail)
    return res


def gen_syt(lam):
    n = sum(lam)
    res = []
    rows = [[] for _ in lam]

    def rec(num):
        if num > n:
            row_of = [0] * n
            col_of = [0] * n
            for r, row in enumerate(rows):
                for c, val in enumerate(row):
                    row_of[val - 1] = r
                    col_of[val - 1] = c
            res.append(([list(r) for r in rows], tuple(row_of), tuple(col_of)))
            return
        for r in range(len(lam)):
            if len(rows[r]) < lam[r] and (r == 0 or len(rows[r]) < len(rows[r - 1])):
                rows[r].append(num)
                rec(num + 1)
                rows[r].pop()

    rec(1)
    # Reverse last-letter order so M is strictly lower unitriangular.
    res.sort(key=lambda t: tuple(reversed(t[1])))
    return res


def build_specht_actions(lam, corrupt_sign=False):
    """Build exact integer matrix M and W_k (k=2..n) on Specht module S^lam_Z."""
    n = sum(lam)
    syts = gen_syt(lam)
    f = len(syts)
    tab_idx = {t[1]: i for i, t in enumerate(syts)}
    M = [[0] * f for _ in range(f)]
    R = [[[0] * f for _ in range(f)] for _ in range(n - 1)]

    for i, (rows, row_of, _) in enumerate(syts):
        ncols = len(rows[0])
        cols = [[rows[r][c] - 1 for r in range(len(rows)) if c < len(rows[r])] for c in range(ncols)]
        col_perms = []
        for col in cols:
            m = len(col)
            plist = []
            for p in itertools.permutations(range(m)):
                inv = 0
                for a in range(m):
                    for b in range(a + 1, m):
                        if p[a] > p[b]:
                            inv ^= 1
                sgn = 1 if (corrupt_sign or (inv & 1) == 0) else -1
                plist.append(([col[x] for x in p], sgn))
            col_perms.append(plist)

        for choice in itertools.product(*col_perms):
            mp = list(range(n))
            sgn = 1
            for col, (pcol, csgn) in zip(cols, choice):
                sgn *= csgn
                for orig_v, new_v in zip(col, pcol):
                    mp[orig_v] = new_v
            u_list = [0] * n
            for v in range(n):
                u_list[mp[v]] = row_of[v]
            u = tuple(u_list)
            j = tab_idx.get(u)
            if j is not None:
                M[i][j] += sgn
            for k in range(1, n):
                rk = u[k]
                for a in range(k):
                    ra = u[a]
                    if ra == rk:
                        if j is not None:
                            R[k - 1][i][j] += sgn
                    else:
                        v_list = list(u)
                        v_list[a] = rk
                        v_list[k] = ra
                        j2 = tab_idx.get(tuple(v_list))
                        if j2 is not None:
                            R[k - 1][i][j2] += sgn

    # Verify M is lower unitriangular
    for i in range(f):
        assert M[i][i] == 1
        for j in range(i + 1, f):
            assert M[i][j] == 0

    W_list = {}
    for k in range(2, n + 1):
        Rk = R[k - 2]
        W = [[0] * f for _ in range(f)]
        for i in range(f):
            for j in range(f - 1, -1, -1):
                val = Rk[i][j]
                for t in range(j + 1, f):
                    if M[t][j] != 0:
                        val -= W[i][t] * M[t][j]
                W[i][j] = val
        # Check W * M == Rk (catches non-invariant / unsigned actions)
        for i in range(f):
            for j in range(f):
                s = sum(W[i][t] * M[t][j] for t in range(f))
                assert s == Rk[i][j], f"W*M != Rk for {lam}, k={k}"
        W_list[k] = W

    # For n <= 5, also verify full-tabloid invariance W * B_full == R_full so any
    # non-invariant span (like unsigned column sums) is guaranteed to be caught.
    if n <= 5:
        all_tabs = sorted(set(itertools.permutations(
            [r for r, cnt in enumerate(lam) for _ in range(cnt)]
        )))
        ft_idx = {t: idx for idx, t in enumerate(all_tabs)}
        nt = len(all_tabs)
        Bf = [[0] * nt for _ in range(f)]
        Rf = [[[0] * nt for _ in range(f)] for _ in range(n - 1)]
        for i, (rows, row_of, _) in enumerate(syts):
            ncols = len(rows[0])
            cols = [[rows[r][c] - 1 for r in range(len(rows)) if c < len(rows[r])] for c in range(ncols)]
            col_perms = []
            for col in cols:
                m = len(col)
                plist = []
                for p in itertools.permutations(range(m)):
                    inv = sum(1 for a in range(m) for b in range(a + 1, m) if p[a] > p[b])
                    sgn = 1 if (corrupt_sign or (inv & 1) == 0) else -1
                    plist.append(([col[x] for x in p], sgn))
                col_perms.append(plist)
            for choice in itertools.product(*col_perms):
                mp = list(range(n))
                sgn = 1
                for col, (pcol, csgn) in zip(cols, choice):
                    sgn *= csgn
                    for ov, nv in zip(col, pcol):
                        mp[ov] = nv
                u_list = [0] * n
                for v in range(n):
                    u_list[mp[v]] = row_of[v]
                u = tuple(u_list)
                j = ft_idx[u]
                Bf[i][j] += sgn
                for k in range(1, n):
                    rk = u[k]
                    for a in range(k):
                        ra = u[a]
                        if ra == rk:
                            Rf[k - 1][i][j] += sgn
                        else:
                            v_list = list(u)
                            v_list[a] = rk
                            v_list[k] = ra
                            Rf[k - 1][i][ft_idx[tuple(v_list)]] += sgn
        for k in range(2, n + 1):
            Wk = W_list[k]
            Rfk = Rf[k - 2]
            for i in range(f):
                for j in range(nt):
                    assert sum(Wk[i][t] * Bf[t][j] for t in range(f)) == Rfk[i][j], (
                        f"Full-tabloid invariance failed for {lam}, k={k}"
                    )

    return syts, M, W_list


def exact_snf_diag(mat):
    """Exact integer Smith Normal Form diagonal of an integer square matrix (sorted, zeros at end)."""
    n = len(mat)
    A = [list(row) for row in mat]
    k = 0
    diag = []
    while k < n:
        # Find smallest positive abs entry in A[k:, k:]
        best_val = None
        bi = bj = -1
        for i in range(k, n):
            row = A[i]
            for j in range(k, n):
                v = abs(row[j])
                if v > 0 and (best_val is None or v < best_val):
                    best_val = v
                    bi, bj = i, j
                    if v == 1:
                        break
            if best_val == 1:
                break
        if best_val is None:
            diag.extend([0] * (n - k))
            break
        if bi != k:
            A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for i in range(n):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
        if A[k][k] < 0:
            for j in range(k, n):
                A[k][j] = -A[k][j]

        changed = False
        piv = A[k][k]
        # Eliminate row k and col k, check divisibility in submatrix
        for i in range(k + 1, n):
            if A[i][k] != 0:
                q, r = divmod(A[i][k], piv)
                if q != 0:
                    for j in range(k, n):
                        A[i][j] -= q * A[k][j]
                if A[i][k] != 0:
                    changed = True
        if changed:
            continue
        for j in range(k + 1, n):
            if A[k][j] != 0:
                q, r = divmod(A[k][j], piv)
                if q != 0:
                    for i in range(k, n):
                        A[i][j] -= q * A[i][k]
                if A[k][j] != 0:
                    changed = True
        if changed:
            continue
        # Ensure piv divides every entry in submatrix
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                if A[i][j] % piv != 0:
                    for c in range(k, n):
                        A[k][c] += A[i][c]
                    changed = True
                    break
            if changed:
                break
        if changed:
            continue
        diag.append(piv)
        k += 1

    # Re-normalize divisibility chain just in case
    nz = [x for x in diag if x != 0]
    for i in range(len(nz)):
        for j in range(i + 1, len(nz)):
            g = math.gcd(nz[i], nz[j])
            l = (nz[i] * nz[j]) // g
            nz[i], nz[j] = g, l
    return tuple(sorted(nz) + [0] * diag.count(0))


def conj74_predicted_snf(syts, k):
    f = len(syts)
    occ = Counter()
    for _, row_of, col_of in syts:
        occ[(row_of[k - 1] + 1, col_of[k - 1] + 1)] += 1
    out = []
    for r in range(f, 0, -1):
        prod = 1
        for (i, j), cnt in occ.items():
            if cnt >= r:
                prod *= abs(j - i)
        out.append(prod)
    nz = sorted(x for x in out if x != 0)
    return tuple(nz + [0] * out.count(0))


def build_specht_generators(lam):
    """Build exact integer matrices for S_n generators s1=(1,2) and cyc=(1,2,...,n) on S^lam_Z."""
    n = sum(lam)
    syts = gen_syt(lam)
    f = len(syts)
    tab_idx = {t[1]: i for i, t in enumerate(syts)}
    M = [[0] * f for _ in range(f)]
    s1 = list(range(n)); s1[0], s1[1] = 1, 0
    cyc = [(i + 1) % n for i in range(n)]
    Rs = [[[0] * f for _ in range(f)], [[0] * f for _ in range(f)]]

    for i, (rows, row_of, _) in enumerate(syts):
        ncols = len(rows[0])
        cols = [[rows[r][c] - 1 for r in range(len(rows)) if c < len(rows[r])] for c in range(ncols)]
        col_perms = []
        for col in cols:
            m = len(col)
            plist = []
            for p in itertools.permutations(range(m)):
                inv = sum(1 for a in range(m) for b in range(a + 1, m) if p[a] > p[b])
                plist.append(([col[x] for x in p], -1 if (inv & 1) else 1))
            col_perms.append(plist)
        for choice in itertools.product(*col_perms):
            mp = list(range(n))
            sgn = 1
            for col, (pcol, csgn) in zip(cols, choice):
                sgn *= csgn
                for ov, nv in zip(col, pcol):
                    mp[ov] = nv
            u_list = [0] * n
            for v in range(n):
                u_list[mp[v]] = row_of[v]
            u = tuple(u_list)
            j = tab_idx.get(u)
            if j is not None:
                M[i][j] += sgn
            for gi, perm in enumerate((s1, cyc)):
                u2 = tuple(u[perm[v]] for v in range(n))
                j2 = tab_idx.get(u2)
                if j2 is not None:
                    Rs[gi][i][j2] += sgn

    Gs = []
    for Rk in Rs:
        G = [[0] * f for _ in range(f)]
        for i in range(f):
            for j in range(f - 1, -1, -1):
                val = Rk[i][j]
                for t in range(j + 1, f):
                    if M[t][j] != 0:
                        val -= G[i][t] * M[t][j]
                G[i][j] = val
        Gs.append(G)
    return Gs


def check_f2_irreducibility(G1, G2, dim):
    """Exhaustively test all 2^dim - 1 nonzero vectors in F_2^dim under G1, G2 and their transposes."""
    for label, A, B in [
        ("S^(5,2)_F2", G1, G2),
        ("(S^(5,2)_F2)^*", [list(r) for r in zip(*G1)], [list(r) for r in zip(*G2)]),
    ]:
        r1 = [sum((1 << c) for c in range(dim) if A[r][c] & 1) for r in range(dim)]
        r2 = [sum((1 << c) for c in range(dim) if B[r][c] & 1) for r in range(dim)]
        for v in range(1, 1 << dim):
            basis = []
            q = []
            x = v
            for pb, bv in basis:
                if x & pb:
                    x ^= bv
            basis.append((x & -x, x))
            q.append(v)
            qi = 0
            while qi < len(q) and len(basis) < dim:
                u = q[qi]
                qi += 1
                for mr in (r1, r2):
                    w = 0
                    for r in range(dim):
                        if (mr[r] & u).bit_count() & 1:
                            w |= 1 << r
                    x = w
                    for pb, bv in basis:
                        if x & pb:
                            x ^= bv
                    if x:
                        basis.append((x & -x, x))
                        q.append(w)
                        if len(basis) == dim:
                            break
            assert len(basis) == dim, f"{label} reducible at vector {v}"


def check_all_z2_lattices_311(W3, G1, G2):
    """Enumerate all Z_{(2)}[S_5]-invariant lattices in S^{(3,1,1)}_Q up to scaling via F_2 spins."""
    # Note: Over Z_{(2)}, every lattice L contains 2^k L0 with minimal k >= 0; dual/maximal submodule BFS.
    # Starting from L0 = I (6x6), L' invariant with [L0 : L'] = 2^c is obtained by stepping down along
    # invariant subspaces of L / 2L! Since dim=6, 2^6 - 1 = 63 nonzero vectors per lattice.
    dim = 6
    # Represent a lattice by Hermite normal form mod 2^E (enough for Z_{(2)} lattices at small depth)
    # Wait: use exact rational basis in 2-adic? Even simpler: any lattice in Q^6 scaled to lie in Z^6 with
    # content 1 has a unique HNF matrix B (upper triangular, col-basis). Dividing out 2 if all entries even.
    from fractions import Fraction

    def hnf_norm(cols):
        # Integer column vectors, remove common factor of 2, compute integer HNF (upper triangular? row HNF on transpose).
        rows = [list(c) for c in zip(*cols)]  # wait: use rows = basis vectors in Z^6
        # Compute exact row HNF of integer 6x6 matrix
        M = [list(r) for r in cols]  # M[i] is i-th lattice basis vector in Z^6
        r = 0
        for col in range(dim):
            while True:
                nz = [i for i in range(r, dim) if M[i][col] != 0]
                if not nz:
                    break
                p = min(nz, key=lambda i: abs(M[i][col]))
                M[r], M[p] = M[p], M[r]
                if M[r][col] < 0:
                    M[r] = [-x for x in M[r]]
                piv = M[r][col]
                done = True
                for i in range(r + 1, dim):
                    if M[i][col] != 0:
                        q = M[i][col] // piv
                        M[i] = [M[i][j] - q * M[r][j] for j in range(dim)]
                        if M[i][col] != 0:
                            done = False
                if done:
                    break
            for i in range(r):
                if M[i][col] != 0:
                    q = M[i][col] // M[r][col]
                    M[i] = [M[i][j] - q * M[r][j] for j in range(dim)]
            r += 1
        # Keep only 2-part by normalizing? For Z_{(2)}, factor out largest 2^k dividing all entries
        while all(x % 2 == 0 for row in M for x in row):
            M = [[x // 2 for x in row] for row in M]
        return tuple(tuple(row) for row in M)

    def mat_mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(dim)) for j in range(dim)] for i in range(dim)]

    def mat_inv_q(A):
        n = dim
        aug = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
        for c in range(n):
            piv = next(i for i in range(c, n) if aug[i][c] != 0)
            aug[c], aug[piv] = aug[piv], aug[c]
            inv = 1 / aug[c][c]
            aug[c] = [x * inv for x in aug[c]]
            for i in range(n):
                if i != c and aug[i][c] != 0:
                    f = aug[i][c]
                    aug[i] = [aug[i][j] - f * aug[c][j] for j in range(2 * n)]
        return [row[n:] for row in aug]

    # Generators act on row vectors or col vectors: W*M = R means row-vectors v -> v * W!
    # Wait: in build_specht_generators, G is right action on row vectors: e_T * g = sum G[i][j] e_{T_j}.
    # So lattice L has basis rows Lmat, invariant iff Lmat * G = G_L * Lmat (integer G_L).
    L0 = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    seen = {L0}
    q = [L0]
    qi = 0
    snfs = {}
    while qi < len(q):
        L = [list(r) for r in q[qi]]
        qi += 1
        Linv = mat_inv_q(L)
        # Compute W3 on L: L * W3 * Linv, check integer, compute SNF
        LW3 = mat_mul(L, W3)
        W_L_q = [[sum(LW3[i][k] * Linv[k][j] for k in range(dim)) for j in range(dim)] for i in range(dim)]
        W_L = [[int(x) for x in row] for row in W_L_q]
        assert all(W_L[i][j] == W_L_q[i][j] for i in range(dim) for j in range(dim))
        # 2-part of SNF of W_L
        s = exact_snf_diag(W_L)
        s2 = tuple(1 << ((x & -x).bit_length() - 1) for x in s)
        snfs[tuple(tuple(r) for r in L)] = s2

        # Compute G1, G2 on L mod 2
        LG1 = mat_mul(L, G1)
        LG2 = mat_mul(L, G2)
        G1L = [[int(sum(LG1[i][k] * Linv[k][j] for k in range(dim))) for j in range(dim)] for i in range(dim)]
        G2L = [[int(sum(LG2[i][k] * Linv[k][j] for k in range(dim))) for j in range(dim)] for i in range(dim)]
        r1 = [sum((1 << c) for c in range(dim) if G1L[r][c] & 1) for r in range(dim)]
        r2 = [sum((1 << c) for c in range(dim) if G2L[r][c] & 1) for r in range(dim)]
        # Wait: row vector action v * G1L means sum_{r} v_r * G1L[r]:
        def apply_row(mr, mask):
            out = 0
            for r in range(dim):
                if (mask >> r) & 1:
                    out ^= mr[r]
            return out

        subs = set()
        for v in range(1, 1 << dim):
            basis = []
            sq = []
            x = v
            basis.append((x & -x, x))
            sq.append(v)
            si = 0
            while si < len(sq) and len(basis) < dim:
                u = sq[si]
                si += 1
                for mr in (r1, r2):
                    w = apply_row(mr, u)
                    x = w
                    for pb, bv in basis:
                        if x & pb:
                            x ^= bv
                    if x:
                        basis.append((x & -x, x))
                        sq.append(w)
            if 0 < len(basis) < dim:
                # Build new sublattice: vectors in sub + 2 * (complement basis)
                # Echelonize basis
                rows = [bv for _, bv in basis]
                rk = 0
                for col in range(dim):
                    p = next((i for i in range(rk, len(rows)) if (rows[i] >> col) & 1), -1)
                    if p < 0:
                        continue
                    rows[rk], rows[p] = rows[p], rows[rk]
                    for i in range(len(rows)):
                        if i != rk and ((rows[i] >> col) & 1):
                            rows[i] ^= rows[rk]
                    rk += 1
                subs.add(tuple(sorted(rows)))

        for sub in subs:
            # Build sublattice rows in Z^6: sub vectors in L + 2 * remaining basis vectors of L
            piv_cols = set()
            sub_vecs = []
            for mask in sub:
                vec = [0] * dim
                first = -1
                for r in range(dim):
                    if (mask >> r) & 1:
                        if first < 0:
                            first = r
                        for c in range(dim):
                            vec[c] += L[r][c]
                # pivot column in RREF
                for c in range(dim):
                    if (mask >> c) & 1:
                        piv_cols.add(c)
                        break
                sub_vecs.append(vec)
            for r in range(dim):
                if r not in piv_cols:
                    sub_vecs.append([2 * x for x in L[r]])
            L_new = hnf_norm(sub_vecs)
            if L_new not in seen:
                seen.add(L_new)
                q.append(L_new)

    assert len(seen) == 3, f"Expected 3 Z_(2)[S_5]-lattices in S^(3,1,1), got {len(seen)}"
    for lat, s2 in snfs.items():
        assert s2 == (1, 1, 1, 1, 2, 2), f"Unexpected 2-SNF {s2} on lattice"
    return len(seen)


def run_verification(corrupt_mode=None):
    t0 = time.time()

    # 1. Calibration n=2, 3, 4
    cal_pairs = 0
    for n in (2, 3, 4):
        for lam in gen_partitions(n):
            syts, _, W_list = build_specht_actions(lam)
            for k in range(2, n + 1):
                cal_pairs += 1
                pred = conj74_predicted_snf(syts, k)
                actual = exact_snf_diag(W_list[k])
                assert actual == pred, f"Calibration failure at n={n}, lam={lam}, k={k}: {actual} vs {pred}"
    print(f"[PASS] Calibration n=2..4: {cal_pairs} pairs, 0 mismatches")

    # 2. Stanley's explicit paper example W_{(5,1),5} ~ (1,1,3,3,12)
    syts_51, _, W_51 = build_specht_actions((5, 1))
    snf_51_5 = exact_snf_diag(W_51[5])
    assert snf_51_5 == (1, 1, 3, 3, 12) == conj74_predicted_snf(syts_51, 5)
    print(f"[PASS] Stanley paper example W_{{(5,1),5}} SNF = {snf_51_5}")

    # 3. Full n=5 sweep (28 pairs, 2 mismatches) + (3,1,1) k=3 minimal counterexample
    n5_mismatches = []
    n5_pairs = 0
    for lam in gen_partitions(5):
        cs = (corrupt_mode == "bad_sign" and lam == (3, 1, 1))
        syts, _, W_list = build_specht_actions(lam, corrupt_sign=cs)
        for k in range(2, 6):
            n5_pairs += 1
            W = [list(r) for r in W_list[k]]
            if corrupt_mode == "perturb_w" and lam == (3, 1, 1) and k == 3:
                W[0][0] += 1
            pred = conj74_predicted_snf(syts, k)
            actual = exact_snf_diag(W)
            if corrupt_mode == "forged_conj74" and lam == (3, 1, 1) and k == 3:
                actual = pred
            if actual != pred:
                n5_mismatches.append((lam, k, pred, actual))
    assert n5_pairs == 28
    assert len(n5_mismatches) == 2, f"Expected 2 mismatches at n=5, got {n5_mismatches}"
    assert n5_mismatches[0][0] == (3, 1, 1) and n5_mismatches[0][1] == 3
    assert n5_mismatches[0][2] == (1, 1, 1, 1, 1, 4)
    assert n5_mismatches[0][3] == (1, 1, 1, 1, 2, 2)
    print(f"[PASS] n=5 full sweep: {len(n5_mismatches)}/{n5_pairs} Conj. 7.4 mismatches; minimal (3,1,1) k=3: actual={n5_mismatches[0][3]} != pred={n5_mismatches[0][2]}")

    # 4. Lattice-independence at (3,1,1)
    _, _, W_311 = build_specht_actions((3, 1, 1))
    G1_311, G2_311 = build_specht_generators((3, 1, 1))
    n_lat = check_all_z2_lattices_311(W_311[3], G1_311, G2_311)
    print(f"[PASS] S^{{(3,1,1)}}_Q exhaustive Z_(2)[S_5]-lattice BFS: {n_lat} invariant lattices, ALL give 2-SNF (1,1,1,1,2,2)")

    # 5. Full n=6 sweep (55 pairs, 5 mismatches)
    n6_mismatches = 0
    n6_pairs = 0
    for lam in gen_partitions(6):
        syts, _, W_list = build_specht_actions(lam)
        for k in range(2, 7):
            n6_pairs += 1
            if exact_snf_diag(W_list[k]) != conj74_predicted_snf(syts, k):
                n6_mismatches += 1
    assert n6_pairs == 55 and n6_mismatches == 5, f"n=6 mismatches {n6_mismatches}/{n6_pairs}"
    print(f"[PASS] n=6 full sweep: {n6_mismatches}/{n6_pairs} Conj. 7.4 mismatches")

    # 6. Minimal odd-prime counterexample at n=7: lam=(4,1,1,1), k=7
    syts_4111, _, W_4111 = build_specht_actions((4, 1, 1, 1))
    pred_4111 = conj74_predicted_snf(syts_4111, 7)
    actual_4111 = exact_snf_diag(W_4111[7])
    assert pred_4111 == (1,) * 10 + (9,) * 10
    assert actual_4111 == (1,) * 6 + (3,) * 8 + (9,) * 6
    print(f"[PASS] Odd-prime counterexample n=7 (4,1,1,1) k=7: actual=(1^6,3^8,9^6) != pred=(1^10,9^10)")

    # 7. Refutation of Stanley's weaker remark at n=7: lam=(5,2), k=7 and transpose (2,2,1,1,1), k=7
    for lam, k_test, exp_eig in [
        ((5, 2), 7, 4),
        ((2, 2, 1, 1, 1), 7, -4),
    ]:
        syts, _, W_list = build_specht_actions(lam)
        k_use = 6 if (corrupt_mode == "wrong_k" and lam == (5, 2)) else k_test
        # Verify minimal polynomial W * (W - exp_eig * I) == 0 so all eigenvalues in {0, exp_eig}
        f = len(syts)
        W = W_list[k_use]
        W2 = [[sum(W[i][t] * W[t][j] for t in range(f)) for j in range(f)] for i in range(f)]
        for i in range(f):
            for j in range(f):
                assert W2[i][j] == exp_eig * W[i][j], f"W^2 != {exp_eig}*W for {lam}, k={k_use}"
        snf = exact_snf_diag(W)
        assert snf == (1, 1, 1, 1, 2, 4, 4, 4, 4, 0, 0, 0, 0, 0), f"Unexpected SNF {snf}"
        # Since every nonzero eigenvalue equals exp_eig (+-4 = +-2^2), any subset product has even v_2,
        # whereas snf[4] = 2 has v_2 = 1.
        assert 2 in snf
    print(f"[PASS] Weaker remark refutation n=7 (5,2) k=7 & (2,2,1,1,1) k=7: eigenvalues in {{0, +-4}}, SNF=(1^4,2,4^4,0^5)")

    # 8. Exhaustive F_2[S_7] irreducibility of S^{(5,2)}_{F_2} and its dual (proves unique Z_(2)-lattice)
    G1_52, G2_52 = build_specht_generators((5, 2))
    if corrupt_mode == "break_f2_irred":
        # Zero out a row of G1_52 and G2_52 mod 2 so e_0 spans a 1D subspace
        G1_52[0] = [0] * 14; G2_52[0] = [0] * 14
        for i in range(1, 14):
            G1_52[i][0] = 0; G2_52[i][0] = 0
    check_f2_irreducibility(G1_52, G2_52, 14)
    print(f"[PASS] S^{{(5,2)}}_{{F_2}} & dual irreducibility verified across all 2^14-1 = 16,383 nonzero vectors")

    elapsed = time.time() - t0
    print(f"ALL CHECKS PASSED in {elapsed:.2f}s")


def run_negative_controls():
    controls = [
        ("bad_sign", "Unsigned column stabilizer (wrong Specht module)"),
        ("perturb_w", "Perturbed entry W[0][0] += 1"),
        ("forged_conj74", "Forged Conj. 7.4 SNF (1,1,1,1,1,4) on (3,1,1) k=3"),
        ("wrong_k", "Wrong Jucys-Murphy index k=6 instead of k=7 on (5,2)"),
        ("break_f2_irred", "Reducible F_2[S_7] action breaks unique lattice check"),
    ]
    for mode, desc in controls:
        try:
            run_verification(corrupt_mode=mode)
        except AssertionError as e:
            print(f"[PASS NC:{mode}] Correctly rejected ({desc}): {e}")
        else:
            raise RuntimeError(f"Negative control {mode} unexpectedly passed!")
    print(f"ALL {len(controls)} NEGATIVE CONTROLS PASSED")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-controls", action="store_true")
    args = ap.parse_args()
    run_verification()
    if args.negative_controls:
        run_negative_controls()
