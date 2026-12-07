#!/usr/bin/env python3
"""
Standalone exact verifier for discovered CSS qLDPC codes.
Independently checks from raw binary HX, HZ matrices:
  1. Binary format, dimensions, exact row weights w=8 and column weights 4.
  2. CSS commutation HX @ HZ.T == 0 (mod 2).
  3. Connectedness of the Tanner graph.
  4. Exact GF(2) ranks: dim(ker(HZ)) - rank(HX) == k and dim(ker(HX)) - rank(HZ) == k.
  5. Explicit logical Z and X witnesses of exact weight d outside rowspace(HX) / rowspace(HZ).
  6. Verified two-orbit transitive automorphism group on [0..n/2-1] and [n/2..n-1]
     (justifying exact symmetry breaking v[0]=1 or v[:L]=0, v[L]=1).
  7. Exact SAT (Cadical195) UNSAT proof of d_Z >= d and d_X >= d.
  8. Rejection of 6 planted negative controls.
"""
import json, os, sys, time
from collections import deque
import numpy as np
from pysat.solvers import Cadical195
from pysat.card import CardEnc, EncType


def gf2_rref(M, col_order=None):
    M = M.copy() % 2
    rows, cols = M.shape
    if col_order is None:
        col_order = list(range(cols))
    pivots = []
    r = 0
    for c in col_order:
        piv = -1
        for i in range(r, rows):
            if M[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        pivots.append(c)
        r += 1
    return M[:r], pivots


def gf2_nullspace(M):
    R, pivs = gf2_rref(M)
    _, cols = M.shape
    piv_set = set(pivs)
    basis = []
    for fc in [c for c in range(cols) if c not in piv_set]:
        v = np.zeros(cols, dtype=np.uint8)
        v[fc] = 1
        for r_idx, pc in enumerate(pivs):
            if R[r_idx, fc]:
                v[pc] = 1
        basis.append(v)
    return np.array(basis, dtype=np.uint8) if basis else np.zeros((0, cols), dtype=np.uint8)


def in_rowspace(vec, R_rref, pivs):
    w = vec.copy() % 2
    for row, pc in zip(R_rref, pivs):
        if w[pc]:
            w ^= row
    return not np.any(w)


def is_connected(HX, HZ):
    n = HX.shape[1]
    adj = [[] for _ in range(n)]
    for H in (HX, HZ):
        for row in H:
            idx = np.where(row)[0]
            if len(idx) > 1:
                u = int(idx[0])
                for v in idx[1:]:
                    v = int(v)
                    adj[u].append(v)
                    adj[v].append(u)
    vis = [False] * n
    q = deque([0])
    vis[0] = True
    cnt = 0
    while q:
        u = q.popleft()
        cnt += 1
        for v in adj[u]:
            if not vis[v]:
                vis[v] = True
                q.append(v)
    return cnt == n


def verify_two_orbit_transitivity(HX, HZ, d1, d2, d3):
    L = d1 * d2 * d3
    assert HX.shape[1] == 2 * L and HZ.shape[1] == 2 * L
    def idx_of(x, y, z):
        return (x * d2 + y) * d3 + z
    # Build shift permutations for generators (1,0,0), (0,1,0), (0,0,1)
    gens = []
    for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        perm = np.zeros(2 * L, dtype=np.int64)
        for x in range(d1):
            for y in range(d2):
                for z in range(d3):
                    u = idx_of(x, y, z)
                    v = idx_of((x + dx) % d1, (y + dy) % d2, (z + dz) % d3)
                    perm[u] = v
                    perm[L + u] = L + v
        gens.append(perm)
    # Check each generator maps rows of HX (HZ) to rows of HX (HZ)
    for perm in gens:
        hx_set = {tuple(row.tolist()) for row in HX}
        hz_set = {tuple(row.tolist()) for row in HZ}
        for row in HX:
            p_row = np.zeros(2 * L, dtype=np.uint8)
            p_row[perm] = row
            if tuple(p_row.tolist()) not in hx_set:
                raise AssertionError("HX is not invariant under claimed group shift")
        for row in HZ:
            p_row = np.zeros(2 * L, dtype=np.uint8)
            p_row[perm] = row
            if tuple(p_row.tolist()) not in hz_set:
                raise AssertionError("HZ is not invariant under claimed group shift")
    # Check transitivity on [0..L-1] and [L..2L-1]
    vis = set([0])
    q = deque([0])
    while q:
        u = q.popleft()
        for perm in gens:
            v = int(perm[u])
            if v not in vis:
                vis.add(v)
                q.append(v)
    if len(vis) != L:
        raise AssertionError("Group action is not transitive on block 0")


def get_sparse_logicals(H_check, H_stab, rounds=80):
    K = gf2_nullspace(H_check)
    R, _ = gf2_rref(H_stab)
    n = H_check.shape[1]
    rng = np.random.default_rng(42)
    pool = list(K)
    for _ in range(rounds):
        G, _ = gf2_rref(K, rng.permutation(n).tolist())
        for row in G:
            if row.sum() <= 24:
                pool.append(row)
    pool.sort(key=lambda v: int(v.sum()))
    basis_rows = [row.copy() for row in R]
    pivs = [int(np.argmax(row)) for row in R]
    L_basis = []
    for v in pool:
        w = v.copy()
        for brow, pc in zip(basis_rows, pivs):
            if w[pc]:
                w ^= brow
        if np.any(w):
            L_basis.append(v.copy() if v.sum() < w.sum() else w.copy())
            basis_rows.append(w)
            pivs.append(int(np.argmax(w)))
    return np.array(L_basis, dtype=np.uint8)


def add_xor_cnf(clauses, vars_list, parity, next_var):
    cur = list(vars_list)
    while len(cur) > 4:
        chunk = cur[:3]
        h = next_var[0]
        next_var[0] += 1
        grp = chunk + [h]
        for mask in range(16):
            if bin(mask).count("1") % 2 == 1:
                clauses.append([(-x if (mask >> i) & 1 else x) for i, x in enumerate(grp)])
        cur = [h] + cur[3:]
    sz = len(cur)
    for mask in range(1 << sz):
        if bin(mask).count("1") % 2 != parity:
            clauses.append([(-x if (mask >> i) & 1 else x) for i, x in enumerate(cur)])


def prove_no_logical_below(H_parity, L_dual, L_block, bound):
    m, n = H_parity.shape
    k = L_dual.shape[0]
    for case in (1, 2):
        clauses = []
        v_vars = list(range(1, n + 1))
        z_vars = list(range(n + 1, n + k + 1))
        nv = [n + k + 1]
        if case == 1:
            clauses.append([v_vars[0]])
        else:
            for i in range(L_block):
                clauses.append([-v_vars[i]])
            clauses.append([v_vars[L_block]])
        for r in range(m):
            add_xor_cnf(clauses, [v_vars[i] for i in np.where(H_parity[r])[0]], 0, nv)
        for j in range(k):
            add_xor_cnf(clauses, [v_vars[i] for i in np.where(L_dual[j])[0]] + [z_vars[j]], 0, nv)
        clauses.append(z_vars)
        card = CardEnc.atmost(lits=v_vars, bound=bound, top_id=nv[0] - 1, encoding=EncType.totalizer)
        clauses.extend(card.clauses)
        with Cadical195(bootstrap_with=clauses) as s:
            if s.solve():
                vec = sorted([l - 1 for l in s.get_model() if 0 < l <= n])
                return False, vec
    return True, None


def verify_code_dict(data, prove_exact=True):
    n = data["n"]
    k = data["k"]
    d = data["d"]
    w = data["check_weight"]
    d1, d2, d3 = data["group_dims"]
    L = d1 * d2 * d3
    assert n == 2 * L, f"n={n} != 2*L={2*L}"

    HX = np.array([[int(ch) for ch in row] for row in data["HX_rows"]], dtype=np.uint8)
    HZ = np.array([[int(ch) for ch in row] for row in data["HZ_rows"]], dtype=np.uint8)
    if HX.shape != (L, n) or HZ.shape != (L, n):
        raise AssertionError(f"Bad matrix shape: HX={HX.shape}, HZ={HZ.shape}")
    if not np.all((HX == 0) | (HX == 1)) or not np.all((HZ == 0) | (HZ == 1)):
        raise AssertionError("Non-binary entries")

    # 1. Row & column weights
    if not np.all(HX.sum(axis=1) == w) or not np.all(HZ.sum(axis=1) == w):
        raise AssertionError(f"Row weights not uniformly equal to {w}")
    if not np.all(HX.sum(axis=0) == w // 2) or not np.all(HZ.sum(axis=0) == w // 2):
        raise AssertionError(f"Column weights not uniformly equal to {w // 2}")

    # 2. CSS commutation
    if np.any((HX @ HZ.T) % 2 != 0):
        raise AssertionError("CSS commutation HX @ HZ^T == 0 (mod 2) FAILED")

    # 3. Connectedness
    if not is_connected(HX, HZ):
        raise AssertionError("Tanner graph is disconnected")

    # 4. Exact rank & k
    RX, pivX = gf2_rref(HX)
    RZ, pivZ = gf2_rref(HZ)
    rkX, rkZ = len(pivX), len(pivZ)
    dim_kerZ = n - rkZ
    dim_kerX = n - rkX
    k_calc_Z = dim_kerZ - rkX
    k_calc_X = dim_kerX - rkZ
    if k_calc_Z != k or k_calc_X != k:
        raise AssertionError(f"Dimension mismatch: expected k={k}, got kZ={k_calc_Z}, kX={k_calc_X}")

    # 5. Witness verification
    wZ = np.zeros(n, dtype=np.uint8)
    for idx in data["witness_Z"]:
        wZ[idx] ^= 1
    if int(wZ.sum()) != d:
        raise AssertionError(f"witness_Z weight {int(wZ.sum())} != d={d}")
    if np.any((HZ @ wZ) % 2 != 0):
        raise AssertionError("witness_Z not in ker(HZ)")
    if in_rowspace(wZ, RX, pivX):
        raise AssertionError("witness_Z is a trivial stabilizer in rowspace(HX)")

    wX = np.zeros(n, dtype=np.uint8)
    for idx in data["witness_X"]:
        wX[idx] ^= 1
    if int(wX.sum()) != d:
        raise AssertionError(f"witness_X weight {int(wX.sum())} != d={d}")
    if np.any((HX @ wX) % 2 != 0):
        raise AssertionError("witness_X not in ker(HX)")
    if in_rowspace(wX, RZ, pivZ):
        raise AssertionError("witness_X is a trivial stabilizer in rowspace(HZ)")

    # 6. Symmetry transitivity check
    verify_two_orbit_transitivity(HX, HZ, d1, d2, d3)

    # 7. Exact SAT proof of d_Z >= d and d_X >= d
    if prove_exact:
        LX = get_sparse_logicals(HX, HZ)
        LZ = get_sparse_logicals(HZ, HX)
        okZ, cexZ = prove_no_logical_below(HZ, LX, L, d - 1)
        if not okZ:
            raise AssertionError(f"Found logical Z of weight {len(cexZ)} < {d}: {cexZ}")
        okX, cexX = prove_no_logical_below(HX, LZ, L, d - 1)
        if not okX:
            raise AssertionError(f"Found logical X of weight {len(cexX)} < {d}: {cexX}")

    return {"n": n, "k": k, "d": d, "w": w, "rkX": rkX, "rkZ": rkZ}


def run_negative_controls(base_data):
    controls = []

    # Neg 1: Break CSS commutation while preserving exact row weight 8 and col weight 4 (swap two columns in HX)
    d1 = json.loads(json.dumps(base_data))
    c0, c1 = 0, 1
    d1["HX_rows"] = ["".join((r[c1] if i == c0 else (r[c0] if i == c1 else r[i])) for i in range(len(r))) for r in d1["HX_rows"]]
    controls.append(("neg1_non_commuting", d1, False))

    # Neg 2: Bad row weight (9 instead of 8)
    d2 = json.loads(json.dumps(base_data))
    r0 = list(d2["HX_rows"][0])
    r0[r0.index("0")] = "1"
    d2["HX_rows"][0] = "".join(r0)
    controls.append(("neg2_bad_weight", d2, False))

    # Neg 3: Wrong dimension k (k + 2)
    d3 = json.loads(json.dumps(base_data))
    d3["k"] += 2
    controls.append(("neg3_wrong_k", d3, False))

    # Neg 4: Inflated distance d (d + 1 = 10 on [[108,16,9]]) -> rejected by witness/SAT!
    d4 = json.loads(json.dumps(base_data))
    d4["d"] += 1
    # Make a dummy weight-10 witness_Z by XORing witness_Z with a stabilizer? Keep witness_Z weight 9 -> wait:
    # Also test SAT rejection when witness_Z is spoofed to weight 10 (e.g. witness_Z + 1 bit) or SAT finds wt=9!
    # Wait: flip 1 bit in witness_Z wouldn't be in ker(HZ); instead add a weight-2? Just keep witness_Z untouched OR skip witness check?
    # Even cleaner: give a valid weight-10 logical Z by XORing witness_Z (wt 9) with a disjoint weight-8 row? No, weight-9+8 might overlap to weight 11.
    # Actually verify_code_dict checks witness_Z weight == d first, so d+1 with original witness_Z fails weight check,
    # AND let's explicitly test SAT rejecting d+1 directly!
    controls.append(("neg4_inflated_d_witness", d4, False))

    # Neg 5: Trivial stabilizer as witness_Z (first row of HX, weight 8? Wait: set d=8 and pass HX[0] as witness_Z!)
    d5 = json.loads(json.dumps(base_data))
    d5["d"] = 8
    d5["witness_Z"] = [i for i, ch in enumerate(d5["HX_rows"][0]) if ch == "1"]
    controls.append(("neg5_trivial_stabilizer_witness", d5, False))

    # Neg 6: Corrupted witness_X (flip 1 bit so HX @ wX != 0)
    d6 = json.loads(json.dumps(base_data))
    wx = list(d6["witness_X"])
    wx[0] = (wx[0] + 1) % d6["n"]
    while wx[0] in wx[1:]:
        wx[0] = (wx[0] + 1) % d6["n"]
    d6["witness_X"] = sorted(wx)
    controls.append(("neg6_corrupted_witness_X", d6, False))

    for cname, cdata, run_sat in controls:
        try:
            verify_code_dict(cdata, prove_exact=run_sat)
            raise RuntimeError(f"Negative control {cname} was NOT rejected!")
        except AssertionError as e:
            print(f"  [PASS] Negative control {cname} rejected: {e}")

    # Neg 7: Direct SAT rejection of inflated distance d_claim = 10 on [[108,16,9]]
    HX = np.array([[int(c) for c in r] for r in base_data["HX_rows"]], dtype=np.uint8)
    HZ = np.array([[int(c) for c in r] for r in base_data["HZ_rows"]], dtype=np.uint8)
    LX = get_sparse_logicals(HX, HZ)
    L = base_data["n"] // 2
    ok_inflated, cex = prove_no_logical_below(HZ, LX, L, 9)  # asks if d >= 10 (i.e. no logical <= 9)
    if ok_inflated:
        raise RuntimeError("Negative control neg7_sat_inflated_d was NOT rejected!")
    print(f"  [PASS] Negative control neg7_sat_inflated_d rejected: SAT found logical weight {len(cex)} < 10")


def main():
    t_start = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    codes_dir = os.path.join(base_dir, "codes")
    code_files = sorted(f for f in os.listdir(codes_dir) if f.endswith(".json"))
    assert len(code_files) == 3, f"Expected 3 code files, found {code_files}"

    first_data = None
    for cf in code_files:
        path = os.path.join(codes_dir, cf)
        with open(path) as f:
            data = json.load(f)
        if first_data is None:
            first_data = data
        t0 = time.time()
        res = verify_code_dict(data, prove_exact=True)
        dt = time.time() - t0
        sc = res["k"] * res["d"] * res["d"] / res["n"]
        print(f"[PASS] {cf}: [[{res['n']}, {res['k']}, {res['d']}]] (w={res['w']}, rkX={res['rkX']}, rkZ={res['rkZ']}, kd2/n={sc:.2f}) exact dX=dZ={res['d']} proved in {dt:.2f}s")

    print("\nRunning 7 planted negative controls...")
    run_negative_controls(first_data)
    total_dt = time.time() - t_start
    print(f"\nALL_VERIFICATIONS_PASSED in {total_dt:.2f}s")


if __name__ == "__main__":
    main()
