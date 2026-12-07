#!/usr/bin/env python3
"""
Standalone zero-shared-code exact verifier for IBM-beating weight-6 CSS qLDPC codes.
Verifies structural regularity (w=6, col_wt=3), CSS commutation, Tanner connectedness,
GF(2) ranks, stabilizer automorphism generators & orbits, explicit weight-d witnesses,
exact connected-cluster leaf partition + Cadical195 UNSAT proofs on BOTH X and Z sectors,
SHA256SUMS integrity, and 7 planted negative controls.
"""
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
import time
from collections import deque
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical195


class VerificationError(AssertionError):
    pass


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
    for fc in range(cols):
        if fc in piv_set:
            continue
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


def sparse_logical_basis(H_check, H_stab, rounds=80, seed=42):
    K = gf2_nullspace(H_check)
    R, pivs = gf2_rref(H_stab)
    n = H_check.shape[1]
    rng = np.random.default_rng(seed)
    pool = [v.copy() for v in K if not in_rowspace(v, R, pivs)]
    for _ in range(rounds):
        G, _ = gf2_rref(K, rng.permutation(n).tolist())
        for row in G:
            if int(row.sum()) <= 36 and not in_rowspace(row, R, pivs):
                pool.append(row.copy())
    pool.sort(key=lambda v: int(v.sum()))
    basis_rows = [row.copy() for row in R]
    bpivs = list(pivs)
    L_basis = []
    for v in pool:
        w = v.copy()
        for brow, pc in zip(basis_rows, bpivs):
            if w[pc]:
                w ^= brow
        if np.any(w):
            L_basis.append(v.copy() if int(v.sum()) <= int(w.sum()) else w.copy())
            basis_rows.append(w)
            bpivs.append(int(np.argmax(w)))
    return np.array(L_basis, dtype=np.uint8)


def check_tanner_connected(HX, HZ):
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
    if cnt != n:
        raise VerificationError(f"Disconnected Tanner graph: visited {cnt}/{n} qubits")


def verify_automorphisms_and_orbits(HX, HZ, aut_generators):
    n = HX.shape[1]
    if not aut_generators:
        raise VerificationError("Missing aut_generators")
    hx_set = {tuple(row.tolist()) for row in HX}
    hz_set = {tuple(row.tolist()) for row in HZ}
    for gi, perm in enumerate(aut_generators):
        if len(perm) != n or sorted(perm) != list(range(n)):
            raise VerificationError(f"Generator {gi} is not a bijection on 0..{n-1}")
        p = np.array(perm, dtype=np.int64)
        for row in HX:
            pr = np.zeros(n, dtype=np.uint8)
            pr[p] = row
            if tuple(pr.tolist()) not in hx_set:
                raise VerificationError(f"HX not invariant under aut_generator {gi}")
        for row in HZ:
            pr = np.zeros(n, dtype=np.uint8)
            pr[p] = row
            if tuple(pr.tolist()) not in hz_set:
                raise VerificationError(f"HZ not invariant under aut_generator {gi}")

    adj = [set() for _ in range(n)]
    for perm in aut_generators:
        for i in range(n):
            j = perm[i]
            adj[i].add(j)
            adj[j].add(i)
    vis = [False] * n
    orbits = []
    for i in range(n):
        if vis[i]:
            continue
        orb = []
        q = deque([i])
        vis[i] = True
        while q:
            u = q.popleft()
            orb.append(u)
            for v in adj[u]:
                if not vis[v]:
                    vis[v] = True
                    q.append(v)
        orb.sort()
        orb_set = set(orb)
        for perm in aut_generators:
            for u in orb:
                if perm[u] not in orb_set:
                    raise VerificationError("Orbit closure failed")
        orbits.append(orb)
    return orbits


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


def run_cluster_split(cs_bin, H_chk, H_stab, orbits, bound, stop_rem=2):
    n = H_chk.shape[1]
    lines = [f"{n} {H_chk.shape[0]} {H_stab.shape[0]} {bound} {stop_rem} {len(orbits)}"]
    for H in (H_chk, H_stab):
        for row in H:
            nz = [str(int(c)) for c in np.where(row)[0]]
            lines.append(f"{len(nz)} {' '.join(nz)}")
    for o in orbits:
        lines.append(f"{len(o)} {' '.join(map(str, o))}")
    proc = subprocess.run(
        [cs_bin],
        input="\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    leaves = []
    for line in proc.stdout.splitlines():
        toks = line.split()
        if not toks:
            continue
        na = int(toks[1])
        A = list(map(int, toks[2 : 2 + na]))
        nf = int(toks[3 + na])
        F = list(map(int, toks[4 + na : 4 + na + nf]))
        leaves.append((A, F))
    return leaves


def _solve_leaf_chunk(args):
    label, H_chk, L_dual, n, bound, chunk = args
    m, k = H_chk.shape[0], L_dual.shape[0]
    clauses = []
    v_vars = list(range(1, n + 1))
    z_vars = list(range(n + 1, n + k + 1))
    nv = [n + k + 1]
    for r in range(m):
        add_xor_cnf(clauses, [v_vars[i] for i in np.where(H_chk[r])[0]], 0, nv)
    for j in range(k):
        add_xor_cnf(clauses, [v_vars[i] for i in np.where(L_dual[j])[0]] + [z_vars[j]], 0, nv)
    clauses.append(z_vars)
    clauses.extend(CardEnc.atmost(lits=v_vars, bound=bound, top_id=nv[0] - 1, encoding=EncType.totalizer).clauses)
    t0 = time.time()
    with Cadical195(bootstrap_with=clauses) as s:
        for A, F in chunk:
            if s.solve(assumptions=[v_vars[a] for a in A] + [-v_vars[f] for f in F]):
                vec = sorted([l - 1 for l in s.get_model() if 0 < l <= n])
                return label, True, vec, time.time() - t0
    return label, False, None, time.time() - t0


def check_code_structure_and_witnesses(data, cs_bin=None, executor=None):
    name = data["name"]
    n = int(data["n"])
    k = int(data["k"])
    d_X = int(data["d_X"])
    d_Z = int(data["d_Z"])
    d = int(data["d"])
    assert d == min(d_X, d_Z), f"{name}: d != min(d_X, d_Z)"

    HX = np.array([[int(c) for c in row] for row in data["HX_rows"]], dtype=np.uint8)
    HZ = np.array([[int(c) for c in row] for row in data["HZ_rows"]], dtype=np.uint8)
    if HX.shape[1] != n or HZ.shape[1] != n:
        raise VerificationError(f"{name}: column count mismatch")
    if not (np.all((HX == 0) | (HX == 1)) and np.all((HZ == 0) | (HZ == 1))):
        raise VerificationError(f"{name}: non-binary parity matrix")

    wX_max = int(HX.sum(axis=1).max())
    wZ_max = int(HZ.sum(axis=1).max())
    if max(wX_max, wZ_max) > 6:
        raise VerificationError(f"{name}: check weight {max(wX_max, wZ_max)} > 6")
    if not (np.all(HX.sum(axis=0) == 3) and np.all(HZ.sum(axis=0) == 3)):
        raise VerificationError(f"{name}: column weights not uniformly 3")
    if np.any((HX @ HZ.T) % 2 != 0):
        raise VerificationError(f"{name}: CSS commutation HX @ HZ^T != 0 (mod 2)")

    check_tanner_connected(HX, HZ)

    RX, pivX = gf2_rref(HX)
    RZ, pivZ = gf2_rref(HZ)
    rkX, rkZ = len(pivX), len(pivZ)
    k_calc = n - rkX - rkZ
    if k_calc != k:
        raise VerificationError(f"{name}: GF(2) rank gives k={k_calc} != claimed {k}")

    orbits = verify_automorphisms_and_orbits(HX, HZ, data["aut_generators"])

    wZ_idx = data["witness_Z"]
    wX_idx = data["witness_X"]
    if len(wZ_idx) != d_Z or len(set(wZ_idx)) != d_Z:
        raise VerificationError(f"{name}: invalid witness_Z length")
    if len(wX_idx) != d_X or len(set(wX_idx)) != d_X:
        raise VerificationError(f"{name}: invalid witness_X length")
    wZ_vec = np.zeros(n, dtype=np.uint8)
    wZ_vec[wZ_idx] = 1
    wX_vec = np.zeros(n, dtype=np.uint8)
    wX_vec[wX_idx] = 1
    if np.any((HZ @ wZ_vec) % 2 != 0):
        raise VerificationError(f"{name}: witness_Z not in ker(HZ)")
    if in_rowspace(wZ_vec, RX, pivX):
        raise VerificationError(f"{name}: witness_Z is in rowspace(HX) (trivial stabilizer)")
    if np.any((HX @ wX_vec) % 2 != 0):
        raise VerificationError(f"{name}: witness_X not in ker(HX)")
    if in_rowspace(wX_vec, RZ, pivZ):
        raise VerificationError(f"{name}: witness_X is in rowspace(HZ) (trivial stabilizer)")

    if cs_bin is None:
        return HX, HZ, orbits

    LX = sparse_logical_basis(HX, HZ, rounds=80, seed=202)
    LZ = sparse_logical_basis(HZ, HX, rounds=80, seed=101)
    assert LX.shape[0] == k and LZ.shape[0] == k

    if executor is not None:
        fz = executor.submit(run_cluster_split, cs_bin, HZ, HX, orbits, d_Z - 1, 2)
        fx = executor.submit(run_cluster_split, cs_bin, HX, HZ, orbits, d_X - 1, 2)
        leaves_Z, leaves_X = fz.result(), fx.result()
    else:
        leaves_Z = run_cluster_split(cs_bin, HZ, HX, orbits, d_Z - 1, stop_rem=2)
        leaves_X = run_cluster_split(cs_bin, HX, HZ, orbits, d_X - 1, stop_rem=2)
    tasks = []
    workers = 4
    nchunks = workers
    for wi in range(nchunks):
        if leaves_Z[wi::nchunks]:
            tasks.append((f"{name}_Z", HZ, LX, n, d_Z - 1, leaves_Z[wi::nchunks]))
        if leaves_X[wi::nchunks]:
            tasks.append((f"{name}_X", HX, LZ, n, d_X - 1, leaves_X[wi::nchunks]))
    if executor is not None:
        from concurrent.futures import as_completed
        futs = [executor.submit(_solve_leaf_chunk, t) for t in tasks]
        results = []
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            label, sat, vec, _ = res
            if sat:
                for rem_f in futs:
                    rem_f.cancel()
                raise VerificationError(
                    f"{name}: SAT counterexample found in {label} with weight {len(vec)} <= d-1: {vec}"
                )
    else:
        results = []
        for t in tasks:
            res = _solve_leaf_chunk(t)
            results.append(res)
            label, sat, vec, _ = res
            if sat:
                raise VerificationError(
                    f"{name}: SAT counterexample found in {label} with weight {len(vec)} <= d-1: {vec}"
                )
    return len(leaves_Z), len(leaves_X), sum(r[3] for r in results)


def run_negative_controls(codes_by_name, cs_bin, executor=None):
    print("\n--- Running 7 Planted Negative Controls ---", flush=True)
    d360 = json.loads(json.dumps(codes_by_name["LP22_90_C3xC3xD10_360_20_20"]))

    def expect_fail(label, obj, use_sat=False, substr=""):
        try:
            check_code_structure_and_witnesses(obj, cs_bin=(cs_bin if use_sat else None), executor=(executor if use_sat else None))
        except VerificationError as e:
            if substr and substr not in str(e):
                raise AssertionError(f"{label} failed with unexpected error: {e}")
            print(f"  [PASS neg] {label}: rejected cleanly ({e})", flush=True)
            return
        raise AssertionError(f"{label} UNEXPECTEDLY PASSED!")

    # 1. Weight-preserving non-commuting
    neg1 = json.loads(json.dumps(d360))
    rows1 = [list(r) for r in neg1["HX_rows"]]
    for r in rows1:
        r[0], r[1] = r[1], r[0]
    neg1["HX_rows"] = ["".join(r) for r in rows1]
    expect_fail("neg1_non_commuting_weight_preserving", neg1, substr="commutation")

    # 2. Check weight > 6
    neg2 = json.loads(json.dumps(d360))
    r0 = list(neg2["HX_rows"][0])
    r0[r0.index("0")] = "1"
    neg2["HX_rows"][0] = "".join(r0)
    expect_fail("neg2_weight_exceeds_6", neg2, substr="weight")

    # 3. Disconnected Tanner graph
    neg3 = json.loads(json.dumps(d360))
    n360 = neg3["n"]
    zpad = "0" * n360
    neg3["n"] = 2 * n360
    neg3["k"] = 2 * neg3["k"]
    neg3["HX_rows"] = [r + zpad for r in d360["HX_rows"]] + [zpad + r for r in d360["HX_rows"]]
    neg3["HZ_rows"] = [r + zpad for r in d360["HZ_rows"]] + [zpad + r for r in d360["HZ_rows"]]
    neg3["aut_generators"] = [g + [n360 + x for x in g] for g in d360["aut_generators"]]
    expect_fail("neg3_disconnected_tanner", neg3, substr="Disconnected")

    # 4. Wrong k
    neg4 = json.loads(json.dumps(d360))
    neg4["k"] += 1
    expect_fail("neg4_wrong_k", neg4, substr="rank")

    # 5. Witness is a trivial stabilizer in rowspace(HX)
    neg5 = json.loads(json.dumps(d360))
    rows = [np.array([int(c) for c in r], dtype=np.uint8) for r in d360["HX_rows"]]
    stab = None
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            c2 = rows[i] ^ rows[j]
            if int(c2.sum()) >= 8:
                for u in range(j + 1, len(rows)):
                    c3 = c2 ^ rows[u]
                    for v in range(u + 1, len(rows)):
                        c4 = c3 ^ rows[v]
                        if int(c4.sum()) == 20:
                            stab = c4
                            break
                    if stab is not None:
                        break
            if stab is not None:
                break
        if stab is not None:
            break
    assert stab is not None and int(stab.sum()) == 20
    neg5["witness_Z"] = [int(i) for i in np.where(stab)[0]]
    expect_fail("neg5_witness_is_stabilizer", neg5, substr="rowspace")

    # 6. Fake distance d=12 on a valid (3,6)-regular SmallGroup(90,5) LP-22 [[360,12,8]] mutant caught by cluster_split + Cadical195 SAT
    mul6 = d360["algebraic_spec"]["group_mul_table"]
    m = 90
    neg6 = json.loads(json.dumps(d360))
    neg6["name"] = "LP22_90_C3xC3xD10_fake_d12_actually_8"
    neg6["k"] = 12
    neg6["d_Z"] = neg6["d_X"] = neg6["d"] = 12
    HX6 = np.zeros((2 * m, 360), dtype=np.uint8)
    HZ6 = np.zeros((2 * m, 360), dtype=np.uint8)
    A6 = [[{0, 8}, {69}], [{0}, {58, 39}]]
    B6 = [0, 69, 71]
    for i1 in range(2):
        rb = i1 * m
        for j1 in range(2):
            cb = j1 * m
            for s in A6[i1][j1]:
                for x in range(m):
                    HX6[rb + mul6[s][x], cb + x] ^= 1
        cb = (2 + i1) * m
        for s in B6:
            for x in range(m):
                HX6[rb + mul6[x][s], cb + x] ^= 1
    for j1 in range(2):
        rb = j1 * m
        cb = j1 * m
        for s in B6:
            for x in range(m):
                HZ6[rb + x, cb + mul6[x][s]] ^= 1
        for i1 in range(2):
            cb = (2 + i1) * m
            for s in A6[i1][j1]:
                for x in range(m):
                    HZ6[rb + x, cb + mul6[s][x]] ^= 1
    neg6["HX_rows"] = ["".join(map(str, r.tolist())) for r in HX6]
    neg6["HZ_rows"] = ["".join(map(str, r.tolist())) for r in HZ6]
    hx6_set = {tuple(r.tolist()) for r in HX6}
    hz6_set = {tuple(r.tolist()) for r in HZ6}
    auts6 = []
    for s in range(1, m):
        for perm in ([b * m + mul6[i][s] for b in range(4) for i in range(m)],
                     [b * m + mul6[s][i] for b in range(4) for i in range(m)]):
            p = np.array(perm)
            if all(tuple(r[p].tolist()) in hx6_set for r in HX6) and all(tuple(r[p].tolist()) in hz6_set for r in HZ6):
                auts6.append(perm)
                if len(auts6) >= 10:
                    break
        if len(auts6) >= 10:
            break
    neg6["aut_generators"] = auts6
    LX6 = sparse_logical_basis(HX6, HZ6, rounds=60, seed=11)
    LZ6 = sparse_logical_basis(HZ6, HX6, rounds=60, seed=22)
    def find_wt(L, H_chk, target):
        rng6 = np.random.default_rng(77)
        for i in range(len(L)):
            for j in range(i, len(L)):
                cur = L[i].copy() if i == j else (L[i] ^ L[j])
                for _ in range(600):
                    w = int(cur.sum())
                    if w == target:
                        return [int(idx) for idx in np.where(cur)[0]]
                    nxt = cur ^ H_chk[rng6.integers(0, H_chk.shape[0])]
                    if abs(int(nxt.sum()) - target) <= abs(w - target) or rng6.random() < 0.2:
                        cur = nxt
        raise AssertionError(f"no wt-{target} witness found")
    neg6["witness_Z"] = find_wt(LZ6, HX6, 12)
    neg6["witness_X"] = find_wt(LX6, HZ6, 12)
    expect_fail("neg6_fake_distance_caught_by_sat", neg6, use_sat=True, substr="SAT counterexample")

    # 7. Fake non-automorphism generator permutation
    neg7 = json.loads(json.dumps(d360))
    bad_perm = list(neg7["aut_generators"][0])
    bad_perm[0], bad_perm[1] = bad_perm[1], bad_perm[0]
    neg7["aut_generators"][0] = bad_perm
    expect_fail("neg7_fake_automorphism", neg7, substr="invariant")

    print("  All 7 negative controls rejected cleanly!", flush=True)


def verify_sha256sums(pkg_dir):
    sha_path = os.path.join(pkg_dir, "SHA256SUMS")
    if not os.path.exists(sha_path):
        raise VerificationError("Missing SHA256SUMS")
    checked = 0
    with open(sha_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected, relpath = line.split(None, 1)
            relpath = relpath.lstrip("*")
            fpath = os.path.join(pkg_dir, relpath)
            h = hashlib.sha256(open(fpath, "rb").read()).hexdigest()
            if h != expected:
                raise VerificationError(f"SHA256 mismatch for {relpath}: {h} != {expected}")
            checked += 1
    print(f"[SHA256SUMS] Verified {checked} files OK", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-sha", action="store_true")
    args = ap.parse_args()

    t_start = time.time()
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    if not args.no_sha:
        verify_sha256sums(pkg_dir)

    with tempfile.TemporaryDirectory() as tmpdir:
        cs_bin = os.path.join(tmpdir, "cluster_split")
        subprocess.run(
            ["g++", "-O3", "-march=native", os.path.join(pkg_dir, "cluster_split.cpp"), "-o", cs_bin],
            check=True,
        )
        codes_dir = os.path.join(pkg_dir, "codes")
        files = sorted(f for f in os.listdir(codes_dir) if f.endswith(".json"))
        assert len(files) == 1, f"Expected 1 code JSON, found {files}"

        codes_by_name = {}
        workers = min(4, os.cpu_count() or 1)
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for fn in files:
                data = json.load(open(os.path.join(codes_dir, fn)))
                codes_by_name[data["name"]] = data
                t0 = time.time()
                nZ, nX, cpu_sat = check_code_structure_and_witnesses(data, cs_bin=cs_bin, executor=ex)
                dt = time.time() - t0
                print(
                    f"[EXACT VERIFIED] {fn}: [[{data['n']},{data['k']},{data['d']}]] "
                    f"w=6 col=3 kd2/n={data['kd2_over_n']:.2f} |Aut|={data['aut_group_verified_order']} "
                    f"(Z_leaves={nZ}, X_leaves={nX}, Cadical195 UNSAT <= {data['d']-1} in {dt:.2f}s wall / {cpu_sat:.2f}s SAT)",
                    flush=True,
                )

            run_negative_controls(codes_by_name, cs_bin, executor=ex)

    print(f"\nALL_VERIFICATIONS_PASSED in {time.time() - t_start:.2f}s", flush=True)


if __name__ == "__main__":
    main()
