#!/usr/bin/env python3
"""
Standalone zero-shared-code exact verifier for weight-6 CSS qLDPC codes.
Checks structural regularity (w=6, col_wt=3), CSS commutation, Tanner
connectedness, GF(2) ranks, stabilizer automorphism generators & orbits,
explicit weight-d logical witnesses, exact Cadical195 UNSAT distance proofs
on both X and Z sectors, SHA256SUMS integrity, and 7 planted negative controls.
"""
import argparse
import hashlib
import json
import os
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


def logical_basis(H_check, H_stab):
    """Return k-row GF(2) basis of ker(H_check) / rowspace(H_stab)."""
    K = gf2_nullspace(H_check)
    R, pivs = gf2_rref(H_stab)
    basis_rows = [row.copy() for row in R]
    bpivs = list(pivs)
    L = []
    for v in K:
        w = v.copy()
        for brow, pc in zip(basis_rows, bpivs):
            if w[pc]:
                w ^= brow
        if np.any(w):
            L.append(v.copy() if int(v.sum()) <= int(w.sum()) else w.copy())
            basis_rows.append(w)
            bpivs.append(int(np.argmax(w)))
    return np.array(L, dtype=np.uint8)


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


def _solve_orbit_case(task):
    label, H_parity, L_dual, zeros, one_idx, bound = task
    m, n = H_parity.shape
    k = L_dual.shape[0]
    clauses = []
    v_vars = list(range(1, n + 1))
    z_vars = list(range(n + 1, n + k + 1))
    nv = [n + k + 1]
    for z in zeros:
        clauses.append([-v_vars[z]])
    clauses.append([v_vars[one_idx]])
    for r in range(m):
        add_xor_cnf(clauses, [v_vars[i] for i in np.where(H_parity[r])[0]], 0, nv)
    for j in range(k):
        add_xor_cnf(clauses, [v_vars[i] for i in np.where(L_dual[j])[0]] + [z_vars[j]], 0, nv)
    clauses.append(z_vars)
    card = CardEnc.atmost(lits=v_vars, bound=bound, top_id=nv[0] - 1, encoding=EncType.totalizer)
    clauses.extend(card.clauses)
    t0 = time.time()
    with Cadical195(bootstrap_with=clauses) as s:
        sat = s.solve()
        dt = time.time() - t0
        if sat:
            vec = sorted([l - 1 for l in s.get_model() if 0 < l <= n])
            return label, True, vec, dt
        return label, False, None, dt


def build_orbit_tasks(label_prefix, H_parity, L_dual, orbits, bound):
    tasks = []
    for oi in range(len(orbits)):
        zeros = []
        for oj in range(oi):
            zeros.extend(orbits[oj])
        tasks.append((f"{label_prefix}_orb{oi}", H_parity, L_dual, zeros, orbits[oi][0], bound))
    return tasks


def check_code_structure_and_witnesses(data, run_sat=True, executor=None):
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

    LX = logical_basis(HX, HZ)
    LZ = logical_basis(HZ, HX)
    if LX.shape[0] != k or LZ.shape[0] != k:
        raise VerificationError(f"{name}: logical basis dimension mismatch")

    if not run_sat:
        return None

    tasks = (
        build_orbit_tasks(f"{name}_Z", HZ, LX, orbits, d_Z - 1)
        + build_orbit_tasks(f"{name}_X", HX, LZ, orbits, d_X - 1)
    )
    if executor is not None:
        results = list(executor.map(_solve_orbit_case, tasks))
    else:
        results = [_solve_orbit_case(t) for t in tasks]
    for label, sat, vec, dt in results:
        if sat:
            raise VerificationError(
                f"{name}: SAT counterexample found in {label} with weight {len(vec)} <= d-1: {vec}"
            )
    return sum(r[3] for r in results)


def run_negative_controls(codes_by_name):
    print("\n--- Running 7 Planted Negative Controls ---", flush=True)
    d96 = json.loads(json.dumps(codes_by_name["LP22_C12xC2_96_8_10"]))
    d124 = json.loads(json.dumps(codes_by_name["LP22_C31_124_10_12"]))

    def expect_fail(label, obj, run_sat=False, substr=""):
        try:
            check_code_structure_and_witnesses(obj, run_sat=run_sat)
        except VerificationError as e:
            if substr and substr not in str(e):
                raise AssertionError(f"{label} failed with unexpected error: {e}")
            print(f"  [PASS neg] {label}: rejected cleanly ({e})", flush=True)
            return
        raise AssertionError(f"{label} UNEXPECTEDLY PASSED!")

    # 1. Weight-preserving non-commuting (swap columns 0 and 1 of HX)
    neg1 = json.loads(json.dumps(d96))
    rows1 = [list(r) for r in neg1["HX_rows"]]
    for r in rows1:
        r[0], r[1] = r[1], r[0]
    neg1["HX_rows"] = ["".join(r) for r in rows1]
    expect_fail("neg1_non_commuting_weight_preserving", neg1, substr="commutation")

    # 2. Check weight > 6
    neg2 = json.loads(json.dumps(d96))
    r0 = list(neg2["HX_rows"][0])
    zpos = r0.index("0")
    r0[zpos] = "1"
    neg2["HX_rows"][0] = "".join(r0)
    expect_fail("neg2_weight_exceeds_6", neg2, substr="weight")

    # 3. Disconnected Tanner graph (disjoint union of two [[96,8,10]] codes)
    neg3 = json.loads(json.dumps(d96))
    n96 = neg3["n"]
    zpad = "0" * n96
    neg3["n"] = 2 * n96
    neg3["k"] = 2 * neg3["k"]
    neg3["HX_rows"] = [r + zpad for r in d96["HX_rows"]] + [zpad + r for r in d96["HX_rows"]]
    neg3["HZ_rows"] = [r + zpad for r in d96["HZ_rows"]] + [zpad + r for r in d96["HZ_rows"]]
    neg3["aut_generators"] = [g + [n96 + x for x in g] for g in d96["aut_generators"]]
    expect_fail("neg3_disconnected_tanner", neg3, substr="Disconnected")

    # 4. Wrong k
    neg4 = json.loads(json.dumps(d96))
    neg4["k"] += 1
    expect_fail("neg4_wrong_k", neg4, substr="rank")

    # 5. Witness is a trivial stabilizer in rowspace(HX)
    neg5 = json.loads(json.dumps(d124))
    h0 = np.array([int(c) for c in d124["HX_rows"][0]], dtype=np.uint8)
    stab = h0 ^ np.array([int(c) for c in d124["HX_rows"][1]], dtype=np.uint8)
    for idx_r in range(1, len(d124["HX_rows"])):
        hr = np.array([int(c) for c in d124["HX_rows"][idx_r]], dtype=np.uint8)
        if int((h0 ^ hr).sum()) == d124["d_Z"]:
            stab = h0 ^ hr
            break
    neg5["witness_Z"] = [int(i) for i in np.where(stab)[0]]
    expect_fail("neg5_witness_is_stabilizer", neg5, substr="rowspace")

    # 6. Fake distance > d on [[96,8,10]] caught by Cadical195 SAT
    neg6 = json.loads(json.dumps(d96))
    wz = np.zeros(96, dtype=np.uint8)
    wz[d96["witness_Z"]] = 1
    for ri in range(len(d96["HX_rows"])):
        hr = np.array([int(c) for c in d96["HX_rows"][ri]], dtype=np.uint8)
        cand = wz ^ hr
        if int(cand.sum()) > 10:
            neg6["d_Z"] = int(cand.sum())
            neg6["witness_Z"] = [int(i) for i in np.where(cand)[0]]
            break
    expect_fail("neg6_fake_distance_caught_by_sat", neg6, run_sat=True, substr="SAT counterexample")

    # 7. Fake non-automorphism generator permutation
    neg7 = json.loads(json.dumps(d96))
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

    codes_dir = os.path.join(pkg_dir, "codes")
    files = sorted(f for f in os.listdir(codes_dir) if f.endswith(".json"))
    assert len(files) == 5, f"Expected 5 code JSONs, found {files}"

    codes_by_name = {}
    all_sat_tasks = []
    for fn in files:
        data = json.load(open(os.path.join(codes_dir, fn)))
        codes_by_name[data["name"]] = data
        check_code_structure_and_witnesses(data, run_sat=False)
        HX = np.array([[int(c) for c in r] for r in data["HX_rows"]], dtype=np.uint8)
        HZ = np.array([[int(c) for c in r] for r in data["HZ_rows"]], dtype=np.uint8)
        orbits = verify_automorphisms_and_orbits(HX, HZ, data["aut_generators"])
        LX = logical_basis(HX, HZ)
        LZ = logical_basis(HZ, HX)
        all_sat_tasks.extend(build_orbit_tasks(f"{data['name']}__Z", HZ, LX, orbits, data["d_Z"] - 1))
        all_sat_tasks.extend(build_orbit_tasks(f"{data['name']}__X", HX, LZ, orbits, data["d_X"] - 1))
        print(
            f"[STRUCT+WITNESS OK] {fn}: [[{data['n']},{data['k']},{data['d']}]] "
            f"w={data['check_weight']} col={data['col_weight']} "
            f"orbits={[len(o) for o in orbits]} kd2/n={data['kd2_over_n']:.2f}",
            flush=True,
        )

    workers = min(4, os.cpu_count() or 1)
    print(f"\nRunning {len(all_sat_tasks)} exact Cadical195 UNSAT orbit tasks across {workers} workers...", flush=True)
    t_sat0 = time.time()
    all_sat_tasks.sort(key=lambda t: (-t[1].shape[1], -t[5], len(t[3])))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(_solve_orbit_case, all_sat_tasks))
    t_sat = time.time() - t_sat0

    cpu_by_code = {}
    for label, sat, vec, dt in results:
        if sat:
            raise VerificationError(f"SAT counterexample in {label}: wt={len(vec)} {vec}")
        cname = label.split("__")[0]
        cpu_by_code[cname] = cpu_by_code.get(cname, 0.0) + dt

    for cname, cpu_s in sorted(cpu_by_code.items()):
        d = codes_by_name[cname]
        print(
            f"  [EXACT UNSAT OK] {cname}: d_X={d['d_X']}, d_Z={d['d_Z']} "
            f"(UNSAT <= {d['d']-1}, total SAT CPU={cpu_s:.2f}s)",
            flush=True,
        )
    print(f"All {len(all_sat_tasks)} SAT tasks UNSAT in {t_sat:.2f}s wall-clock.", flush=True)

    run_negative_controls(codes_by_name)
    total_dt = time.time() - t_start
    print(f"\nALL_VERIFICATIONS_PASSED in {total_dt:.2f}s", flush=True)


if __name__ == "__main__":
    main()
