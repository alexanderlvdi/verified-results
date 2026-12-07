#!/usr/bin/env python3
"""Standalone verification suite for PrefixGPT (48,7) SAT refutation & overlap_dag optimality certificates."""
import hashlib, json, os, time
from pysat.solvers import Cadical195, Kissat404
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

ROOT = os.path.dirname(os.path.abspath(__file__))

def check_sha256sums():
    sf = os.path.join(ROOT, "SHA256SUMS")
    with open(sf) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            h, rel = line.split(None, 1)
            rel = rel.lstrip("./")
            got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
            assert got == h, f"SHA256 mismatch on {rel}"
    print("SHA256SUMS: OK", flush=True)

def check_legal_and_level(mat):
    n = len(mat)
    assert all(len(row) == n for row in mat), "Non-square matrix"
    for i in range(n):
        if mat[i][0] != 1 or mat[i][i] != 1: return False, (0, 999)
        for j in range(i + 1, n):
            if mat[i][j] != 0: return False, (0, 999)
        pos = [j for j in range(i + 1) if mat[i][j] == 1]
        for idx in range(1, len(pos)):
            left, right = pos[idx], pos[idx - 1]
            if right != 0 and mat[left - 1][right] != 1:
                return False, (0, 999)
    lvl = [[0]*n for _ in range(n)]
    lvl[0][0] = 1
    for x in range(1, n):
        lvl[x][x] = 1
        last_y = x
        for y in range(x - 1, -1, -1):
            if mat[x][y] == 1:
                lvl[x][y] = max(lvl[x][last_y], lvl[last_y - 1][y]) + 1
                last_y = y
    maxl = max(lvl[x][y] for x in range(n) for y in range(x + 1))
    sz = sum(mat[x][y] for x in range(n) for y in range(x))
    return True, (sz, maxl)

def sat_adder_miter(mat):
    n = len(mat)
    pool = IDPool(); cl = []
    A = [pool.id(("a", i)) for i in range(n)]
    B = [pool.id(("b", i)) for i in range(n)]
    def xor2(u, v):
        z = pool.id(); cl.extend([[-u,-v,-z],[u,v,-z],[-u,v,z],[u,-v,z]]); return z
    def and2(u, v):
        z = pool.id(); cl.extend([[-z,u],[-z,v],[z,-u,-v]]); return z
    def or2(u, v):
        z = pool.id(); cl.extend([[z,-u],[z,-v],[-z,u,v]]); return z
    P0 = [xor2(A[i], B[i]) for i in range(n)]
    G0 = [and2(A[i], B[i]) for i in range(n)]
    G = {}; P = {}
    for x in range(n):
        G[(x, x)] = G0[x]; P[(x, x)] = P0[x]; last_y = x
        for y in range(x - 1, -1, -1):
            if mat[x][y] == 1:
                gl, pl = G[(x, last_y)], P[(x, last_y)]
                gr, pr = G[(last_y - 1, y)], P[(last_y - 1, y)]
                G[(x, y)] = or2(gl, and2(pl, gr)); P[(x, y)] = and2(pl, pr); last_y = y
    S_pref = [P0[0]] + [xor2(P0[i], G[(i - 1, 0)]) for i in range(1, n)]
    S_ref = [P0[0]]; c = G0[0]
    for i in range(1, n):
        S_ref.append(xor2(P0[i], c))
        c = or2(G0[i], and2(P0[i], c))
    diffs = [xor2(S_pref[i], S_ref[i]) for i in range(n)] + [xor2(G[(n - 1, 0)], c)]
    cl.append(diffs)
    sol = Cadical195(bootstrap_with=cl)
    assert not sol.solve(), f"SAT MITER COUNTEREXAMPLE FOUND for n={n}"

def prove_unsat_cell_map(n, max_d, max_size):
    pool = IDPool(); cl = []; C = {}; L = {}
    for x in range(n):
        for y in range(x + 1):
            C[(x,y)] = pool.id(("c", x, y))
            for d in range(1, max_d + 1): L[(x,y,d)] = pool.id(("l", x, y, d))
            for d in range(1, max_d): cl.append([-L[(x,y,d)], L[(x,y,d+1)]])
            cl.append([-C[(x,y)], L[(x,y,max_d)]])
            if x == y: cl.append([C[(x,y)]]); cl.append([L[(x,y,1)]])
            else: cl.append([-L[(x,y,1)]])
        cl.append([C[(x,0)]])
    for x in range(n):
        for y in range(x):
            p_vars = []
            for k in range(y + 1, x + 1):
                p = pool.id(("p", x, y, k)); p_vars.append(p)
                cl.append([-p, C[(x,k)]])
                for m in range(y + 1, k): cl.append([-p, -C[(x,m)]])
                cl.append([-C[(x,y)], -p, C[(k-1, y)]])
                for d in range(2, max_d + 1):
                    cl.append([-C[(x,y)], -p, -L[(x,y,d)], L[(x,k,d-1)]])
                    cl.append([-C[(x,y)], -p, -L[(x,y,d)], L[(k-1,y,d-1)]])
            cl.append([-C[(x,y)]] + p_vars)
    off_diag = [C[(x,y)] for x in range(n) for y in range(x)]
    cl.extend(CardEnc.atmost(lits=off_diag, bound=max_size, vpool=pool, encoding=EncType.totalizer).clauses)
    t0 = time.time()
    res = Kissat404(bootstrap_with=cl).solve()
    assert res is False, f"Expected UNSAT for cell_map({n},{max_d},{max_size})"
    return time.time() - t0

def prove_unsat_overlap_dag(n, max_d, max_size):
    pool = IDPool(); cl = []; C = {}; L = {}
    for x in range(n):
        for y in range(x + 1):
            C[(x,y)] = pool.id(("c", x, y))
            for d in range(1, max_d + 1): L[(x,y,d)] = pool.id(("l", x, y, d))
            for d in range(1, max_d): cl.append([-L[(x,y,d)], L[(x,y,d+1)]])
            cl.append([-C[(x,y)], L[(x,y,max_d)]])
            if x == y: cl.append([C[(x,y)]]); cl.append([L[(x,y,1)]])
            else: cl.append([-L[(x,y,1)]])
        cl.append([C[(x,0)]])
    for x in range(n):
        for y in range(x):
            s_vars = []
            for k in range(y + 1, x + 1):
                for m in range(k - 1, x):
                    sv = pool.id(("ov", x, y, k, m)); s_vars.append(sv)
                    cl.append([-sv, C[(x,k)]]); cl.append([-sv, C[(m,y)]])
                    for d in range(2, max_d + 1):
                        cl.append([-sv, -L[(x,y,d)], L[(x,k,d-1)]])
                        cl.append([-sv, -L[(x,y,d)], L[(m,y,d-1)]])
            cl.append([-C[(x,y)]] + s_vars)
    off_diag = [C[(x,y)] for x in range(n) for y in range(x)]
    cl.extend(CardEnc.atmost(lits=off_diag, bound=max_size, vpool=pool, encoding=EncType.totalizer).clauses)
    t0 = time.time()
    res = Kissat404(bootstrap_with=cl).solve()
    assert res is False, f"Expected UNSAT for overlap_dag({n},{max_d},{max_size})"
    return time.time() - t0

def main():
    t0 = time.time()
    check_sha256sums()
    specs = [
        ("adders/sol_16_5_31.json", 16, 31, 5),
        ("adders/sol_24_6_45.json", 24, 45, 6),
        ("adders/sol_48_7_102.json", 48, 102, 7),
    ]
    mats = {}
    for rel, n, esz, ed in specs:
        mat = json.load(open(os.path.join(ROOT, rel)))
        assert len(mat) == n
        ok, (sz, d) = check_legal_and_level(mat)
        assert ok and sz == esz and d == ed
        sat_adder_miter(mat)
        mats[rel] = mat
        print(f"PASS WITNESS {rel}: n={n} size={sz} depth={d} SAT_miter=UNSAT(2^{2*n})", flush=True)

    def expect_fail(name, fn):
        try:
            fn(); raise RuntimeError(f"Negative control {name} passed!")
        except (AssertionError, KeyError) as e:
            print(f"PASS NEGATIVE {name}: rejected ({e})", flush=True)

    m48 = mats["adders/sol_48_7_102.json"]
    def nc1():
        bad = [list(r) for r in m48]; bad[47][0] = 0
        ok, _ = check_legal_and_level(bad); assert ok, "Missing col-0 cell (47,0)"
    def nc2():
        bad = [list(r) for r in m48]; bad[10][3] = 1
        ok, _ = check_legal_and_level(bad); assert ok, "Illegal missing right partner"
    def nc3():
        bad = [[1 if (j == 0 or j == i) else 0 for j in range(16)] for i in range(16)]
        ok, (sz, d) = check_legal_and_level(bad)
        assert ok and d <= 5, f"Depth exceeded bound 5: ok={ok} d={d}"
    def nc4():
        prove_unsat_overlap_dag(16, 5, 31)
    def nc5():
        bad = [list(r) for r in m48]; bad[46][0] = 0
        sat_adder_miter(bad)
    def nc6():
        bad = [list(r) for r in mats["adders/sol_16_5_31.json"]]; bad[15][15] = 0
        ok, _ = check_legal_and_level(bad); assert ok, "Missing diagonal cell (15,15)"

    for nm, f in [("NC1_drop_col0", nc1), ("NC2_illegal_partner", nc2), ("NC3_depth_over_5", nc3),
                  ("NC4_overlap16_31_is_SAT", nc4), ("NC5_broken_miter", nc5), ("NC6_missing_diag", nc6)]:
        expect_fail(nm, f)

    dt1 = prove_unsat_overlap_dag(16, 5, 30)
    print(f"PASS UNSAT overlap_dag(16, d<=5, s<=30): UNSAT in {dt1:.2f}s", flush=True)
    dt2 = prove_unsat_overlap_dag(24, 6, 44)
    print(f"PASS UNSAT overlap_dag(24, d<=6, s<=44): UNSAT in {dt2:.2f}s", flush=True)
    dt3 = prove_unsat_cell_map(48, 7, 101)
    print(f"PASS UNSAT cell_map(48, d<=7, s<=101): UNSAT in {dt3:.2f}s", flush=True)
    print(f"ALL_PASS elapsed={time.time()-t0:.2f}s", flush=True)

if __name__ == "__main__":
    main()
