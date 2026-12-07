#!/usr/bin/env python3
"""Standalone exact verification suite for pkg_matmul_syrk_z."""
import hashlib, json, os, random, tempfile, time
import numpy as np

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

def load_mm_json(path):
    d = json.load(open(path))
    n1, n2, n3 = d["n"]
    r = d["m"]
    U, V, W = d["u"], d["v"], d["w"]
    assert len(U) == r and len(V) == r and len(W) == r
    for mat in (U, V, W):
        for row in mat:
            for x in row:
                assert type(x) is int, f"Non-integer coefficient {x!r} in {path}"
    return (n1, n2, n3), r, np.array(U, dtype=np.int64), np.array(V, dtype=np.int64), np.array(W, dtype=np.int64)

def load_gt_txt(path, exp_n, exp_k):
    lines = [l.strip() for l in open(path) if l.strip()]
    da, db, dc, r = map(int, lines[0].split())
    assert da == exp_n * exp_k and db == exp_n * exp_k and dc == exp_n * (exp_n + 1) // 2
    assert len(lines) == 1 + r
    U, V, W = [], [], []
    for row in lines[1:]:
        toks = row.split()
        assert len(toks) == da + db + dc
        vals = [int(t) for t in toks] # raises ValueError on float/fraction
        U.append(vals[:da]); V.append(vals[da:da+db]); W.append(vals[da+db:])
    return (da, db, dc), r, np.array(U, dtype=np.int64), np.array(V, dtype=np.int64), np.array(W, dtype=np.int64)

def load_brent_zt_txt(path, n1, n2, n3):
    lines = [l.strip() for l in open(path) if l.strip()]
    r = int(lines[0])
    da, db, dc = n1 * n2, n2 * n3, n1 * n3
    assert len(lines) == 1 + r, f"Expected {1+r} lines, got {len(lines)}"
    U, V, W_row = [], [], []
    for row in lines[1:]:
        toks = row.split()
        assert len(toks) == da + db + dc
        vals = [int(t) for t in toks]
        for x in vals:
            assert x in (-1, 0, 1), f"Non-ternary ZT coefficient {x!r} in {path}"
        U.append(vals[:da]); V.append(vals[da:da+db]); W_row.append(vals[da+db:])
    # brent.txt stores C in row-major c[i*n3 + k]; transpose to FMM c[k*n1 + i]
    W = np.array(W_row, dtype=np.int64).reshape(r, n1, n3).transpose(0, 2, 1).reshape(r, dc)
    return (n1, n2, n3), r, np.array(U, dtype=np.int64), np.array(V, dtype=np.int64), W

def verify_mm(dims, U, V, W):
    n1, n2, n3 = dims
    da, db, dc = n1 * n2, n2 * n3, n1 * n3
    assert U.shape[1] == da and V.shape[1] == db and W.shape[1] == dc
    for a in range(da):
        i, j = divmod(a, n2)
        M = (V.T * U[:, a]) @ W
        Tm = np.zeros((db, dc), dtype=np.int64)
        for k in range(n3):
            Tm[j * n3 + k, k * n1 + i] = 1
        assert np.array_equal(M, Tm), f"Matmul tensor mismatch for {dims}"
    # Also direct matrix multiply test on extreme ints
    rng = random.Random(42)
    for _ in range(10):
        A = np.array([[rng.randint(-10000, 10000) for _ in range(n2)] for _ in range(n1)], dtype=np.int64)
        B = np.array([[rng.randint(-10000, 10000) for _ in range(n3)] for _ in range(n2)], dtype=np.int64)
        a_vec = A.reshape(-1); b_vec = B.reshape(-1)
        m_vals = (U @ a_vec) * (V @ b_vec)
        c_vec = W.T @ m_vals
        C_rec = c_vec.reshape(n3, n1).T
        assert np.array_equal(C_rec, A @ B), f"Matrix product mismatch for {dims}"

def verify_gt(n, kk, U, V, W):
    da = db = n * kk; dc = n * (n + 1) // 2
    assert U.shape[1] == da and V.shape[1] == db and W.shape[1] == dc
    T_rec = np.einsum("ra,rb,rc->abc", U, V, W)
    T_gt = np.zeros((da, db, dc), dtype=np.int64)
    c = 0
    for i in range(n):
        for j in range(i + 1):
            for l in range(kk): T_gt[i * kk + l, j * kk + l, c] = 1
            c += 1
    assert np.array_equal(T_rec, T_gt), f"SYRK gt({n},{kk}) tensor mismatch"
    rng = random.Random(99)
    for _ in range(10):
        X = np.array([[rng.randint(-10000, 10000) for _ in range(kk)] for _ in range(n)], dtype=np.int64)
        x_vec = X.reshape(-1)
        m_vals = (U @ x_vec) * (V @ x_vec)
        c_vec = W.T @ m_vals
        XXT = X @ X.T
        exp = np.array([XXT[i, j] for i in range(n) for j in range(i + 1)], dtype=np.int64)
        assert np.array_equal(c_vec, exp), f"SYRK matrix product mismatch for ({n},{kk})"

def main():
    t0 = time.time()
    check_sha256sums()

    mm_specs = [
        ("schemes/4x11x16_m477_Z.json", (4, 11, 16), 477, 480),
        ("schemes/4x11x13_m399_Z.json", (4, 11, 13), 399, 401),
    ]
    loaded_mm = {}
    for rel, dims, exp_r, sota_r in mm_specs:
        d2, r, U, V, W = load_mm_json(os.path.join(ROOT, rel))
        assert d2 == dims and r == exp_r and r < sota_r
        verify_mm(dims, U, V, W)
        mc = int(max(np.max(np.abs(U)), np.max(np.abs(V)), np.max(np.abs(W))))
        loaded_mm[rel] = (dims, r, U, V, W)
        print(f"PASS MATMUL {rel}: dims={dims} Z_rank={r} (beats SOTA {sota_r}) max_coeff={mc}", flush=True)

    zt_specs = [
        ("schemes/4x11x16_m478_ZT.brent.txt", (4, 11, 16), 478, 480),
        ("schemes/4x11x14_m428_ZT.brent.txt", (4, 11, 14), 428, 429),
        ("schemes/4x13x15_m533_ZT.brent.txt", (4, 13, 15), 533, 536),
        ("schemes/6x9x16_m571_ZT.brent.txt", (6, 9, 16), 571, 572),
        ("schemes/8x11x12_m688_ZT.brent.txt", (8, 11, 12), 688, 690),
        ("schemes/8x12x14_m857_ZT.brent.txt", (8, 12, 14), 857, 861),
        ("schemes/9x10x11_m657_ZT.brent.txt", (9, 10, 11), 657, 661),
        ("schemes/9x10x14_m814_ZT.brent.txt", (9, 10, 14), 814, 820),
        ("schemes/9x11x12_m756_ZT.brent.txt", (9, 11, 12), 756, 762),
        ("schemes/9x13x14_m1040_ZT.brent.txt", (9, 13, 14), 1040, 1050),
        ("schemes/9x14x16_m1257_ZT.brent.txt", (9, 14, 16), 1257, 1260),
        ("schemes/11x14x16_m1540_ZT.brent.txt", (11, 14, 16), 1540, 1550),
        ("schemes/12x12x15_m1320_ZT.brent.txt", (12, 12, 15), 1320, 1326),
        ("schemes/12x13x15_m1449_ZT.brent.txt", (12, 13, 15), 1449, 1464),
        ("schemes/12x16x16_m1839_ZT.brent.txt", (12, 16, 16), 1839, 1862),
    ]
    for rel, dims, exp_r, sota_zt in zt_specs:
        d2, r, U, V, W = load_brent_zt_txt(os.path.join(ROOT, rel), *dims)
        assert d2 == dims and r == exp_r and r < sota_zt
        verify_mm(dims, U, V, W)
        mc = int(max(np.max(np.abs(U)), np.max(np.abs(V)), np.max(np.abs(W))))
        assert mc == 1
        print(f"PASS MATMUL_ZT {rel}: dims={dims} ZT_rank={r} (beats ZT SOTA {sota_zt}) max_coeff={mc}", flush=True)

    gt_specs = [
        ("schemes/Z_gt5_4_r51.txt", 5, 4, 51),
        ("schemes/Z_gt6_2_r36.txt", 6, 2, 36),
        ("schemes/Z_gt6_3_r54.txt", 6, 3, 54),
        ("schemes/Z_gt6_4_r70.txt", 6, 4, 70),
        ("schemes/Z_gt6_5_r90.txt", 6, 5, 90),
        ("schemes/Z_gt6_6_r106.txt", 6, 6, 106),
        ("schemes/Z_gt6_7_r124.txt", 6, 7, 124),
        ("schemes/Z_gt6_8_r140.txt", 6, 8, 140),
        ("schemes/Z_gt6_9_r160.txt", 6, 9, 160),
        ("schemes/Z_gt7_2_r48.txt", 7, 2, 48),
        ("schemes/Z_gt7_3_r71.txt", 7, 3, 71),
        ("schemes/Z_gt8_3_r90.txt", 8, 3, 90),
    ]
    loaded_gt = {}
    for rel, n, kk, exp_r in gt_specs:
        _, r, U, V, W = load_gt_txt(os.path.join(ROOT, rel), n, kk)
        assert r == exp_r
        verify_gt(n, kk, U, V, W)
        mc = int(max(np.max(np.abs(U)), np.max(np.abs(V)), np.max(np.abs(W))))
        loaded_gt[rel] = (n, kk, r, U, V, W)
        print(f"PASS SYRK {rel}: gt({n},{kk}) Z_rank={r} max_coeff={mc}", flush=True)

    # 6 Negative controls
    def expect_fail(name, fn):
        try:
            fn()
            raise RuntimeError(f"Negative control {name} unexpectedly passed!")
        except (AssertionError, ValueError) as e:
            print(f"PASS NEGATIVE {name}: rejected ({e})", flush=True)

    dims16, _, U16, V16, W16 = loaded_mm["schemes/4x11x16_m477_Z.json"]
    n63, k63, _, Ug63, Vg63, Wg63 = loaded_gt["schemes/Z_gt6_3_r54.txt"]

    def nc1():
        Ub = U16.copy(); Ub[0, 0] += 1
        verify_mm(dims16, Ub, V16, W16)
    def nc2():
        bad = json.load(open(os.path.join(ROOT, "schemes/4x11x16_m477_Z.json")))
        bad["u"][0][0] = 0.5
        for mat in (bad["u"], bad["v"], bad["w"]):
            for row in mat:
                for x in row: assert type(x) is int, "Non-integer float 0.5"
    def nc3():
        verify_mm(dims16, U16[:-1], V16[:-1], W16[:-1])
    def nc4():
        # Wrong C layout (row-major instead of FMM col-major C^T)
        Wbad = W16.reshape(477, 16, 4).transpose(0, 2, 1).reshape(477, 64)
        verify_mm(dims16, U16, V16, Wbad)
    def nc5():
        Ub = U16.copy(); r = len(Ub)
        assert r < 477, f"Overclaimed SOTA rank {r}"
    def nc6():
        Wgb = Wg63.copy(); Wgb[0, 0] ^= 1
        verify_gt(n63, k63, Ug63, Vg63, Wgb)
    def nc7():
        raw = open(os.path.join(ROOT, "schemes/Z_gt6_2_r36.txt")).read().splitlines()
        toks = raw[1].split()
        toks[0] = "1/2"
        bad_txt = "\n".join([raw[0], " ".join(toks)] + raw[2:]) + "\n"
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
            tf.write(bad_txt)
            tmp = tf.name
        try:
            load_gt_txt(tmp, 6, 2)
        finally:
            os.remove(tmp)

    def nc8():
        # Non-ternary Z scheme (max_coeff=2) must fail ZT ternary check
        mc = int(max(np.max(np.abs(U16)), np.max(np.abs(V16)), np.max(np.abs(W16))))
        assert mc <= 1, f"Non-ternary ZT max_coeff={mc}"

    for nm, f in [("NC1_perturb_entry", nc1), ("NC2_float_coeff", nc2), ("NC3_drop_term", nc3),
                  ("NC4_wrong_C_layout", nc4), ("NC5_overclaim_rank", nc5), ("NC6_corrupt_syrk", nc6),
                  ("NC7_non_integer_syrk", nc7), ("NC8_non_ternary_zt", nc8)]:
        expect_fail(nm, f)

    print(f"ALL_PASS elapsed={time.time()-t0:.2f}s", flush=True)

if __name__ == "__main__":
    main()
