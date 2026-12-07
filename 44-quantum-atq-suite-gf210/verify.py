#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for AlphaTensor-Quantum & GF(2^10) T-count records."""
import hashlib
import json
import os
import random
import re
import time

HERE = os.path.dirname(os.path.abspath(__file__))

SPECS = [
    {
        "circuit": "gf_2pow10_mult_comp1",
        "m": 30,
        "best_pub": 157,
        "cert": "certs/gf_2pow10_mult_comp1.json",
        "ref": "refs/gf_2pow10_mult_comp1_atq_d0.txt",
        "qasm": "circuits/gf_2pow10_mult_comp1_T153.qasm",
        "is_gf2_10": True,
    },
    {
        "circuit": "hamming_15_high_block8",
        "m": 58,
        "best_pub": 97,
        "cert": "certs/hamming_15_high_block8.json",
        "ref": "refs/hamming_15_high_block8_atq_d0.txt",
        "qasm": "circuits/hamming_15_high_block8_T95.qasm",
        "is_gf2_10": False,
    },
    {
        "circuit": "qcla_mod_7_block2",
        "m": 59,
        "best_pub": 102,
        "cert": "certs/qcla_mod_7_block2.json",
        "ref": "refs/qcla_mod_7_block2_atq_d0.txt",
        "qasm": "circuits/qcla_mod_7_block2_T100.qasm",
        "is_gf2_10": False,
    },
]

def verify_sha256sums():
    sum_path = os.path.join(HERE, "SHA256SUMS")
    assert os.path.exists(sum_path), "Missing SHA256SUMS"
    entries = []
    with open(sum_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split(None, 1)
            rel = rel.lstrip("*./")
            fpath = os.path.join(HERE, rel)
            assert os.path.exists(fpath), f"Missing file in SHA256SUMS: {rel}"
            got = hashlib.sha256(open(fpath, "rb").read()).hexdigest()
            assert got == digest, f"SHA256 mismatch on {rel}: {got} != {digest}"
            entries.append(rel)
    assert len(entries) >= 10, f"Too few SHA256SUMS entries: {len(entries)}"
    print(f"SHA256SUMS OK ({len(entries)} files)")

def load_ref_txt(path):
    with open(path) as f:
        r, m = map(int, f.readline().split())
        masks = []
        for line in f:
            s = line.strip()
            if not s:
                continue
            assert len(s) == m and set(s) <= {"0", "1"}
            val = 0
            for i, ch in enumerate(s):
                if ch == "1":
                    val |= (1 << i)
            masks.append(val)
        assert len(masks) == r
    return m, masks

def load_cert_masks(path):
    j = json.load(open(path))
    m = int(j["m"])
    if "parity_masks_hex" in j:
        masks = [int(x, 16) for x in j["parity_masks_hex"]]
    else:
        masks = [int(x) for x in j["parity_masks"]]
    assert len(masks) == int(j["t_count" if "t_count" in j else "new_t"])
    return m, masks, j

def check_masks_valid(m, masks, best_pub, label):
    assert len(masks) < best_pub, f"{label}: T={len(masks)} not strictly < {best_pub}"
    assert all(0 < x < (1 << m) for x in masks), f"{label}: zero or out-of-range parity mask"
    assert len(set(masks)) == len(masks), f"{label}: duplicate parity masks"

def compute_sig_bitmask(m, masks):
    # Method 1: column bitmask intersection
    rows = [0] * m
    for t, mask in enumerate(masks):
        for i in range(m):
            if (mask >> i) & 1:
                rows[i] |= (1 << t)
    c1 = [rows[i].bit_count() & 7 for i in range(m)]
    c2 = {}
    s3 = set()
    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            rij = ri & rows[j]
            if not rij:
                continue
            cnt2 = rij.bit_count() & 3
            if cnt2:
                c2[(i, j)] = cnt2
            for k in range(j + 1, m):
                if (rij & rows[k]).bit_count() & 1:
                    s3.add((i, j, k))
    return c1, c2, s3

def compute_sig_direct(m, masks):
    # Method 2: independent row-by-row subset accumulation
    s1 = [0] * m
    s2 = set()
    s3 = set()
    for mask in masks:
        bits = [i for i in range(m) if (mask >> i) & 1]
        for a in range(len(bits)):
            ia = bits[a]
            s1[ia] ^= 1
            for b in range(a + 1, len(bits)):
                ib = bits[b]
                s2 ^= {(ia, ib)}
                for c in range(b + 1, len(bits)):
                    ic = bits[c]
                    s3 ^= {(ia, ib, ic)}
    return s1, s2, s3

def verify_gf2_10_algebra(s3, m=30):
    n = 10
    assert m == 3 * n
    T = [[[0] * n for _ in range(n)] for _ in range(n)]
    for (i, j, k) in s3:
        assert i < n and n <= j < 2 * n and 2 * n <= k < 3 * n, "Non-tripartite S3 in GF(2^10)"
        T[i][j - n][k - 2 * n] = 1
    # Helper GF(2) inv
    def gf2_inv(mat):
        A = [row[:] + [1 if r == c else 0 for c in range(n)] for r, row in enumerate(mat)]
        for c in range(n):
            piv = next((r for r in range(c, n) if A[r][c]), -1)
            assert piv >= 0, "Singular multiplication slice in GF(2^10)"
            A[c], A[piv] = A[piv], A[c]
            for r in range(n):
                if r != c and A[r][c]:
                    A[r] = [A[r][x] ^ A[c][x] for x in range(2 * n)]
        return [row[n:] for row in A]
    def mat_mul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(n)) & 1 for j in range(n)] for i in range(n)]
    M0_inv = gf2_inv(T[0])
    # Check M0_inv @ T[i] are pairwise commuting multiplication matrices generating GF(2^10)
    K1 = mat_mul(M0_inv, T[1])
    K2 = mat_mul(M0_inv, T[2])
    assert mat_mul(K1, K2) == mat_mul(K2, K1), "Multiplication algebra not commutative"
    # Check minimal poly of K1 on e_0 has full degree 10 (irreducible or primitive check via K1^(2^10) == K1 & K1^2 != K1, K1^(2^5) != K1)
    Kp = K1
    for step in range(1, 11):
        Kp = mat_mul(Kp, Kp)
        if step in (1, 2, 5):
            assert Kp != K1, f"K1 lies in proper subfield at step {step}"
    assert Kp == K1, "K1^{2^10} != K1 (not GF(2^10)!)"

def verify_qasm(qasm_path, m, ref_masks, expected_t, rng_trials=2000):
    allowed = {"cx", "cz", "s", "sdg", "z", "t"}
    lin = [1 << i for i in range(m)]
    c1 = [0] * m
    c2 = {}
    s3 = set()
    t_count = 0
    ops = []
    seen_qreg = False

    def add_phase(mask, w):
        nonlocal s3
        bits = [i for i in range(m) if (mask >> i) & 1]
        for i in bits:
            c1[i] = (c1[i] + w) & 7
        for a in range(len(bits)):
            ia = bits[a]
            for b in range(a + 1, len(bits)):
                ib = bits[b]
                c2[(ia, ib)] = (c2.get((ia, ib), 0) - 2 * w) & 7
                if w & 1:
                    for c in range(b + 1, len(bits)):
                        s3 ^= {(ia, ib, bits[c])}

    with open(qasm_path) as f:
        lines = f.readlines()

    for raw in lines:
        line = raw.strip()
        if not line or line.startswith(("OPENQASM", "include", "//")):
            continue
        if line.startswith("qreg"):
            mq = re.fullmatch(r"qreg\s+q\[(\d+)\];", line)
            assert mq and int(mq.group(1)) == m, f"Bad qreg: {line}"
            seen_qreg = True
            continue
        assert line.endswith(";"), f"Missing semicolon: {line}"
        op, rest = line[:-1].split(None, 1)
        assert op in allowed, f"Forbidden gate in {qasm_path}: {op}"
        args = [int(x) for x in re.findall(r"q\[(\d+)\]", rest)]
        assert all(0 <= a < m for a in args)
        if op == "cx":
            assert len(args) == 2 and args[0] != args[1]
            lin[args[1]] ^= lin[args[0]]
            ops.append((0, args[0], args[1]))
        elif op == "t":
            assert len(args) == 1
            add_phase(lin[args[0]], 1)
            t_count += 1
            ops.append((1, args[0]))
        elif op == "s":
            assert len(args) == 1
            add_phase(lin[args[0]], 2)
            ops.append((2, args[0]))
        elif op == "sdg":
            assert len(args) == 1
            add_phase(lin[args[0]], 6)
            ops.append((3, args[0]))
        elif op == "z":
            assert len(args) == 1
            add_phase(lin[args[0]], 4)
            ops.append((4, args[0]))
        elif op == "cz":
            assert len(args) == 2 and args[0] != args[1]
            la, lb = lin[args[0]], lin[args[1]]
            for i in range(m):
                if not ((la >> i) & 1):
                    continue
                for j in range(m):
                    if not ((lb >> j) & 1):
                        continue
                    if i == j:
                        c1[i] = (c1[i] + 4) & 7
                    else:
                        u, v = (i, j) if i < j else (j, i)
                        c2[(u, v)] = (c2.get((u, v), 0) + 4) & 7
            ops.append((5, args[0], args[1]))

    assert seen_qreg, "Missing qreg declaration"
    assert t_count == expected_t, f"T count {t_count} != {expected_t}"
    assert lin == [1 << i for i in range(m)], "Final qubit mapping != identity"

    c1_r, c2_r, s3_r = compute_sig_bitmask(m, ref_masks)
    assert c1 == c1_r, "Z_8 linear phase mismatch vs ref"
    for i in range(m):
        for j in range(i + 1, m):
            assert (c2.get((i, j), 0) & 7) == ((-2 * c2_r.get((i, j), 0)) & 7), f"Z_8 quadratic mismatch at {(i,j)}"
    assert s3 == s3_r, "Z_8 cubic mismatch vs ref"

    # Concrete gate-by-gate simulation on random computational basis states
    rng = random.Random(20261207)
    for _ in range(rng_trials):
        x = rng.getrandbits(m)
        y = x
        ph = 0
        for g in ops:
            tp = g[0]
            if tp == 0:
                if (y >> g[1]) & 1:
                    y ^= (1 << g[2])
            elif tp == 1:
                if (y >> g[1]) & 1:
                    ph += 1
            elif tp == 2:
                if (y >> g[1]) & 1:
                    ph += 2
            elif tp == 3:
                if (y >> g[1]) & 1:
                    ph += 6
            elif tp == 4:
                if (y >> g[1]) & 1:
                    ph += 4
            elif tp == 5:
                if ((y >> g[1]) & 1) and ((y >> g[2]) & 1):
                    ph += 4
        assert y == x, "Output basis state mismatch!"
        ph_ref = sum(1 for mask in ref_masks if (mask & x).bit_count() & 1)
        assert (ph & 7) == (ph_ref & 7), "Concrete Z_8 phase mismatch!"
    return t_count, len(ops)

def verify_one(spec, check_qasm=True):
    m_ref, ref_masks = load_ref_txt(os.path.join(HERE, spec["ref"]))
    m_cert, cert_masks, j = load_cert_masks(os.path.join(HERE, spec["cert"]))
    assert m_ref == m_cert == spec["m"]
    check_masks_valid(m_cert, cert_masks, spec["best_pub"], spec["circuit"])

    c1_n, c2_n, s3_n = compute_sig_bitmask(m_cert, cert_masks)
    c1_r, c2_r, s3_r = compute_sig_bitmask(m_ref, ref_masks)
    assert [x & 1 for x in c1_n] == [x & 1 for x in c1_r], "S1 mismatch"
    assert {k: v & 1 for k, v in c2_n.items() if v & 1} == {k: v & 1 for k, v in c2_r.items() if v & 1}, "S2 mismatch"
    assert s3_n == s3_r, "S3 mismatch"

    # Cross-check independent direct signature method
    s1_d, s2_d, s3_d = compute_sig_direct(m_cert, cert_masks)
    assert s1_d == [x & 1 for x in c1_r]
    assert s2_d == {k for k, v in c2_r.items() if v & 1}
    assert s3_d == s3_r

    if spec["is_gf2_10"]:
        verify_gf2_10_algebra(s3_n, m_cert)

    if check_qasm:
        tc, ng = verify_qasm(os.path.join(HERE, spec["qasm"]), m_cert, ref_masks, len(cert_masks), rng_trials=2000)
        return tc, ng
    return len(cert_masks), 0

def run_negative_controls():
    import tempfile
    s0 = SPECS[0]
    m, ref_masks = load_ref_txt(os.path.join(HERE, s0["ref"]))
    _, cert_masks, _ = load_cert_masks(os.path.join(HERE, s0["cert"]))
    _, _, s3_r = compute_sig_bitmask(m, ref_masks)

    def expect_fail(name, fn):
        try:
            fn()
        except AssertionError:
            print(f"  NEG PASS ({name})")
            return
        raise RuntimeError(f"Negative control {name} was NOT rejected!")

    # NC1: 1-bit flip in parity mask
    def nc1():
        bad = list(cert_masks)
        bad[0] ^= 1
        _, _, s3_b = compute_sig_bitmask(m, bad)
        assert s3_b == s3_r
    expect_fail("NC1_bitflip", nc1)

    # NC2: drop 1 row
    def nc2():
        bad = cert_masks[:-1]
        _, _, s3_b = compute_sig_bitmask(m, bad)
        assert s3_b == s3_r
    expect_fail("NC2_drop_row", nc2)

    # NC3: duplicate row
    def nc3():
        bad = list(cert_masks) + [cert_masks[0]]
        check_masks_valid(m, bad, 999, "NC3")
    expect_fail("NC3_dup_row", nc3)

    # NC4: inject zero row
    def nc4():
        bad = list(cert_masks) + [0]
        check_masks_valid(m, bad, 999, "NC4")
    expect_fail("NC4_zero_row", nc4)

    # NC5: tie threshold claimed as win
    def nc5():
        bad = list(range(1, s0["best_pub"] + 1))
        check_masks_valid(m, bad, s0["best_pub"], "NC5")
    expect_fail("NC5_tie_rejected", nc5)

    # NC6: corrupt QASM phase gate (drop an s or z/cz gate)
    def nc6():
        qtxt = open(os.path.join(HERE, s0["qasm"])).readlines()
        corrupted = []
        dropped = False
        for line in qtxt:
            if not dropped and line.strip().startswith(("s ", "sdg ", "z ", "cz ")):
                dropped = True
                continue
            corrupted.append(line)
        assert dropped
        with tempfile.NamedTemporaryFile("w", suffix=".qasm", delete=False) as tf:
            tf.writelines(corrupted)
            tp = tf.name
        try:
            verify_qasm(tp, m, ref_masks, len(cert_masks), rng_trials=50)
        finally:
            os.remove(tp)
    expect_fail("NC6_corrupt_qasm_clifford", nc6)

    # NC7: drop final cx uncompute in QASM
    def nc7():
        qtxt = open(os.path.join(HERE, s0["qasm"])).readlines()
        corrupted = []
        dropped = False
        for line in reversed(qtxt):
            if not dropped and line.strip().startswith("cx "):
                dropped = True
                continue
            corrupted.append(line)
        corrupted.reverse()
        assert dropped
        with tempfile.NamedTemporaryFile("w", suffix=".qasm", delete=False) as tf:
            tf.writelines(corrupted)
            tp = tf.name
        try:
            verify_qasm(tp, m, ref_masks, len(cert_masks), rng_trials=50)
        finally:
            os.remove(tp)
    expect_fail("NC7_broken_cnot_uncompute", nc7)

def main():
    t0 = time.time()
    verify_sha256sums()
    for spec in SPECS:
        tc, ng = verify_one(spec, check_qasm=True)
        cname, cm, cp = spec["circuit"], spec["m"], spec["best_pub"]
        print(f"PASS {cname}: m={cm}, T={tc} (< pub {cp}), total_gates={ng}")
    print("Running 7 planted negative controls...")
    run_negative_controls()
    print(f"ALL_PASS elapsed={time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
