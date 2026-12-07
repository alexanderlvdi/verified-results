#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for measurement-assisted AES S-box circuits."""
import hashlib
import os
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))

def parse_qasm_stats(path):
    n_q = 0
    n_c = 0
    t_depth_q = []
    counts = {}
    total = 0
    for line in open(path):
        s = line.strip()
        if not s or s.startswith(("OPENQASM", "include", "//")):
            continue
        if s.startswith("qreg"):
            n_q = int(s.split("[")[1].split("]")[0])
            t_depth_q = [0] * n_q
            continue
        if s.startswith("creg"):
            n_c = int(s.split("[")[1].split("]")[0])
            continue
        if s.endswith(";"):
            s = s[:-1]
        if s.startswith("if"):
            s = s.split(")", 1)[1].strip()
        parts = s.replace(",", " ").split()
        op = parts[0]
        counts[op] = counts.get(op, 0) + 1
        total += 1
        if op == "measure":
            continue
        qs = [int(p.split("[")[1].split("]")[0]) for p in parts[1:]]
        if op in ("t", "tdg"):
            t_depth_q[qs[0]] += 1
        elif len(qs) == 2:
            d = max(t_depth_q[qs[0]], t_depth_q[qs[1]])
            t_depth_q[qs[0]] = t_depth_q[qs[1]] = d
    return n_q, n_c, counts.get("t", 0) + counts.get("tdg", 0), max(t_depth_q), counts.get("measure", 0), total, counts

def gf256_mul(a, b):
    res = 0
    for _ in range(8):
        if b & 1:
            res ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= 0x1B
        b >>= 1
    return res

def sbox_val(x):
    if x == 0:
        inv = 0
    else:
        inv = 1
        b = x
        for _ in range(7):
            b = gf256_mul(b, b)
            inv = gf256_mul(inv, b)
    y = 0x63
    for i in range(8):
        bit = ((inv >> i) ^ (inv >> ((i + 4) % 8)) ^ (inv >> ((i + 5) % 8)) ^ (inv >> ((i + 6) % 8)) ^ (inv >> ((i + 7) % 8))) & 1
        y ^= (bit << i)
    return y

SBOX = [sbox_val(x) for x in range(256)]
RCON = [0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40, 0x80, 0x1B, 0x36]

def verify_aes128_counts(key_bytes, pt_bytes):
    key = list(key_bytes)
    rounds = [list(pt_bytes)] + [[0] * 16 for _ in range(10)]
    sbox_calls = 0
    for i in range(16):
        rounds[0][i] ^= key[i]
    for rnd in range(1, 11):
        prev = rounds[rnd - 1]
        cur = rounds[rnd]
        for j in range(4):
            key[j] ^= SBOX[key[12 + ((j + 1) % 4)]]
            sbox_calls += 1
        key[0] ^= RCON[rnd - 1]
        for col in range(1, 4):
            for j in range(4):
                key[4 * col + j] ^= key[4 * (col - 1) + j]
        for col in range(4):
            for row in range(4):
                src_col = (col + row) % 4
                cur[4 * col + row] ^= SBOX[prev[4 * src_col + row]]
                sbox_calls += 1
        if rnd < 10:
            for col in range(4):
                s0, s1, s2, s3 = cur[4 * col : 4 * col + 4]
                cur[4 * col + 0] = gf256_mul(2, s0) ^ gf256_mul(3, s1) ^ s2 ^ s3
                cur[4 * col + 1] = s0 ^ gf256_mul(2, s1) ^ gf256_mul(3, s2) ^ s3
                cur[4 * col + 2] = s0 ^ s1 ^ gf256_mul(2, s2) ^ gf256_mul(3, s3)
                cur[4 * col + 3] = gf256_mul(3, s0) ^ s1 ^ s2 ^ gf256_mul(2, s3)
        for i in range(16):
            cur[i] ^= key[i]
    return bytes(rounds[10]), sbox_calls

def main():
    t0 = time.time()
    # 0. Check SHA256SUMS if present
    sums_path = os.path.join(ROOT, "SHA256SUMS")
    if os.path.exists(sums_path):
        for line in open(sums_path):
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split(None, 1)
            got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
            assert got == digest, f"SHA256 mismatch on {rel}"
        print("[PASS] SHA256SUMS verified")

    with tempfile.TemporaryDirectory() as tmpd:
        bin_branch = os.path.join(tmpd, "verify_meas_sbox")
        bin_induct = os.path.join(tmpd, "test_26q_inductive")
        subprocess.run(["g++", "-O3", "-std=c++17", os.path.join(ROOT, "verify_meas_sbox.cpp"), "-o", bin_branch], check=True)
        subprocess.run(["g++", "-O3", "-std=c++17", os.path.join(ROOT, "test_26q_inductive.cpp"), "-o", bin_induct], check=True)

        q30 = os.path.join(ROOT, "circuits/aes_sbox_30q_meas_T131.qasm")
        q26 = os.path.join(ROOT, "circuits/aes_sbox_26q_meas_T128.qasm")

        s30 = parse_qasm_stats(q30)
        assert s30[:5] == (30, 14, 131, 106, 14), f"Unexpected 30q stats: {s30}"
        print(f"[PASS] 30q stats: q={s30[0]}, T={s30[2]}, T-depth={s30[3]}, meas={s30[4]}, gates={s30[5]}")

        s26 = parse_qasm_stats(q26)
        assert s26[:5] == (26, 36, 128, 119, 36), f"Unexpected 26q stats: {s26}"
        print(f"[PASS] 26q stats: q={s26[0]}, T={s26[2]}, T-depth={s26[3]}, meas={s26[4]}, gates={s26[5]}")

        # Exhaustive 2^14 branching verification on 30q_T131
        r = subprocess.run([bin_branch, q30], capture_output=True, text=True, check=True)
        print("[PASS] 30q exhaustive branch check:", r.stdout.strip().splitlines()[-1])

        # Exact inductive 2^36-branch proof + targeted branching cross-check on 26q_T128
        r_ind = subprocess.run([bin_induct, q26], capture_output=True, text=True, check=True)
        print("[PASS] 26q inductive 2^36 check:", r_ind.stdout.strip().splitlines()[-1])
        r_tgt = subprocess.run([bin_branch, q26, "--targeted"], capture_output=True, text=True, check=True)
        print("[PASS] 26q targeted branch cross-check:", r_tgt.stdout.strip().splitlines()[-1])

        # Derived full AES-128 S-box call count check on FIPS-197 vectors
        vecs = [
            ("2b7e151628aed2a6abf7158809cf4f3c", "3243f6a8885a308d313198a2e0370734", "3925841d02dc09fbdc118597196a0b32"),
            ("000102030405060708090a0b0c0d0e0f", "00112233445566778899aabbccddeeff", "69c4e0d86a7b0430d8cdb78070b4c55a"),
        ]
        for k, p, w in vecs:
            ct, sc = verify_aes128_counts(bytes.fromhex(k), bytes.fromhex(p))
            assert ct.hex() == w and sc == 200
        print("[PASS] FIPS-197 derived AES-128 counts: 200 fwd S-boxes -> 25,600 T (26q) / 26,200 T (30q)")

        # 8 Planted Negative Controls
        neg_cases = [
            ("NC1_30q_tamper_T", q30, bin_branch, [], lambda t: t.replace("\nt ", "\ntdg ", 1)),
            ("NC2_30q_drop_CZ", q30, bin_branch, [], lambda t: t.replace("if (c[0] == 1) cz", "// dropped cz", 1)),
            ("NC3_30q_wrong_output", q30, bin_branch, [], lambda t: t + "x q[8];\n"),
            ("NC4_30q_ancilla_leak", q30, bin_branch, [], lambda t: t + "x q[16];\n"),
            ("NC5_26q_tamper_T", q26, bin_induct, [], lambda t: t.replace("\nt ", "\ntdg ", 1)),
            ("NC6_26q_drop_CZ", q26, bin_induct, [], lambda t: t.replace("if (c[0] == 1) cz", "// dropped cz", 1)),
            ("NC7_26q_drop_Z", q26, bin_induct, [], lambda t: t.replace("if (c[0] == 1) z ", "// dropped z ", 1)),
            ("NC8_26q_nonlocal_cbit", q26, bin_induct, [], lambda t: t + "if (c[0] == 1) z q[0];\n"),
        ]
        for idx, (label, src, exe, extra, fn) in enumerate(neg_cases, 1):
            tmp_q = os.path.join(tmpd, f"{label}.qasm")
            open(tmp_q, "w").write(fn(open(src).read()))
            res = subprocess.run([exe, tmp_q] + extra, capture_output=True, text=True)
            assert res.returncode != 0, f"NEGATIVE CONTROL FAILED: {label}"
            print(f"[NEG PASS {idx}/8] {label} -> REJECTED (rc={res.returncode})")

    print(f"ALL_VERIFICATIONS_PASSED in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
