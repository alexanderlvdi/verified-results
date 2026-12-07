#!/usr/bin/env python3
"""Standalone exact verifier (zero shared search code) for binary constant-weight
code A(30, 10, 15) >= 1504 vs Brouwer's live lower bound 1458.
Checks SHA256SUMS, exact weight 15, uniqueness, all-pairs Hamming distance >= 10
via both NumPy Gram matrix and pure-Python cross-check, strict beat > 1458,
and 6 planted negative controls.
"""
import hashlib
import os
import sys
import time
import numpy as np

PKG_DIR = os.path.dirname(os.path.abspath(__file__))
N_BITS = 30
D_MIN = 10
WEIGHT = 15
LIVE_LB = 1458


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


def verify_words(words, n=N_BITS, d=D_MIN, w=WEIGHT, lb=LIVE_LB):
    if len(words) < 2:
        return False, "too few codewords"
    if any(len(s) != n or set(s) - {"0", "1"} for s in words):
        return False, "bad format or length"
    if len(set(words)) != len(words):
        return False, "duplicate codeword"
    if any(s.count("1") != w for s in words):
        return False, "wrong weight"

    A = np.array([[c == "1" for c in s] for s in words], dtype=np.int32)
    G = A @ A.T
    D = 2 * w - 2 * G
    np.fill_diagonal(D, n + 1)
    md = int(D.min())
    if md < d:
        return False, f"min distance {md} < {d}"

    ints = [int(x, 2) for x in words]
    md2 = min((a ^ b).bit_count() for i, a in enumerate(ints) for b in ints[i + 1 :])
    if md2 != md:
        return False, f"cross-check mismatch {md2} vs {md}"

    if len(words) <= lb:
        return False, f"size {len(words)} not strictly > LB {lb}"
    return True, f"OK: A({n},{d},{w}) >= {len(words)} > LB={lb}, exact min_dist={md}"


def main():
    t0 = time.time()
    check_sha256sums()
    cert_path = os.path.join(PKG_DIR, "certs", "A_30_10_15_1504.txt")
    with open(cert_path) as f:
        words = [line.strip() for line in f if line.strip()]

    ok, msg = verify_words(words)
    print(f"REAL certs/A_30_10_15_1504.txt: {ok} | {msg}", flush=True)
    all_ok = ok

    controls = [
        ("duplicate_word", words[:-1] + [words[0]]),
        ("wrong_weight", ["1" * N_BITS] + words[1:]),
        ("close_pair_bitflip", [words[0], ("0" if words[0][0] == "1" else "1") + words[0][1:]] + words[2:]),
        ("sub_sota_tie_1458", words[:LIVE_LB]),
        ("truncated_length", [words[0][:-1]] + words[1:]),
        ("bad_char", ["X" + words[0][1:]] + words[1:]),
    ]
    for name, cw in controls:
        nok, nmsg = verify_words(cw)
        passed = not nok
        print(f"  NEG {name}: {'REJECTED (pass)' if passed else 'ACCEPTED (FAIL)'} -- {nmsg}", flush=True)
        all_ok &= passed

    print(f"ALL_PASS={all_ok} elapsed={time.time() - t0:.2f}s", flush=True)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
