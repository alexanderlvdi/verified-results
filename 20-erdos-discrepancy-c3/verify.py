#!/usr/bin/env python3
"""Standalone pure-stdlib dual-engine verifier for 20-erdos-discrepancy-c3 (a(3) >= 165,750)."""
import hashlib
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED_SHA256 = "403617632d1b467ef28b29b0ffb637ee963f5efde711799cebe177e857b0c63a"


def read_signs(path: Path):
    txt = path.read_text(encoding="utf-8").strip()
    assert set(txt) <= {"+", "-", "\n", "\r"}
    return [1 if ch == "+" else -1 for ch in txt if ch in "+-"]


def check_discrepancy_loop(xs, C=3):
    N = len(xs)
    max_disc = 0
    worst = None
    for d in range(1, N + 1):
        s = 0
        for m in range(d - 1, N, d):
            s += xs[m]
            a = abs(s)
            if a > max_disc:
                max_disc = a
                worst = (d, (m + 1) // d, s)
            if a > C:
                return False, max_disc, (d, (m + 1) // d, s)
    return True, max_disc, worst


def check_discrepancy_slice(xs, C=3):
    N = len(xs)
    max_abs = 0
    for d in range(1, N + 1):
        acc = 0
        for v in xs[d - 1 :: d]:
            acc += v
            if acc > max_abs:
                max_abs = acc
            elif -acc > max_abs:
                max_abs = -acc
            if acc > C or acc < -C:
                return False, max_abs, d
    return True, max_abs, None


def run_negative_controls(xs, C=3):
    c1 = list(xs); c1[100] *= -1
    ok1, _, w1 = check_discrepancy_loop(c1, C)
    assert not ok1
    print(f"[PASS NC1] flip idx 100 rejected at {w1}")

    c2 = list(xs); c2[len(xs) // 2] *= -1
    ok2, _, w2 = check_discrepancy_loop(c2, C)
    assert not ok2
    print(f"[PASS NC2] flip middle rejected at {w2}")

    c3 = list(xs); c3[-50:] = [1] * 50
    ok3, _, w3 = check_discrepancy_loop(c3, C)
    assert not ok3
    print(f"[PASS NC3] all +1 tail rejected at {w3}")

    ok4, _, w4 = check_discrepancy_loop(xs, C - 1)
    assert not ok4
    print(f"[PASS NC4] stricter C=2 bound rejected at {w4}")

    c5 = list(xs); c5[-1] *= -1
    ok5, _, w5 = check_discrepancy_loop(c5, C)
    if ok5:
        c5[-10:] = [1] * 10
        ok5, _, w5 = check_discrepancy_loop(c5, C)
    assert not ok5
    print(f"[PASS NC5] tail corruption rejected at {w5}")


def main():
    t0 = time.time()
    seq_path = HERE / "sequence_n165750.txt"
    sha = hashlib.sha256(seq_path.read_bytes()).hexdigest()
    assert sha == EXPECTED_SHA256, f"SHA256 mismatch: {sha}"

    xs = read_signs(seq_path)
    assert len(xs) == 165750
    ok1, md1, worst = check_discrepancy_loop(xs, C=3)
    assert ok1 and md1 <= 3
    ok2, md2, _ = check_discrepancy_slice(xs, C=3)
    assert ok2 and md2 == md1
    print(f"[PASS] Dual-engine check N={len(xs)} max_abs={md1} worst={worst} sha256={sha[:12]}")
    run_negative_controls(xs, C=3)
    print(f"VERDICT: PASS (a(3) >= 165750) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
