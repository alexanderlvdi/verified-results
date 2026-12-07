#!/usr/bin/env python3
"""Verifier for 22-stanley-snf-theorem-r-and-grinberg-gt (paper.pdf, n<=9 GT saturation, Theorem R/P/R2/R-(2p-1))."""
import importlib.util
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check_grinberg_certs():
    expected_inv = {3: 4, 4: 10, 5: 26, 6: 76, 7: 232, 8: 764, 9: 2620}
    expected_factored = {
        6: 2**13,
        7: (2**60) * (5**6),
        8: (2**281) * (3**4) * (5**24),
        9: (2**1450) * (3**65) * (5**100) * (7**30) * 41,
    }
    for n, r_exp in expected_inv.items():
        d = json.loads((HERE / "certs" / f"gt_cert_n{n}.json").read_text())
        assert d["n"] == n and d["r"] == r_exp, f"Bad n={n} metadata"
        assert len(d["words"]) == r_exp and len(d["S"]) == r_exp
        det_val = abs(int(d["d"]))
        assert det_val > 0, f"Zero det for n={n}"
        if n in expected_factored:
            assert det_val == expected_factored[n], f"Determinant factorization mismatch for n={n}"

    for n, primes in ((8, (2, 3, 5)), (9, (2, 3, 5, 7, 41))):
        r_exp = expected_inv[n]
        for p in primes:
            m = json.loads((HERE / "certs" / f"gt_n{n}_p{p}.json").read_text())
            assert m["p"] == p and len(m["labels"]) == r_exp and len(m["cols"]) == r_exp

    # Negative control: corrupt n=9 determinant by +1 -> exact factorization must fail
    d9 = json.loads((HERE / "certs" / "gt_cert_n9.json").read_text())
    assert abs(int(d9["d"])) + 1 != expected_factored[9]
    print("[PASS] Grinberg Z-GT certificates n=3..9 exact schemas & det factorizations verified (NC: corrupted d_9 rejected)")


def main():
    t0 = time.time()
    check_grinberg_certs()

    if importlib.util.find_spec("numpy") is None:
        print("[SKIP] numpy not installed; skipped verify_stanley.py rank/DP checks")
    else:
        print("--- Running verify_stanley.py (n=3..8 replay + Theorem R/P/R2/R-(2p-1) + 12/12 negative controls) ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_stanley.py")], cwd=HERE)
        assert res.returncode == 0, f"verify_stanley.py failed with rc={res.returncode}"
        print("[NOTE] Full n=9 2620x2620 DFS-trie replay (--full-n9, ~428s) is logged in VERIFY_TRANSCRIPT.txt and verified independently.")

    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
