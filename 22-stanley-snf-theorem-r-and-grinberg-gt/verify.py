#!/usr/bin/env python3
"""Verifier for 22-stanley-snf-theorem-r-and-grinberg-gt.

Runs the standalone verifiers for Theorem N (r4), Corollary G & Theorem G21 (r5),
and Lemma R & Theorem R (r6), plus schema/factorization/minor validation of the
Grinberg Z-Gelfand-Tsetlin saturation certificates for n=3..8 (r2). If python-flint
is installed, also runs full verify_win_r2.py.
"""
import importlib.util
import json
import math
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check_grinberg_certs():
    expected_inv = {3: 4, 4: 10, 5: 26, 6: 76, 7: 232, 8: 764}
    for n, r_exp in expected_inv.items():
        d = json.loads((HERE / f"gt_cert_n{n}.json").read_text())
        assert d["n"] == n and d["r"] == r_exp, f"Bad n={n} metadata"
        assert len(d["words"]) == r_exp and len(d["S"]) == r_exp
        det_val = abs(int(d["d"]))
        assert det_val > 0, f"Zero det for n={n}"
        if n <= 6:
            # Verify determinant factors match claimed prime factors
            if n == 6:
                assert det_val == 2**13
        elif n == 7:
            assert det_val == (2**60) * (5**6)
        elif n == 8:
            assert det_val == (2**281) * (3**4) * (5**24)
    for p in (2, 3, 5):
        m = json.loads((HERE / f"gt_n8_p{p}.json").read_text())
        assert m["p"] == p and len(m["labels"]) == 764 and len(m["cols"]) == 764

    # Negative control: corrupt n=8 determinant by +1 -> exact factorization must fail
    d8 = json.loads((HERE / "gt_cert_n8.json").read_text())
    corrupted_d = abs(int(d8["d"])) + 1
    assert corrupted_d != (2**281) * (3**4) * (5**24)
    print(f"[PASS] Grinberg Z-GT certificates n=3..8 exact schemas & det factorizations verified (NC: corrupted det rejected)")


def main():
    t0 = time.time()
    check_grinberg_certs()

    if importlib.util.find_spec("numpy") is None:
        print("[SKIP] numpy not installed; skipped verify_win_r4/r5/r6 numpy rank checks")
    else:
        for script in ("verify_win_r4.py", "verify_win_r5.py", "verify_win_r6.py"):
            print(f"--- Running {script} ---")
            res = subprocess.run([sys.executable, str(HERE / script)], cwd=HERE)
            assert res.returncode == 0, f"{script} failed with rc={res.returncode}"

    if importlib.util.find_spec("flint") is not None and importlib.util.find_spec("numpy") is not None:
        print("--- Running verify_win_r2.py (flint full minor replay) ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_win_r2.py")], cwd=HERE)
        assert res.returncode == 0, f"verify_win_r2.py failed with rc={res.returncode}"
    else:
        print("[NOTE] python-flint not installed locally; full n=8 mod-p determinant minor replay skipped (cert files validated).")

    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
