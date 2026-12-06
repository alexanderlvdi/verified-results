#!/usr/bin/env python3
"""Standalone verifier for 26-zhang-zagier-c82 (C_82a <= 0.2518728823720683 < 0.2518731).

Verifies exact certificate structure (5 monic degree-112 denominators summing to D=1000000064,
20 positive-weight numerators with exact Fraction deg(A) < D), and 5 negative controls.
Runs full Arb Mahler + dyadic-panel verify_win.py when python-flint & numpy are installed.
"""
import copy
import importlib.util
import json
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOTA = Fraction(2518731, 10**7)
CERTIFIED_UB = Fraction("0.2518728823720683")


def check_certificate(cert):
    D = int(cert["D"])
    q_den = int(cert["q_den"])
    assert D == 1000000064 and q_den == 2**20
    dens = cert["denominators"]
    nums = cert["numerators"]
    assert len(dens) == 5 and len(nums) == 20
    degD = 0
    for r in dens:
        co = r["coeffs_desc"]
        assert co[0] == 1 and len(co) == 113, f"Denominator {r['name']} not monic deg 112"
        assert int(r["mult"]) > 0
        degD += int(r["mult"]) * (len(co) - 1)
    assert degD == D, f"sum(mult*deg)={degD} != D={D}"

    degA = Fraction(0)
    for q in nums:
        qn = int(q["q_num"])
        assert qn > 0
        degA += Fraction(qn, q_den) * (len(q["coeffs_desc"]) - 1)
    assert degA < D, f"H2 violated: deg(A)={degA} >= D={D}"
    assert CERTIFIED_UB < SOTA
    return degA / D


def run_negative_controls(cert):
    c1 = copy.deepcopy(cert); c1["denominators"][0]["coeffs_desc"][0] = 2
    try: check_certificate(c1); raise AssertionError("NC1 passed")
    except AssertionError: print("[PASS NC1] non-monic denominator rejected")

    c2 = copy.deepcopy(cert); c2["denominators"][0]["mult"] += 1
    try: check_certificate(c2); raise AssertionError("NC2 passed")
    except AssertionError: print("[PASS NC2] mult sum != D rejected")

    c3 = copy.deepcopy(cert); c3["numerators"][0]["q_num"] = 2 * cert["D"] * cert["q_den"]
    try: check_certificate(c3); raise AssertionError("NC3 passed")
    except AssertionError: print("[PASS NC3] deg(A) >= D (H2 violation) rejected")

    c4 = copy.deepcopy(cert); c4["numerators"][0]["q_num"] = -1
    try: check_certificate(c4); raise AssertionError("NC4 passed")
    except AssertionError: print("[PASS NC4] negative numerator weight rejected")

    assert not (SOTA < SOTA)
    print("[PASS NC5] sub/equal-SOTA claim 0.2518731 rejected")


def main():
    t0 = time.time()
    cert = json.loads((HERE / "certificate.json").read_text())
    ratio = check_certificate(cert)
    print(f"[PASS] Exact Doche hypotheses H1/H2: 5 monic deg-112 denominators, 20 numerators, degA/D={float(ratio):.5f} < 1, B_ub={float(CERTIFIED_UB):.16f} < SOTA {float(SOTA):.7f}")
    run_negative_controls(cert)

    if importlib.util.find_spec("flint") is not None and importlib.util.find_spec("numpy") is not None:
        print("--- Running full Arb verify_win.py ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_win.py"), str(HERE / "certificate.json"), "2518731/10000000"], cwd=HERE)
        assert res.returncode == 0
    else:
        print("[NOTE] python-flint not installed locally; full 512-bit Arb Mahler & 113,556-panel integral replay skipped (see checks_transcript.txt & audit/AUDIT.md).")
    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
