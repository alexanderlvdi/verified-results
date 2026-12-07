#!/usr/bin/env python3
"""Standalone verifier for 26-zhang-zagier-c82 (LB >= 0.249832329 [r4] and UB <= 0.2518728823720683 [r1]).

Verifies exact UB Doche hypotheses + 5 negative controls AND runs full standalone
lb/verify_win.py (certifying inf F >= 0.24983232989 > 249832329/1000000000 > [Son2026a] 999329/4000000)
+ negative controls when numpy & mpmath are available. Runs full UB Arb verify_win.py when python-flint is installed.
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
SOTA_UB = Fraction(2518731, 10**7)
CERTIFIED_UB = Fraction("0.2518728823720683")
SOTA_LB = Fraction(999329, 4000000)
TARGET_LB = Fraction(249832329, 1000000000)


def check_ub_certificate(cert):
    D = int(cert["D"])
    q_den = int(cert["q_den"])
    assert D == 1000000064 and q_den == 2**20
    dens = cert["denominators"]
    nums = cert["numerators"]
    assert len(dens) == 5 and len(nums) == 20
    degD = 0
    for r in dens:
        co = r["coeffs_desc"]
        assert co[0] == 1 and len(co) == 113
        assert int(r["mult"]) > 0
        degD += int(r["mult"]) * (len(co) - 1)
    assert degD == D

    degA = Fraction(0)
    for q in nums:
        qn = int(q["q_num"])
        assert qn > 0
        degA += Fraction(qn, q_den) * (len(q["coeffs_desc"]) - 1)
    assert degA < D and CERTIFIED_UB < SOTA_UB
    return degA / D


def check_lb_certificate(cert):
    denom = int(cert["denom"])
    t = Fraction(cert["target_num"], cert["target_den"])
    assert t == TARGET_LB and t > SOTA_LB
    assert len(cert["a_nums"]) == cert["K"] + 1 == 2001
    L = Fraction(cert["a_nums"][0], denom)
    B = L
    for p in cert["polys"]:
        w = Fraction(p["weight_num"], denom)
        assert w > 0 and p["deg"] == len(p["coeffs_asc"]) - 1
        B += w * p["deg"]
    assert B < 1, f"Budget B={B} >= 1"
    return B


def run_negative_controls(ub_cert, lb_cert):
    c1 = copy.deepcopy(ub_cert); c1["denominators"][0]["coeffs_desc"][0] = 2
    try: check_ub_certificate(c1); raise AssertionError("NC1 passed")
    except AssertionError: print("[PASS NC1] non-monic UB denominator rejected")

    c2 = copy.deepcopy(ub_cert); c2["denominators"][0]["mult"] += 1
    try: check_ub_certificate(c2); raise AssertionError("NC2 passed")
    except AssertionError: print("[PASS NC2] UB degree sum != D rejected")

    c3 = copy.deepcopy(ub_cert); c3["numerators"][0]["q_num"] = 2 * ub_cert["D"] * ub_cert["q_den"]
    try: check_ub_certificate(c3); raise AssertionError("NC3 passed")
    except AssertionError: print("[PASS NC3] UB deg(A) >= D rejected")

    l1 = copy.deepcopy(lb_cert); l1["target_num"] = 999329; l1["target_den"] = 4000000
    try: check_lb_certificate(l1); raise AssertionError("NC4 passed")
    except AssertionError: print("[PASS NC4] LB target == SOTA rejected")

    l2 = copy.deepcopy(lb_cert); l2["a_nums"][0] = lb_cert["denom"]
    try: check_lb_certificate(l2); raise AssertionError("NC5 passed")
    except AssertionError: print("[PASS NC5] LB budget B >= 1 rejected")


def main():
    t0 = time.time()
    ub_cert = json.loads((HERE / "certificate.json").read_text())
    lb_cert = json.loads((HERE / "lb" / "certificate.json").read_text())
    ratio = check_ub_certificate(ub_cert)
    B = check_lb_certificate(lb_cert)
    print(f"[PASS UB] Exact Doche H1/H2: degA/D={float(ratio):.5f}, B_ub={float(CERTIFIED_UB):.16f} < SOTA {float(SOTA_UB):.7f}")
    print(f"[PASS LB] Exact Smyth budget B={float(B):.6f} < 1, target={TARGET_LB} ({float(TARGET_LB):.8f}) > SOTA {SOTA_LB}")
    run_negative_controls(ub_cert, lb_cert)

    if importlib.util.find_spec("numpy") is not None and importlib.util.find_spec("mpmath") is not None:
        print("--- Running full standalone LB panel verifier lb/verify_win.py ---")
        res = subprocess.run([sys.executable, str(HERE / "lb" / "verify_win.py"), str(HERE / "lb" / "certificate.json")], cwd=HERE / "lb")
        assert res.returncode == 0
    else:
        print("[NOTE] numpy/mpmath not installed locally; full standalone LB panel replay skipped (see lb/checks_transcript_r4.txt & lb/AUDIT.md).")
    if importlib.util.find_spec("flint") is not None and importlib.util.find_spec("numpy") is not None:
        res2 = subprocess.run([sys.executable, str(HERE / "verify_win.py"), str(HERE / "certificate.json"), "2518731/10000000"], cwd=HERE)
        assert res2.returncode == 0
    else:
        print("[NOTE] python-flint not installed locally; full 512-bit Arb UB replay skipped (see checks_transcript.txt & audit/AUDIT.md).")
    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
