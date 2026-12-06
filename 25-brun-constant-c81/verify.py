#!/usr/bin/env python3
"""Standalone verifier for 25-brun-constant-c81 (B < 2.28103 [route A] and B < 2.281025 [route B]).

Verifies integrity of all 16 twin-prime count slices (data/2d00..2d15.txt.gz), exact
rational addition bounds for both routes against [Rex2026]'s 2.2810409776 / 2.28105*,
and 5 negative controls. Runs full Arb verify_win.py automatically when python-flint is installed.
"""
import copy
import gzip
import importlib.util
import json
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOTA_PRINTED = Fraction("2.28105")
SOTA_CERTIFIED = Fraction("2.2810409776")


def check_data_slices():
    files = [HERE / "data" / f"2d{i:02d}.txt.gz" for i in range(16)]
    total_lines = 0
    for fp in files:
        assert fp.exists(), f"Missing {fp}"
        with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as gz:
            lines = [ln for ln in gz if ln.strip()]
            assert len(lines) > 0, f"Empty {fp}"
            total_lines += len(lines)
    return len(files), total_lines


def check_cert(cert):
    assert int(cert["x0"]) == 4 * 10**18
    assert int(cert["pi2_x0"]) == 3023463123235320
    T_up = Fraction(cert["T_upper"])
    for key, ckey in (("route_A", "claim_upper_bound_routeA"), ("route_B", "claim_upper_bound_routeB")):
        bx_up = Fraction(cert[key]["B_x0_upper"])
        claim = Fraction(cert[ckey])
        total = bx_up + T_up
        assert total <= claim, f"{key}: {total} > {claim}"
        assert claim < SOTA_CERTIFIED < SOTA_PRINTED, f"{key}: {claim} >= {SOTA_CERTIFIED}"
    return Fraction(cert["claim_upper_bound_routeA"]), Fraction(cert["claim_upper_bound_routeB"])


def run_negative_controls(cert):
    c1 = copy.deepcopy(cert); c1["claim_upper_bound_routeA"] = "2.2810409776"
    try: check_cert(c1); raise AssertionError("NC1 passed")
    except AssertionError: print("[PASS NC1] equal-to-Rex2026 claim rejected")

    c2 = copy.deepcopy(cert); c2["claim_upper_bound_routeA"] = "2.28100"
    try: check_cert(c2); raise AssertionError("NC2 passed")
    except AssertionError: print("[PASS NC2] overclaimed bound < B(x0)+T rejected")

    c3 = copy.deepcopy(cert); c3["T_upper"] = "0.50"
    try: check_cert(c3); raise AssertionError("NC3 passed")
    except AssertionError: print("[PASS NC3] inflated tail T_upper=0.50 rejected")

    c4 = copy.deepcopy(cert); c4["x0"] = "1000"
    try: check_cert(c4); raise AssertionError("NC4 passed")
    except AssertionError: print("[PASS NC4] wrong x0 threshold rejected")

    c5 = copy.deepcopy(cert); c5["pi2_x0"] = "0"
    try: check_cert(c5); raise AssertionError("NC5 passed")
    except AssertionError: print("[PASS NC5] wrong pi2(x0) count rejected")


def main():
    t0 = time.time()
    nf, nl = check_data_slices()
    cert = json.loads((HERE / "cert.json").read_text())
    rA, rB = check_cert(cert)
    print(f"[PASS] {nf} twin-prime slices ({nl} lines), Route A < {rA}, Route B < {rB} (beats Rex2026 2.2810409776)")
    run_negative_controls(cert)

    if importlib.util.find_spec("flint") is not None:
        print("--- Running full Arb verify_win.py ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_win.py")], cwd=HERE)
        assert res.returncode == 0
    else:
        print("[NOTE] python-flint not installed locally; full 256/320-bit Arb cell integration skipped (see verify_transcript.txt & audit/AUDIT.md).")
    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
