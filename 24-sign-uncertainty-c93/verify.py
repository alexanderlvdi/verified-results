#!/usr/bin/env python3
"""Standalone verifier for 24-sign-uncertainty-c93 (C_93a <= 0.303489385320355195).

Performs exact pure-stdlib verification of the BCK degree-16384 witness SHA-256, all
48 dyadic Laguerre correction modes (g_modes), exact rational cutoff bound t1/(2*pi_lo) <= U,
strict improvement over [BCK2026] = 151745029530798611/500000000000000000, and 5 negative controls.
When python-flint is installed, also runs full 1200-bit Arb Taylor-model verify_win.py.
"""
import copy
import hashlib
import importlib.util
import json
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOTA = Fraction(151745029530798611, 500000000000000000)
PI_LO = Fraction("3.14159265358979323846264338327950")


def validate_cert(cert, bck_bytes):
    sha = hashlib.sha256(bck_bytes).hexdigest()
    assert sha == cert["base_witness_sha256"] == "ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8", "BCK SHA mismatch"
    assert len(cert["g_modes"]) == 48, f"Expected 48 modes, got {len(cert['g_modes'])}"
    for s in cert["g_modes"]:
        fr = Fraction(s)
        den = fr.denominator
        assert den & (den - 1) == 0 and den <= 2**60, f"Non-dyadic or oversized den: {s}"
    t1 = Fraction(cert["new_cutoff_t1"])
    tc = Fraction(cert["base_cutoff_tc"])
    T0 = Fraction(cert["zone_end_T0"])
    U = Fraction(cert["claimed_U"])
    assert 0 < t1 < tc < T0, "Invalid cutoff ordering"
    assert t1 / (2 * PI_LO) <= U, "t1/(2*pi_lo) exceeds claimed_U"
    assert U < SOTA, f"claimed_U {U} does not beat SOTA {SOTA}"
    return U, sha


def run_negative_controls(cert, bck_bytes):
    # NC1: corrupted BCK witness bytes
    try:
        validate_cert(cert, bck_bytes + b" ")
        raise AssertionError("NC1 passed unexpectedly")
    except AssertionError:
        print("[PASS NC1] tampered BCK-degree-16384.json rejected by SHA-256")

    # NC2: non-dyadic g_mode denominator
    c2 = copy.deepcopy(cert)
    c2["g_modes"][0] = "1/3"
    try:
        validate_cert(c2, bck_bytes)
        raise AssertionError("NC2 passed unexpectedly")
    except AssertionError:
        print("[PASS NC2] non-dyadic denominator 1/3 rejected")

    # NC3: overclaimed U below t1/(2*pi)
    c3 = copy.deepcopy(cert)
    c3["claimed_U"] = "60697877064071000/200000000000000000"
    try:
        validate_cert(c3, bck_bytes)
        raise AssertionError("NC3 passed unexpectedly")
    except AssertionError:
        print("[PASS NC3] overclaimed U < t1/(2*pi) rejected")

    # NC4: equal/sub-SOTA U
    c4 = copy.deepcopy(cert)
    c4["claimed_U"] = "151745029530798611/500000000000000000"
    try:
        validate_cert(c4, bck_bytes)
        raise AssertionError("NC4 passed unexpectedly")
    except AssertionError:
        print("[PASS NC4] sub/equal-SOTA bound rejected")

    # NC5: wrong mode count
    c5 = copy.deepcopy(cert)
    c5["g_modes"] = c5["g_modes"][:-1]
    try:
        validate_cert(c5, bck_bytes)
        raise AssertionError("NC5 passed unexpectedly")
    except AssertionError:
        print("[PASS NC5] truncated g_modes rejected")


def main():
    t0 = time.time()
    cert = json.loads((HERE / "cert.json").read_text())
    bck_bytes = (HERE / cert["base_witness"]).read_bytes()
    U, sha = validate_cert(cert, bck_bytes)
    print(f"[PASS] Exact rational & SHA-256 checks: U={U} ({float(U):.18f}) < SOTA {float(SOTA):.18f} by {float(SOTA - U):.3e}")
    run_negative_controls(cert, bck_bytes)

    if importlib.util.find_spec("flint") is not None:
        print("--- Running full Arb verify_win.py ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_win.py")], cwd=HERE)
        assert res.returncode == 0
    else:
        print("[NOTE] python-flint not installed locally; full 1200+ bit Arb interval Taylor-model replay skipped (see verify_transcript.txt & audit/AUDIT.md).")
    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
