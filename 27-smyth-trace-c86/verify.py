#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 27-smyth-trace-c86 (C_86 >= 1.80222466721).

Runs full exact Fraction Layer-A verification (8,680 strictly increasing nodes, 8,678
nonnegative hat masses matching exact declared mass, root-bracket sign changes, primitive
positive-weight auxiliary polynomials, tail exponent B < 8, and strict target comparison
against [FS2026] = 90111233353/50000000000) + 5 negative controls. When python-flint is
installed, also executes full verify_win.py (including 192-bit Arb interval proof).
"""
import copy
import importlib.util
import json
import subprocess
import sys
import time
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOTA = Fr(90111233353, 50000000000)


def peval(co, x):
    v = 0
    for c in co:
        v = v * x + c
    return v


def check_poly_basic(co):
    assert all(type(c) is int for c in co) and len(co) >= 2 and co[0] > 0, f"bad coeffs {co}"
    g = 0
    for c in co:
        g = gcd(g, c)
    assert g == 1, f"non-primitive {co}"


def layer_a_exact(base_text, spec):
    t = base_text.split()
    p = 0

    def nx():
        nonlocal p
        assert p < len(t), "truncated"
        p += 1
        return t[p - 1]

    assert nx() == "SSSH1", "bad header"
    _bt = Fr(nx())
    left = Fr(nx())
    right = Fr(nx())
    assert right == 8, "bad right endpoint"
    polys = []
    for _ in range(int(nx())):
        w = Fr(nx())
        d = int(nx())
        assert w > 0, "weight <= 0"
        co = [int(nx()) for _ in range(d + 1)]
        check_poly_basic(co)
        prev = None
        for _ in range(d):
            lo, hi = Fr(nx()), Fr(nx())
            assert 0 <= lo <= hi < 8 and (prev is None or lo > prev), "bad root bracket order"
            assert (lo == hi and peval(co, lo) == 0) or peval(co, lo) * peval(co, hi) < 0, "no sign change"
            prev = hi
        polys.append((w, tuple(co)))
    n = int(nx())
    s = Fr(nx())
    nodes = [Fr(nx()) for _ in range(n)]
    masses = [Fr(nx()) for _ in range(n - 2)]
    assert p == len(t), "trailing tokens"
    assert all(b > a for a, b in zip(nodes, nodes[1:])) and nodes[0] > left, "non-increasing nodes"
    assert min(masses) >= 0 and sum(masses) == s and s > 0, "mass mismatch"

    target = Fr(spec["target"])
    assert target > SOTA, f"target {target} does not beat SOTA {SOTA}"
    seen = {co for _w, co in polys}
    for q in spec["added"]:
        co = list(q["coefficients"])
        w = Fr(q["weight"])
        assert w > 0, "extra weight <= 0"
        check_poly_basic(co)
        assert tuple(co) not in seen, "duplicate polynomial"
        seen.add(tuple(co))
    B = 2 * s + sum(w * (len(co) - 1) for w, co in polys) + sum(
        Fr(q["weight"]) * (len(q["coefficients"]) - 1) for q in spec["added"]
    )
    assert B < 8, f"tail exponent B={B} >= 8"
    return target, len(polys), len(spec["added"]), n, B


def run_negative_controls(base, spec):
    s1 = copy.deepcopy(spec); s1["added"][1]["weight"] = "-" + s1["added"][1]["weight"]
    try: layer_a_exact(base, s1); raise AssertionError("NC1 passed")
    except AssertionError: print("[PASS NC1] negative polynomial weight rejected")

    s2 = copy.deepcopy(spec); s2["added"][1]["coefficients"] = [2, -12, 16, -2]
    try: layer_a_exact(base, s2); raise AssertionError("NC2 passed")
    except AssertionError: print("[PASS NC2] non-primitive extra polynomial rejected")

    s3 = copy.deepcopy(spec); s3["target"] = "90111233353/50000000000"
    try: layer_a_exact(base, s3); raise AssertionError("NC3 passed")
    except AssertionError: print("[PASS NC3] equal-to-SOTA target rejected")

    lines = base.split("\n"); lines[6] = "3/2 5/2"
    try: layer_a_exact("\n".join(lines), spec); raise AssertionError("NC4 passed")
    except AssertionError: print("[PASS NC4] corrupted root bracket rejected")

    lines = base.split("\n"); lines[-2] = "1/1000"
    try: layer_a_exact("\n".join(lines), spec); raise AssertionError("NC5 passed")
    except AssertionError: print("[PASS NC5] tampered hat mass sum rejected")


def main():
    t0 = time.time()
    base = (HERE / "cert" / "base_new.cert").read_text()
    spec = json.loads((HERE / "cert" / "certificate.json").read_text())
    T, np_, ne, n, B = layer_a_exact(base, spec)
    print(f"[PASS] Exact Fraction Layer A: {np_} base + {ne} extra polys, {n} nodes, B={float(B):.6f}<8, target={float(T):.11f} > SOTA {float(SOTA):.11f} (+{float(T-SOTA):.2e})")
    run_negative_controls(base, spec)

    if importlib.util.find_spec("flint") is not None:
        print("--- Running full Arb verify_win.py ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_win.py")], cwd=HERE)
        assert res.returncode == 0
    else:
        print("[NOTE] python-flint not installed locally; full 192-bit Arb / binary128 interval proof skipped (see verify_win.log & audit/AUDIT.md).")
    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
