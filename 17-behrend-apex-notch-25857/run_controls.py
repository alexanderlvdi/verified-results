#!/usr/bin/env python3
"""Positive and negative controls for verify.py on cert_apex_k2_n48000.json (target 2.5885)."""

import copy
from fractions import Fraction as Fr
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify as V


def run():
    base = json.load(open(HERE / "cert_apex_k2_n48000.json"))
    target = "2.5885"
    cases = []

    def add(name, expect_pass, mutator, tgt=target):
        J = copy.deepcopy(base)
        mutator(J)
        ok, msg = V.verify(J, tgt)
        cases.append((name, expect_pass, ok, msg))

    # Positive controls (3)
    add("P0_unmodified", True, lambda J: None)
    add("P1_scale_B_F1_x7", True, lambda J: (J.update({"F1": J["F1"] * 7}), J["B"].__setitem__(slice(None), [x * 7 for x in J["B"]])))
    def p2(J):
        lam = Fr(J["lambda"]) - Fr(1, 10**6)
        J["lambda"] = f"{lam.numerator}/{lam.denominator}"
    add("P2_lower_lambda_1e-6", True, p2)

    # Negative controls (14)
    def n1(J):
        lam = Fr(J["lambda"]) * Fr(1000003, 1000000)
        J["lambda"] = f"{lam.numerator}/{lam.denominator}"
    add("N1_raise_lambda_3e-6", False, n1)
    add("N2_bump_B960", False, lambda J: J["B"].__setitem__(960, J["B"][960] + max(1, J["B"][960] // 100000)))
    add("N3_bump_B36000", False, lambda J: J["B"].__setitem__(36000, J["B"][36000] + max(1, J["B"][36000] // 100000)))
    add("N4_bump_F1_1e-4", False, lambda J: J.update({"F1": J["F1"] + max(1, J["F1"] // 10000)}))
    add("N5_drop_F1_1e-4", False, lambda J: J.update({"F1": J["F1"] - max(1, J["F1"] // 10000)}))
    add("N6_remove_notch", False, lambda J: J.update({"notch": "none"}))
    add("N7_swap_side_cuts", False, lambda J: J["cuts"].__setitem__(1, base["cuts"][2]) or J["cuts"].__setitem__(2, base["cuts"][1]))
    add("N8_main_cut_lowered", False, lambda J: J["cuts"].__setitem__(0, [str(Fr(J["cuts"][0][0]) - Fr(1, 100)), J["cuts"][0][1]]))
    add("N9_bad_N0_beta_gt_1_4", False, lambda J: J["cuts"].__setitem__(2, ["1/10", "4/5"]))
    add("N10_bad_U14_gt_1_2", False, lambda J: J["cuts"].__setitem__(0, ["0", "3/2"]))
    add("N11_negative_slope", False, lambda J: J["cuts"].__setitem__(1, ["1/4", "-1/10"]))
    add("N12_reverse_B", False, lambda J: J["B"].reverse())
    add("N13_zero_cell", False, lambda J: J["B"].__setitem__(100, 0))
    add("N14_tight_target_2.58576", False, lambda J: None, tgt="2.58576")

    all_ok = True
    for name, expect, ok, msg in cases:
        match = (ok == expect)
        all_ok = all_ok and match
        print(f"[{'OK' if match else 'MISMATCH'}] {name:26s} expect={expect!s:5s} got={ok!s:5s} | {msg[:90]}")

    print(f"\nSUMMARY: {sum(1 for _, e, o, _ in cases if e == o)}/{len(cases)} controls matched")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    run()
