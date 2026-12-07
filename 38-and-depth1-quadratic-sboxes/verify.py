#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for AND-depth-1 GF(2^8) and GF(2^9) quadratic S-boxes."""
import copy
import hashlib
import json
import os
import time

ROOT = os.path.dirname(os.path.abspath(__file__))

SPECS = [
    ("circuits/x3_gf256_13AND.json", 8, (3,), 0x11D, 14),
    ("circuits/x9_gf256_13AND.json", 8, (9,), 0x11D, 14),
    ("circuits/x129_gf256_13AND.json", 8, (129,), 0x11D, 14),
    ("circuits/x3_gf512_18AND.json", 9, (3,), 0x211, 19),
    ("circuits/x5_gf512_18AND.json", 9, (5,), 0x211, 20),
    ("circuits/x3p5_gf512_17AND.json", 9, (3, 5), 0x211, 18),
    ("circuits/x3p9_gf512_17AND.json", 9, (3, 9), 0x211, 18),
    ("circuits/x3p5p17_gf512_17AND.json", 9, (3, 5, 17), 0x211, 18),
]


def gf_pow(x, d, n, poly):
    def pmul(a, b):
        r = 0
        for i in range(n):
            if (b >> i) & 1:
                r ^= a << i
        for deg in range(2 * n - 2, n - 1, -1):
            if (r >> deg) & 1:
                r ^= poly << (deg - n)
        return r

    acc, base, e = 1, x, d
    while e:
        if e & 1:
            acc = pmul(acc, base)
        base = pmul(base, base)
        e >>= 1
    return acc


def eval_spec(x, exps, n, poly):
    y = 0
    for d in exps:
        y ^= gf_pow(x, d, n, poly)
    return y


def check_circuit(circ, n, exps, poly, sota, claimed_depth=1, tamper_x=None):
    if circ.get("n_inputs") != n:
        return False, "n_inputs mismatch"
    N = 1 << n
    mask = (1 << N) - 1
    val = {}
    dep = {}
    for i in range(n):
        val[f"in_{i}"] = sum(1 << x for x in range(N) if (x >> i) & 1)
        dep[f"in_{i}"] = 0
    cnt = {"AND": 0, "XOR": 0, "NOT": 0}
    for gi, g in enumerate(circ["gates"]):
        op = g[0]
        if op not in cnt:
            return False, f"unknown op {op}"
        ar = 1 if op == "NOT" else 2
        if len(g) != 1 + ar:
            return False, "bad arity"
        for w in g[1:]:
            if w not in val:
                return False, f"undefined/forward wire {w} at g{gi} (cycle or dangling)"
        a = val[g[1]]
        if op == "NOT":
            v = a ^ mask
            dd = dep[g[1]]
        elif op == "XOR":
            v = a ^ val[g[2]]
            dd = max(dep[g[1]], dep[g[2]])
        else:
            v = a & val[g[2]]
            dd = 1 + max(dep[g[1]], dep[g[2]])
        cnt[op] += 1
        val[f"g{gi}"] = v
        dep[f"g{gi}"] = dd

    outs = circ["outputs"]
    if len(outs) != n:
        return False, "output count mismatch"
    for o in outs:
        if o not in val:
            return False, f"dangling output {o}"
    depth = max([dep[o] for o in outs] + [0])
    if claimed_depth is not None and claimed_depth != depth:
        return False, f"claimed depth {claimed_depth} != {depth}"
    for x in range(N):
        y = eval_spec(x, exps, n, poly)
        if tamper_x is not None and x == tamper_x:
            y ^= 1
        for j, o in enumerate(outs):
            if ((val[o] >> x) & 1) != ((y >> j) & 1):
                return False, f"mismatch at x={x} bit {j}"
    stats = {"ANDs": cnt["AND"], "XORs": cnt["XOR"], "NOTs": cnt["NOT"], "AND_depth": depth}
    if depth > 1:
        return False, f"depth {depth} > 1 {stats}"
    if cnt["AND"] >= sota:
        return False, f"AND count {cnt['AND']} >= SOTA {sota}"
    return True, stats


def main():
    t0 = time.time()
    sums_path = os.path.join(ROOT, "SHA256SUMS")
    if os.path.exists(sums_path):
        for line in open(sums_path):
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split(None, 1)
            got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
            assert got == digest, f"SHA256 mismatch on {rel}"
        print("[PASS] SHA256SUMS verified")

    loaded = []
    for rel, n, exps, poly, sota in SPECS:
        circ = json.load(open(os.path.join(ROOT, rel)))
        ok, info = check_circuit(circ, n, exps, poly, sota, claimed_depth=1)
        assert ok, f"FAIL {rel}: {info}"
        print(f"[PASS] {os.path.basename(rel)} (n={n}, exps={exps}, SOTA={sota}): {info}")
        loaded.append((rel, circ, n, exps, poly, sota, info))

    # 10 Planted Negative Controls on representative 8-bit and 9-bit circuits
    rel0, C0, n0, exps0, poly0, sota0, info0 = loaded[0]  # x3_gf256_13AND
    rel1, C1, n1, exps1, poly1, sota1, info1 = loaded[5]  # x3p5_gf512_17AND

    def first(c, op):
        return next(i for i, g in enumerate(c["gates"]) if g[0] == op)

    neg_cases = []
    c = copy.deepcopy(C0); c["gates"][first(c, "AND")][0] = "XOR"
    neg_cases.append(("NC1_AND_to_XOR", c, n0, exps0, poly0, sota0, 1, None))

    c = copy.deepcopy(C0); li = max(i for i, g in enumerate(c["gates"]) if g[0] == "XOR"); c["gates"][li][0] = "AND"
    neg_cases.append(("NC2_XOR_to_AND", c, n0, exps0, poly0, sota0, 1, None))

    neg_cases.append(("NC3_wrong_exponent", copy.deepcopy(C0), n0, (5,), poly0, sota0, 1, None))

    c = copy.deepcopy(C0); gi = first(c, "AND"); c["gates"][gi][1] = f"g{len(c['gates'])-1}"
    neg_cases.append(("NC4_cycle_forward_edge", c, n0, exps0, poly0, sota0, 1, None))

    c = copy.deepcopy(C0); c["gates"].append(["AND", "in_0", "in_1"])
    neg_cases.append(("NC5_hidden_extra_AND_ties_SOTA", c, n0, exps0, poly0, sota0, 1, None))

    neg_cases.append(("NC6_understated_depth_0", copy.deepcopy(C0), n0, exps0, poly0, sota0, 0, None))

    c = copy.deepcopy(C0); c["gates"][first(c, "XOR")][0] = "OR3"
    neg_cases.append(("NC7_unknown_op", c, n0, exps0, poly0, sota0, 1, None))

    c = copy.deepcopy(C0); c["outputs"][1] = "g99999"
    neg_cases.append(("NC8_dangling_output", c, n0, exps0, poly0, sota0, 1, None))

    neg_cases.append(("NC9_single_input_bitflip_9bit", copy.deepcopy(C1), n1, exps1, poly1, sota1, 1, 77))

    neg_cases.append(("NC10_non_improving_SOTA_tie", copy.deepcopy(C1), n1, exps1, poly1, info1["ANDs"], 1, None))

    for idx, (label, circ, n, exps, poly, sota, cd, tx) in enumerate(neg_cases, 1):
        ok, inf = check_circuit(circ, n, exps, poly, sota, claimed_depth=cd, tamper_x=tx)
        assert not ok, f"NEGATIVE CONTROL FAILED: {label}"
        print(f"[NEG PASS {idx}/10] {label} -> REJECTED ({str(inf)[:90]})")

    print(f"ALL_PASS elapsed={time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
