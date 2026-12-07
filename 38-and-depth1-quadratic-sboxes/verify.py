#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for AND-depth-1 5-bit, 6-bit, 7-bit, 8-bit, and 9-bit quadratic S-boxes."""
import copy
import hashlib
import json
import os
import time

ROOT = os.path.dirname(os.path.abspath(__file__))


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


def spec_power(exps, n_field, poly, n_in_bits, out_mask):
    table = []
    for x in range(1 << n_in_bits):
        y = 0
        for d in exps:
            y ^= gf_pow(x, d, n_field, poly)
        table.append(y & out_mask)
    return table


def spec_lut(relpath, n=8):
    txt = open(os.path.join(ROOT, relpath)).read().strip()
    vals = [int(t) for t in txt.replace(",", " ").split() if t.strip()]
    assert len(vals) == (1 << n), f"{relpath}: expected {1 << n} entries, got {len(vals)}"
    return vals


def diff_uniformity(T, n):
    N = 1 << n
    du = 0
    for a in range(1, N):
        c = {}
        for x in range(N):
            k = T[x] ^ T[x ^ a]
            c[k] = c.get(k, 0) + 1
        du = max(du, max(c.values()))
    return du


def check_circuit(circ, spec, n, sota, claimed_depth=1, tamper_x=None, pub_xor=None):
    if circ.get("n_inputs") != n:
        return False, "n_inputs mismatch"
    N = 1 << n
    if len(spec) != N:
        return False, "spec length mismatch"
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
        y = spec[x] ^ (1 if (tamper_x is not None and x == tamper_x) else 0)
        for j, o in enumerate(outs):
            if ((val[o] >> x) & 1) != ((y >> j) & 1):
                return False, f"mismatch at x={x} bit {j}"
    stats = {"ANDs": cnt["AND"], "XORs": cnt["XOR"], "NOTs": cnt["NOT"], "AND_depth": depth}
    tot_xor = cnt["XOR"] + cnt["NOT"]
    if depth > 1:
        return False, f"depth {depth} > 1 {stats}"
    if cnt["AND"] > sota:
        return False, f"AND count {cnt['AND']} > SOTA {sota}"
    if pub_xor is not None and tot_xor > pub_xor:
        return False, f"XOR+NOT count {tot_xor} > published XOR {pub_xor}"
    if cnt["AND"] == sota and (pub_xor is None or tot_xor >= pub_xor):
        return False, f"non-dominating tie ({cnt['AND']}, {tot_xor}) vs SOTA ({sota}, {pub_xor})"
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

    s81_spec = spec_lut("spec_S81_lut.txt")
    x3trunc_spec = spec_power((3,), 9, 0x211, 8, 0xFF)
    assert diff_uniformity(s81_spec, 8) == 8, "S81 differential uniformity != 8"
    assert diff_uniformity(x3trunc_spec, 8) == 4, "X3trunc differential uniformity != 4"
    print("[PASS] LUT & spec differential sanity: delta(S_81)=8, delta(X3trunc)=4")

    specs = [
        # 5-bit Table VII (8 strict XOR+NOT improvements at published min-AND)
        ("circuits/S51_dom.json", 5, spec_lut("luts/n5_S51.lut", 5), 5, 20),
        ("circuits/S52_dom.json", 5, spec_lut("luts/n5_S52.lut", 5), 5, 24),
        ("circuits/S53_dom.json", 5, spec_lut("luts/n5_S53.lut", 5), 5, 24),
        ("circuits/S54_dom.json", 5, spec_lut("luts/n5_S54.lut", 5), 6, 20),
        ("circuits/X3_gf32_dom.json", 5, spec_power((3,), 5, 0x25, 5, 0x1F), 7, 19),
        ("circuits/X5_gf32_dom.json", 5, spec_power((5,), 5, 0x25, 5, 0x1F), 7, 21),
        ("circuits/FIDES_dom.json", 5, spec_lut("luts/n5_FIDES.lut", 5), 7, 20),
        ("circuits/ASCON_dom.json", 5, spec_lut("luts/n5_ASCON.lut", 5), 5, 15),
        # 6-bit Table IX + BL_ECCZ_1 8-AND (16 strict XOR improvements at optimal MC_1)
        ("circuits/Q2256_dom.json", 6, spec_lut("luts/n6_S2256.lut", 6), 8, 26),
        ("circuits/Q2257_dom.json", 6, spec_lut("luts/n6_S2257.lut", 6), 8, 27),
        ("circuits/Q2258_dom.json", 6, spec_lut("luts/n6_S2258.lut", 6), 8, 25),
        ("circuits/Q2259_dom.json", 6, spec_lut("luts/n6_S2259.lut", 6), 8, 28),
        ("circuits/Q2260_dom.json", 6, spec_lut("luts/n6_S2260.lut", 6), 8, 29),
        ("circuits/Q2261_dom.json", 6, spec_lut("luts/n6_S2261.lut", 6), 8, 26),
        ("circuits/Q2262_dom.json", 6, spec_lut("luts/n6_S2262.lut", 6), 8, 27),
        ("circuits/Q2263_dom.json", 6, spec_lut("luts/n6_S2263.lut", 6), 8, 30),
        ("circuits/X3_gf64_dom.json", 6, spec_power((3,), 6, 0x5B, 6, 0x3F), 8, 37),
        ("circuits/X9_gf64_dom.json", 6, spec_power((9,), 6, 0x5B, 6, 0x3F), 6, 28),
        ("circuits/BL_ECCZ_1_9AND_dom.json", 6, spec_lut("luts/n6_BLECCZ1.lut", 6), 9, 23),
        ("circuits/BL_ECCZ_1_dom.json", 6, spec_lut("luts/n6_BLECCZ1.lut", 6), 8, 35),
        ("circuits/BL_ECCZ_8_dom.json", 6, spec_lut("luts/n6_BLECCZ8.lut", 6), 8, 34),
        ("circuits/BL_ECCZ_11_dom.json", 6, spec_lut("luts/n6_BLECCZ11.lut", 6), 8, 29),
        ("circuits/S61_dom.json", 6, spec_lut("luts/n6_S61.lut", 6), 6, 17),
        ("circuits/S62_dom.json", 6, spec_lut("luts/n6_S62.lut", 6), 7, 24),
        # 7-bit Table X (13 strict XOR improvements at published min-AND: 6 LUTs + 7 GF(2^7) 0x83 power maps)
        ("circuits/S71_dom.json", 7, spec_lut("luts/S71.lut", 7), 10, 51),
        ("circuits/S72_dom.json", 7, spec_lut("luts/S72.lut", 7), 10, 48),
        ("circuits/S73_dom.json", 7, spec_lut("luts/S73.lut", 7), 11, 50),
        ("circuits/S74_dom.json", 7, spec_lut("luts/S74.lut", 7), 7, 30),
        ("circuits/S75_dom.json", 7, spec_lut("luts/S75.lut", 7), 8, 31),
        ("circuits/S76_dom.json", 7, spec_lut("luts/S76.lut", 7), 10, 43),
        ("circuits/x3_gf128_dom.json", 7, spec_power((3,), 7, 0x83, 7, 0x7F), 11, 45),
        ("circuits/x5_gf128_dom.json", 7, spec_power((5,), 7, 0x83, 7, 0x7F), 11, 56),
        ("circuits/x9_gf128_dom.json", 7, spec_power((9,), 7, 0x83, 7, 0x7F), 11, 53),
        ("circuits/x17_gf128_dom.json", 7, spec_power((17,), 7, 0x83, 7, 0x7F), 11, 54),
        ("circuits/x33_gf128_dom.json", 7, spec_power((33,), 7, 0x83, 7, 0x7F), 11, 58),
        ("circuits/x65_gf128_dom.json", 7, spec_power((65,), 7, 0x83, 7, 0x7F), 11, 52),
        ("circuits/x3p5_gf128_dom.json", 7, spec_power((3, 5), 7, 0x83, 7, 0x7F), 10, 57),
        # 8-bit Table XI (7 strict-AND + 5 strict-XOR improvements, all Pareto-dominating)
        ("circuits/x3_gf256_dom.json", 8, spec_power((3,), 8, 0x11D, 8, 0xFF), 14, 77),
        ("circuits/x9_gf256_dom.json", 8, spec_power((9,), 8, 0x11D, 8, 0xFF), 14, 75),
        ("circuits/x129_gf256_dom.json", 8, spec_power((129,), 8, 0x11D, 8, 0xFF), 14, 81),
        ("circuits/x33_gf256_dom.json", 8, spec_power((33,), 8, 0x11D, 8, 0xFF), 14, 76),
        ("circuits/S81_dom.json", 8, s81_spec, 14, 70),
        ("circuits/X3trunc_dom.json", 8, x3trunc_spec, 14, 70),
        ("circuits/x17_gf256_dom.json", 8, spec_power((17,), 8, 0x11D, 8, 0xFF), 10, 48),
        ("circuits/SA81_dom.json", 8, spec_lut("luts/A81.lut", 8), 14, 68),
        ("circuits/S82_dom.json", 8, spec_lut("luts/S82.lut", 8), 11, 48),
        ("circuits/S83_dom.json", 8, spec_lut("luts/S83.lut", 8), 10, 46),
        ("circuits/x5_gf256_dom.json", 8, spec_power((5,), 8, 0x11D, 8, 0xFF), 12, 71),
        ("circuits/x65_gf256_dom.json", 8, spec_power((65,), 8, 0x11D, 8, 0xFF), 12, 68),
        # 9-bit Table XII (7 strict-AND improvements, all Pareto-dominating)
        ("circuits/x3_gf512_dom.json", 9, spec_power((3,), 9, 0x211, 9, 0x1FF), 19, 94),
        ("circuits/x5_gf512_dom.json", 9, spec_power((5,), 9, 0x211, 9, 0x1FF), 20, 109),
        ("circuits/x9_gf512_dom.json", 9, spec_power((9,), 9, 0x211, 9, 0x1FF), 18, 100),
        ("circuits/x65_gf512_dom.json", 9, spec_power((65,), 9, 0x211, 9, 0x1FF), 18, 97),
        ("circuits/x3p5_gf512_dom.json", 9, spec_power((3, 5), 9, 0x211, 9, 0x1FF), 18, 100),
        ("circuits/x3p9_gf512_dom.json", 9, spec_power((3, 9), 9, 0x211, 9, 0x1FF), 18, 93),
        ("circuits/x3p5p17_gf512_dom.json", 9, spec_power((3, 5, 17), 9, 0x211, 9, 0x1FF), 18, 96),
    ]

    loaded = []
    for rel, n, sp, sota, pub_xor in specs:
        circ = json.load(open(os.path.join(ROOT, rel)))
        ok, info = check_circuit(circ, sp, n, sota, claimed_depth=1, pub_xor=pub_xor)
        assert ok, f"FAIL {rel}: {info}"
        print(f"[PASS] {os.path.basename(rel)} (n={n}, SOTA={sota}/{pub_xor}): {info}")
        loaded.append((rel, circ, n, sp, sota, pub_xor, info))

    # 11 Planted Negative Controls on representative 8-bit and 9-bit circuits
    by_name = {os.path.basename(r): (r, c, n, sp, sota, px, info) for (r, c, n, sp, sota, px, info) in loaded}
    _, C0, n0, sp0, sota0, px0, _ = by_name["x3_gf256_dom.json"]
    _, Cs81, ns81, sps81, ss81, pxs81, _ = by_name["S81_dom.json"]
    _, C1, n1, sp1, sota1, px1, info1 = by_name["x3p5p17_gf512_dom.json"]

    def first(c, op):
        return next(i for i, g in enumerate(c["gates"]) if g[0] == op)

    neg_cases = []
    c = copy.deepcopy(C0); c["gates"][first(c, "AND")][0] = "XOR"
    neg_cases.append(("NC1_AND_to_XOR", c, sp0, n0, sota0, 1, None, px0))

    c = copy.deepcopy(C0); li = max(i for i, g in enumerate(c["gates"]) if g[0] == "XOR"); c["gates"][li][0] = "AND"
    neg_cases.append(("NC2_XOR_to_AND", c, sp0, n0, sota0, 1, None, px0))

    neg_cases.append(("NC3_wrong_exponent_spec", copy.deepcopy(C0), spec_power((5,), 8, 0x11D, 8, 0xFF), n0, sota0, 1, None, px0))

    c = copy.deepcopy(C0); gi = first(c, "AND"); c["gates"][gi][1] = f"g{len(c['gates'])-1}"
    neg_cases.append(("NC4_cycle_forward_edge", c, sp0, n0, sota0, 1, None, px0))

    c = copy.deepcopy(Cs81); c["gates"].append(["AND", "in_0", "in_0"])
    neg_cases.append(("NC5_hidden_extra_AND_ties_SOTA", c, sps81, ns81, ss81, 1, None, pxs81))

    neg_cases.append(("NC6_understated_depth_0", copy.deepcopy(C0), sp0, n0, sota0, 0, None, px0))

    c = copy.deepcopy(C0); c["gates"][first(c, "XOR")][0] = "OR3"
    neg_cases.append(("NC7_unknown_op", c, sp0, n0, sota0, 1, None, px0))

    c = copy.deepcopy(C0); c["outputs"][1] = "g99999"
    neg_cases.append(("NC8_dangling_output", c, sp0, n0, sota0, 1, None, px0))

    neg_cases.append(("NC9_single_input_bitflip_9bit", copy.deepcopy(C1), sp1, n1, sota1, 1, 77, px1))

    neg_cases.append(("NC10_non_improving_SOTA_tie", copy.deepcopy(C1), sp1, n1, info1["ANDs"], 1, None, info1["XORs"]))

    c = copy.deepcopy(C0)
    for _ in range(4): c["gates"].append(["XOR", "in_0", "in_0"])
    neg_cases.append(("NC11_xor_exceeds_pareto_sota", c, sp0, n0, sota0, 1, None, px0))

    _, C7, n7, _, sota7, px7, _ = by_name["x5_gf128_dom.json"]
    neg_cases.append(("NC12_wrong_gf128_poly_0x89", copy.deepcopy(C7), spec_power((5,), 7, 0x89, 7, 0x7F), n7, sota7, 1, None, px7))

    _, C6, n6, _, sota6, px6, _ = by_name["X3_gf64_dom.json"]
    neg_cases.append(("NC13_wrong_gf64_poly_0x43", copy.deepcopy(C6), spec_power((3,), 6, 0x43, 6, 0x3F), n6, sota6, 1, None, px6))

    for idx, (label, circ, sp, n, sota, cd, tx, px) in enumerate(neg_cases, 1):
        ok, inf = check_circuit(circ, sp, n, sota, claimed_depth=cd, tamper_x=tx, pub_xor=px)
        assert not ok, f"NEGATIVE CONTROL FAILED: {label}"
        print(f"[NEG PASS {idx}/{len(neg_cases)}] {label} -> REJECTED ({str(inf)[:90]})")

    print(f"ALL_PASS elapsed={time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
