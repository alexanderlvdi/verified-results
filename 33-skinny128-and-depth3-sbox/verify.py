#!/usr/bin/env python3
"""
Standalone from-scratch verifier for SKINNY-128 (S_8 and S_8^{-1})
AND-depth 3 Boolean straight-line circuits.
Zero shared code with SAT synthesis or Paar optimization scripts.
"""
import hashlib
import os
import re
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# Official 256-entry SKINNY-128 S-box table (Beierle et al., CRYPTO 2016, Section 2.2)
OFFICIAL_SKINNY128_SBOX = [
    0x65, 0x4c, 0x6a, 0x42, 0x4b, 0x63, 0x43, 0x6b, 0x55, 0x75, 0x5a, 0x7a, 0x53, 0x73, 0x5b, 0x7b,
    0x35, 0x8c, 0x3a, 0x81, 0x89, 0x33, 0x80, 0x3b, 0x95, 0x25, 0x98, 0x2a, 0x90, 0x23, 0x99, 0x2b,
    0xe5, 0xcc, 0xe8, 0xc1, 0xc9, 0xe0, 0xc0, 0xe9, 0xd5, 0xf5, 0xd8, 0xf8, 0xd0, 0xf0, 0xd9, 0xf9,
    0xa5, 0x1c, 0xa8, 0x12, 0x1b, 0xa0, 0x13, 0xa9, 0x05, 0xb5, 0x0a, 0xb8, 0x03, 0xb0, 0x0b, 0xb9,
    0x32, 0x88, 0x3c, 0x85, 0x8d, 0x34, 0x84, 0x3d, 0x91, 0x22, 0x9c, 0x2c, 0x94, 0x24, 0x9d, 0x2d,
    0x62, 0x4a, 0x6c, 0x45, 0x4d, 0x64, 0x44, 0x6d, 0x52, 0x72, 0x5c, 0x7c, 0x54, 0x74, 0x5d, 0x7d,
    0xa1, 0x1a, 0xac, 0x15, 0x1d, 0xa4, 0x14, 0xad, 0x02, 0xb1, 0x0c, 0xbc, 0x04, 0xb4, 0x0d, 0xbd,
    0xe1, 0xc8, 0xec, 0xc5, 0xcd, 0xe4, 0xc4, 0xed, 0xd1, 0xf1, 0xdc, 0xfc, 0xd4, 0xf4, 0xdd, 0xfd,
    0x36, 0x8e, 0x38, 0x82, 0x8b, 0x30, 0x83, 0x39, 0x96, 0x26, 0x9a, 0x28, 0x93, 0x20, 0x9b, 0x29,
    0x66, 0x4e, 0x68, 0x41, 0x49, 0x60, 0x40, 0x69, 0x56, 0x76, 0x58, 0x78, 0x50, 0x70, 0x59, 0x79,
    0xa6, 0x1e, 0xaa, 0x11, 0x19, 0xa3, 0x10, 0xab, 0x06, 0xb6, 0x08, 0xba, 0x00, 0xb3, 0x09, 0xbb,
    0xe6, 0xce, 0xea, 0xc2, 0xcb, 0xe3, 0xc3, 0xeb, 0xd6, 0xf6, 0xda, 0xfa, 0xd3, 0xf3, 0xdb, 0xfb,
    0x31, 0x8a, 0x3e, 0x86, 0x8f, 0x37, 0x87, 0x3f, 0x92, 0x21, 0x9e, 0x2e, 0x97, 0x27, 0x9f, 0x2f,
    0x61, 0x48, 0x6e, 0x46, 0x4f, 0x67, 0x47, 0x6f, 0x51, 0x71, 0x5e, 0x7e, 0x57, 0x77, 0x5f, 0x7f,
    0xa2, 0x18, 0xae, 0x16, 0x1f, 0xa7, 0x17, 0xaf, 0x01, 0xb2, 0x0e, 0xbe, 0x07, 0xb7, 0x0f, 0xbf,
    0xe2, 0xca, 0xee, 0xc6, 0xcf, 0xe7, 0xc7, 0xef, 0xd2, 0xf2, 0xde, 0xfe, 0xd7, 0xf7, 0xdf, 0xff,
]


def skinny128_ref(x):
    """Reference bitwise NOR/XOR construction from Beierle et al., CRYPTO 2016."""
    x = (~x) & 0xff
    x ^= (((x >> 2) & (x >> 3)) & 0x11)
    y  = (((x << 5) & (x << 1)) & 0x20)
    x ^= (((x << 5) & (x << 4)) & 0x40) ^ y
    y  = (((x << 2) & (x << 1)) & 0x80)
    x ^= (((x >> 2) & (x << 1)) & 0x02) ^ y
    y  = (((x >> 5) & (x << 1)) & 0x04)
    x ^= (((x >> 1) & (x >> 2)) & 0x08) ^ y
    x = (~x) & 0xff
    return (((x & 0x08) << 1) | ((x & 0x32) << 2) | ((x & 0x01) << 5) |
            ((x & 0x80) >> 6) | ((x & 0x40) >> 4) | ((x & 0x04) >> 2)) & 0xff


def mobius_anf_degrees(table):
    """Compute exact ANF algebraic degree of each output coordinate via Mobius transform."""
    degs = []
    for bit in range(8):
        f = [(table[x] >> bit) & 1 for x in range(256)]
        for i in range(8):
            for mask in range(256):
                if mask & (1 << i):
                    f[mask] ^= f[mask ^ (1 << i)]
        degs.append(max((bin(m).count("1") for m in range(256) if f[m]), default=0))
    return degs


def verify_circuit(slp_lines, expected_table, max_allowed_ands=10, max_allowed_and_depth=3):
    """Parse straight-line program, check DAG/depth/gate bounds, and verify all 256 inputs."""
    defined = {f"x{i}" for i in range(8)}
    and_depth = {f"x{i}": 0 for i in range(8)}
    gate_depth = {f"x{i}": 0 for i in range(8)}
    ops = []
    n_and = n_xor = n_not = n_eq = 0
    for ln in slp_lines:
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        m_bin = re.fullmatch(r"([A-Za-z0-9_]+)\s*=\s*([A-Za-z0-9_]+)\s*([&^])\s*([A-Za-z0-9_]+)", ln)
        m_not = re.fullmatch(r"([A-Za-z0-9_]+)\s*=\s*~\s*([A-Za-z0-9_]+)", ln)
        m_eq  = re.fullmatch(r"([A-Za-z0-9_]+)\s*=\s*([A-Za-z0-9_]+)", ln)
        if m_bin:
            lhs, a, sym, b = m_bin.groups()
            if lhs in defined:
                return False, f"Duplicate definition of wire {lhs}"
            if a not in defined or b not in defined:
                return False, f"Undefined input wire in {ln}"
            if sym == "&":
                n_and += 1
                and_depth[lhs] = 1 + max(and_depth[a], and_depth[b])
                gate_depth[lhs] = 1 + max(gate_depth[a], gate_depth[b])
                ops.append(("AND", lhs, a, b))
            else:
                n_xor += 1
                and_depth[lhs] = max(and_depth[a], and_depth[b])
                gate_depth[lhs] = 1 + max(gate_depth[a], gate_depth[b])
                ops.append(("XOR", lhs, a, b))
            defined.add(lhs)
        elif m_not:
            lhs, a = m_not.groups()
            if lhs in defined or a not in defined:
                return False, f"Invalid wire in {ln}"
            n_not += 1
            and_depth[lhs] = and_depth[a]
            gate_depth[lhs] = 1 + gate_depth[a]
            ops.append(("NOT", lhs, a, None))
            defined.add(lhs)
        elif m_eq:
            lhs, a = m_eq.groups()
            if lhs in defined or a not in defined:
                return False, f"Invalid wire in {ln}"
            n_eq += 1
            and_depth[lhs] = and_depth[a]
            gate_depth[lhs] = gate_depth[a]
            ops.append(("EQ", lhs, a, None))
            defined.add(lhs)
        else:
            return False, f"Unparseable line: {ln}"

    for u in range(8):
        if f"y{u}" not in defined:
            return False, f"Missing output y{u}"

    live = {f"y{u}" for u in range(8)}
    for op, lhs, a, b in reversed(ops):
        if lhs in live:
            live.add(a)
            if b is not None:
                live.add(b)
    dead = [lhs for _, lhs, _, _ in ops if lhs not in live]
    if dead:
        return False, f"Dead gates detected: {dead}"

    max_ad = max(and_depth[f"y{u}"] for u in range(8))
    max_gd = max(gate_depth[f"y{u}"] for u in range(8))
    if n_and > max_allowed_ands:
        return False, f"AND count {n_and} exceeds limit {max_allowed_ands}"
    if max_ad > max_allowed_and_depth:
        return False, f"AND-depth {max_ad} exceeds limit {max_allowed_and_depth}"

    for x in range(256):
        env = {f"x{i}": (x >> i) & 1 for i in range(8)}
        for op, lhs, a, b in ops:
            if op == "AND":
                env[lhs] = env[a] & env[b]
            elif op == "XOR":
                env[lhs] = env[a] ^ env[b]
            elif op == "NOT":
                env[lhs] = env[a] ^ 1
            elif op == "EQ":
                env[lhs] = env[a]
        got = sum((env[f"y{u}"] << u) for u in range(8))
        if got != expected_table[x]:
            return False, f"Truth table mismatch at x={x:#04x}: got {got:#04x}, expected {expected_table[x]:#04x}"

    return True, {
        "AND": n_and, "XOR": n_xor, "NOT": n_not, "EQ": n_eq,
        "AND_depth": max_ad, "gate_depth": max_gd, "dead": len(dead)
    }


def sha256_file(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def verify_sha256sums():
    sums_path = os.path.join(HERE, "SHA256SUMS")
    assert os.path.isfile(sums_path), "Missing SHA256SUMS"
    checked = 0
    with open(sums_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected_hex, relpath = line.split(None, 1)
            fpath = os.path.join(HERE, relpath)
            assert os.path.isfile(fpath), f"Missing file in SHA256SUMS: {relpath}"
            actual_hex = sha256_file(fpath)
            assert actual_hex == expected_hex, f"SHA256 mismatch for {relpath}: {actual_hex} != {expected_hex}"
            checked += 1
    assert checked > 0, "Empty SHA256SUMS"
    print(f"SHA256SUMS OK ({checked} files verified)")


def main():
    t0 = time.time()
    verify_sha256sums()

    ref_tbl = [skinny128_ref(x) for x in range(256)]
    assert ref_tbl == OFFICIAL_SKINNY128_SBOX, "Reference implementation mismatch vs official lookup table!"
    assert len(set(ref_tbl)) == 256, "S-box is not a bijection!"
    inv_tbl = [0] * 256
    for x, y in enumerate(ref_tbl):
        inv_tbl[y] = x

    fwd_degs = mobius_anf_degrees(ref_tbl)
    inv_degs = mobius_anf_degrees(inv_tbl)
    print(f"SKINNY-128 S_8 ANF degrees: {fwd_degs} (max={max(fwd_degs)} > 2^2 => AND-depth <= 2 IMPOSSIBLE)")
    print(f"SKINNY-128 S_8^-1 ANF degrees: {inv_degs} (max={max(inv_degs)} > 2^2 => AND-depth <= 2 IMPOSSIBLE)")
    assert max(fwd_degs) == 6 and max(inv_degs) == 6

    fwd_path = os.path.join(HERE, "skinny128_sbox_d3_a10.slp")
    inv_path = os.path.join(HERE, "skinny128_invsbox_d3_a10.slp")
    with open(fwd_path) as f:
        fwd_lines = f.read().splitlines()
    with open(inv_path) as f:
        inv_lines = f.read().splitlines()

    ok_f, info_f = verify_circuit(fwd_lines, ref_tbl, max_allowed_ands=10, max_allowed_and_depth=3)
    assert ok_f, f"Forward circuit FAILED: {info_f}"
    print(f"PASS FORWARD ({fwd_path}): {info_f} sha256={sha256_file(fwd_path)}")

    ok_i, info_i = verify_circuit(inv_lines, inv_tbl, max_allowed_ands=10, max_allowed_and_depth=3)
    assert ok_i, f"Inverse circuit FAILED: {info_i}"
    print(f"PASS INVERSE ({inv_path}): {info_i} sha256={sha256_file(inv_path)}")

    neg_controls = []
    nc1 = [("y0 = t30" if ln == "y0 = ~t30" else ln) for ln in fwd_lines]
    neg_controls.append(("NC1_flipped_output_polarity", nc1, ref_tbl, 10, 3))

    nc2 = [("z0 = x1 & t1" if ln == "z0 = x2 & t1" else ln) for ln in fwd_lines]
    neg_controls.append(("NC2_corrupted_AND_wire", nc2, ref_tbl, 10, 3))

    nc3 = [("z0 = x2 ^ t1" if ln == "z0 = x2 & t1" else ln) for ln in fwd_lines]
    neg_controls.append(("NC3_AND_replaced_by_XOR", nc3, ref_tbl, 10, 3))

    nc4 = []
    for ln in fwd_lines:
        if ln == "t24 = x7 ^ z9":
            nc4.append("z10 = z9 & x7")
            nc4.append("t24 = x7 ^ z10")
        else:
            nc4.append(ln)
    neg_controls.append(("NC4_depth4_violation", nc4, ref_tbl, 11, 3))

    nc5 = []
    for ln in fwd_lines:
        if ln == "y1 = t24":
            nc5.append("z10 = x0 & x1")
            nc5.append("t31 = t24 ^ z10")
            nc5.append("y1 = t31")
        else:
            nc5.append(ln)
    neg_controls.append(("NC5_hidden_extra_AND_gate", nc5, ref_tbl, 10, 3))

    neg_controls.append(("NC6_fwd_vs_inv_table", fwd_lines, inv_tbl, 10, 3))

    nc7 = ["z_dead = x0 & x1"] + fwd_lines
    neg_controls.append(("NC7_dead_gate_injection", nc7, ref_tbl, 11, 4))

    for name, lines, tbl, max_a, max_d in neg_controls:
        ok, msg = verify_circuit(lines, tbl, max_allowed_ands=max_a, max_allowed_and_depth=max_d)
        assert not ok, f"Negative control {name} UNEXPECTEDLY PASSED: {msg}"
        print(f"REJECTED {name}: {msg}")

    print(f"ALL_VERIFICATIONS_PASSED ({len(neg_controls)}/7 negative controls rejected) in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
