#!/usr/bin/env python3
"""Standalone exact verifier (zero shared search code) for GF(2^8) AES-field
multiplication circuits over {AND, XOR, XNOR} at depth <= 6.
Checks SHA256SUMS, DAG topology, depth <= 6, exhaustive 2^16 correctness
against x^8 + x^4 + x^3 + x + 1 (0x11B), strict beat < 112 (Jain Oct 2026),
and 7 planted negative controls.
"""
import copy
import hashlib
import json
import os
import sys
import time

PKG_DIR = os.path.dirname(os.path.abspath(__file__))
SOTA_SIZE_AT_D6 = 112  # Swapnil Jain (Oct 2026, gf2m-circuits aes112_d6.slp)
ALLOWED_OPS = {"AND", "XOR", "XNOR"}


def check_sha256sums():
    sums_path = os.path.join(PKG_DIR, "SHA256SUMS")
    if not os.path.isfile(sums_path):
        raise AssertionError("Missing SHA256SUMS")
    checked = 0
    with open(sums_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split(None, 1)
            rel = rel.lstrip("*").lstrip("./")
            target = os.path.join(PKG_DIR, rel)
            if not os.path.isfile(target):
                raise AssertionError(f"Missing hashed file: {rel}")
            h = hashlib.sha256()
            with open(target, "rb") as tf:
                while True:
                    b = tf.read(65536)
                    if not b:
                        break
                    h.update(b)
            if h.hexdigest() != digest:
                raise AssertionError(f"SHA256 mismatch for {rel}")
            checked += 1
    print(f"SHA256SUMS: OK ({checked} files)", flush=True)


def gf256_mul_table():
    """Precompute exact 256x256 multiplication table mod 0x11B bit-parallel."""
    # Pack all 65536 pairs t = a | (b << 8) into 8 65536-bit integers
    out_bits = [0] * 8
    for t in range(65536):
        a = t & 0xFF
        b = (t >> 8) & 0xFF
        p = 0
        for _ in range(8):
            if b & 1:
                p ^= a
            hi = a & 0x80
            a = (a << 1) & 0xFF
            if hi:
                a ^= 0x1B
            b >>= 1
        for k in range(8):
            if (p >> k) & 1:
                out_bits[k] |= 1 << t
    return out_bits


REF_BITS = None


def verify_cert(d, max_depth=6, baseline_size=SOTA_SIZE_AT_D6):
    global REF_BITS
    if REF_BITS is None:
        REF_BITS = gf256_mul_table()
    try:
        gates = d["gates"]
        outs = d["outputs"]
        claimed_size = d["claimed_size"]
        claimed_depth = d["claimed_depth"]
    except Exception as e:
        return False, f"malformed: {type(e).__name__}"

    if len(gates) != claimed_size:
        return False, f"claimed_size {claimed_size} != {len(gates)}"
    if len(outs) != 8:
        return False, f"expected 8 outputs, got {len(outs)}"

    depths = [0] * 16
    counts = {"AND": 0, "XOR": 0, "XNOR": 0}
    for i, g in enumerate(gates):
        if not (isinstance(g, list) and len(g) == 3):
            return False, f"gate {i} malformed"
        op, a, b = g
        if op not in ALLOWED_OPS:
            return False, f"disallowed op {op}"
        if not (isinstance(a, int) and isinstance(b, int) and 0 <= a < 16 + i and 0 <= b < 16 + i):
            return False, f"non-topological wire at gate {i}"
        counts[op] += 1
        depths.append(1 + max(depths[a], depths[b]))

    for o in outs:
        if not (isinstance(o, int) and 0 <= o < 16 + len(gates)):
            return False, f"bad output node {o}"

    actual_depth = max(depths[o] for o in outs)
    if actual_depth != claimed_depth:
        return False, f"claimed_depth {claimed_depth} != actual {actual_depth}"
    if actual_depth > max_depth:
        return False, f"depth {actual_depth} > max_depth {max_depth}"

    # Bit-parallel exhaustive evaluation over all 65536 (a, b) pairs
    N = 65536
    full = (1 << N) - 1
    vals = []
    for i in range(16):
        block = (1 << (1 << i)) - 1
        period = 1 << (i + 1)
        v = 0
        for start in range(1 << i, N, period):
            v |= block << start
        vals.append(v)

    for op, a, b in gates:
        va, vb = vals[a], vals[b]
        if op == "AND":
            vals.append(va & vb)
        elif op == "XOR":
            vals.append(va ^ vb)
        else:
            vals.append((va ^ vb ^ full))

    for k in range(8):
        if vals[outs[k]] != REF_BITS[k]:
            return False, f"output bit {k} wrong"

    if len(gates) >= baseline_size:
        return False, f"size {len(gates)} not strictly below baseline {baseline_size}"
    return True, (
        f"OK: GF(2^8) mul mod 0x11B exact on all 65536 pairs, "
        f"size={len(gates)} ({counts['AND']} AND + {counts['XOR']} XOR + {counts['XNOR']} XNOR) "
        f"< {baseline_size}, depth={actual_depth} <= {max_depth}"
    )


def run_controls(cert):
    res = []
    # 1. Corrupted gate (XOR -> XNOR)
    c = copy.deepcopy(cert)
    idx = next(i for i, g in enumerate(c["gates"]) if g[0] == "XOR")
    c["gates"][idx][0] = "XNOR"
    res.append(("corrupted_gate", *verify_cert(c)))

    # 2. Disallowed basis op (OR)
    c = copy.deepcopy(cert)
    c["gates"][0][0] = "OR"
    res.append(("disallowed_op", *verify_cert(c)))

    # 3. Depth > 6 violation (chain an extra XOR on an output)
    c = copy.deepcopy(cert)
    o0 = c["outputs"][0]
    # Add dummy gate XOR(0, 0) = 0, then XOR(o0, dummy) -> depth 7 if o0 is at depth 6
    deep_k = max(range(8), key=lambda k: k)  # test any depth-6 output
    c["gates"].append(["XOR", 0, 0])
    d0 = len(c["gates"]) + 16 - 1
    # find an output at depth 6
    depths = [0] * 16
    for op, a, b in c["gates"][:-1]:
        depths.append(1 + max(depths[a], depths[b]))
    o_deep = next(o for o in c["outputs"] if depths[o] == 6)
    idx_o = c["outputs"].index(o_deep)
    c["gates"].append(["XOR", o_deep, d0])
    c["outputs"][idx_o] = len(c["gates"]) + 16 - 1
    c["claimed_size"] = len(c["gates"])
    c["claimed_depth"] = 7
    res.append(("depth_7_exceeded", *verify_cert(c)))

    # 4. Baseline tie (112 gates, depth 6) rejected
    c = copy.deepcopy(cert)
    c["gates"].append(["XOR", 0, 0])
    c["claimed_size"] = len(c["gates"])
    res.append(("tie_with_112_rejected", *verify_cert(c)))

    # 5. Claimed size off-by-one
    c = copy.deepcopy(cert)
    c["claimed_size"] -= 1
    res.append(("claimed_off_by_one", *verify_cert(c)))

    # 6. Non-topological wire
    c = copy.deepcopy(cert)
    c["gates"][0][1] = 16
    res.append(("non_topological", *verify_cert(c)))

    # 7. Swapped outputs
    c = copy.deepcopy(cert)
    c["outputs"][0], c["outputs"][1] = c["outputs"][1], c["outputs"][0]
    res.append(("swapped_outputs", *verify_cert(c)))

    return res


def main():
    t0 = time.time()
    check_sha256sums()
    all_ok = True
    cdir = os.path.join(PKG_DIR, "certs")
    first = None
    for fn in sorted(os.listdir(cdir)):
        if not fn.endswith(".json"):
            continue
        with open(os.path.join(cdir, fn)) as f:
            cert = json.load(f)
        if first is None:
            first = cert
        ok, msg = verify_cert(cert)
        print(f"REAL certs/{fn}: {ok} | {msg}", flush=True)
        all_ok &= ok

    for name, ok, msg in run_controls(first):
        passed = not ok
        print(f"  NEG {name}: {'REJECTED (pass)' if passed else 'ACCEPTED (FAIL)'} -- {msg}", flush=True)
        all_ok &= passed

    print(f"ALL_PASS={all_ok} elapsed={time.time() - t0:.2f}s", flush=True)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
