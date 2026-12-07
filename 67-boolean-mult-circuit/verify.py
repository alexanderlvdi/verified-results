#!/usr/bin/env python3
"""Standalone exact verifier (zero shared search code) for B2 Boolean integer multipliers MULT_3..MULT_8.
Checks SHA256SUMS, DAG topology, non-degenerate B2 gates (tt not in {0,3,5,10,12,15}),
exhaustive correctness on all 2^(2n) inputs, strict size < Sergeev Table 1 baseline L(n),
and 9 planted negative controls per certificate (54/54 total).
"""
import copy
import hashlib
import json
import os
import sys
import tempfile
import time

PKG_DIR = os.path.dirname(os.path.abspath(__file__))

# Sergeev, arXiv:1602.02362v1, Table 1, L(m)
BASELINE = {1: 1, 2: 8, 3: 30, 4: 61, 5: 105, 6: 158, 7: 224, 8: 299, 9: 387}
DEGENERATE_TTS = {0, 3, 5, 10, 12, 15}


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


def verify(path):
    try:
        with open(path) as f:
            d = json.load(f)
        n = d["n"]
        gates = d["gates"]
        outs = d["outs"]
        claimed = d["claimed_size"]
        if d.get("basis") != "B2":
            return False, "basis must be B2"
        if not (isinstance(n, int) and 1 <= n <= 9):
            return False, "bad n"
        if not isinstance(gates, list) or not isinstance(outs, list):
            return False, "malformed"
    except Exception as e:
        return False, f"malformed file: {type(e).__name__}"

    nin = 2 * n
    if len(gates) != claimed:
        return False, f"claimed_size {claimed} != actual gate count {len(gates)}"
    if len(outs) != 2 * n:
        return False, f"need {2 * n} outputs, got {len(outs)}"
    for k, g in enumerate(gates):
        if not (isinstance(g, list) and len(g) == 3 and all(isinstance(v, int) for v in g)):
            return False, f"gate {k} malformed"
        tt, a, b = g
        if not (0 <= tt < 16):
            return False, f"gate {k} bad truth table"
        if tt in DEGENERATE_TTS:
            return False, f"gate {k} has degenerate unary/constant truth table {tt}"
        if not (0 <= a < nin + k and 0 <= b < nin + k):
            return False, f"gate {k} not topological"
    for o in outs:
        if not (isinstance(o, int) and 0 <= o < nin + len(gates)):
            return False, "bad output index"

    N = 1 << nin
    full = (1 << N) - 1
    vals = []
    for i in range(nin):
        block = (1 << (1 << i)) - 1
        period = 1 << (i + 1)
        v = 0
        for start in range(1 << i, N, period):
            v |= block << start
        vals.append(v)

    for tt, a, b in gates:
        va, vb = vals[a], vals[b]
        r = 0
        if tt & 1:
            r |= ~va & ~vb
        if tt & 2:
            r |= ~va & vb
        if tt & 4:
            r |= va & ~vb
        if tt & 8:
            r |= va & vb
        vals.append(r & full)

    mask_n = (1 << n) - 1
    for k in range(2 * n):
        want = 0
        for t in range(N):
            if (((t & mask_n) * (t >> n)) >> k) & 1:
                want |= 1 << t
        if vals[outs[k]] != want:
            return False, f"output bit {k} wrong"

    base = BASELINE[n]
    if not len(gates) < base:
        return False, f"correct but size {len(gates)} not strictly below baseline {base}"
    return True, f"OK: MULT_{n} correct on all {N} inputs, size {len(gates)} < baseline {base} (Sergeev 1602.02362 Table 1)"


def controls(path):
    d = json.load(open(path))
    res = []
    with tempfile.TemporaryDirectory() as tmp:
        def run(name, obj=None, raw=None):
            p = os.path.join(tmp, name + ".json")
            with open(p, "w") as f:
                f.write(raw if raw is not None else json.dumps(obj))
            ok, msg = verify(p)
            res.append((name, ok, msg))

        c = copy.deepcopy(d); k = c["outs"][-2] - 2 * c["n"]; c["gates"][k][0] ^= 0b1001; run("corrupted_gate", c)
        c = copy.deepcopy(d); c["claimed_size"] -= 1; run("claimed_off_by_one", c)
        c = copy.deepcopy(d); c["outs"][1], c["outs"][2] = c["outs"][2], c["outs"][1]; run("swapped_outputs", c)
        c = copy.deepcopy(d); c["n"] += 1; run("wrong_n", c)
        c = copy.deepcopy(d); base = BASELINE[c["n"]]
        while len(c["gates"]) < base:
            c["gates"].append([6, 0, 1])
        c["claimed_size"] = len(c["gates"]); run("tie_with_baseline", c)
        run("malformed", raw='{"n": 3, "gates": [[6,0,')
        c = copy.deepcopy(d); c["gates"][0][1] = 2 * c["n"] + len(c["gates"]); run("non_topological", c)
        c = copy.deepcopy(d); c["basis"] = "AIG"; run("wrong_basis", c)
        c = copy.deepcopy(d); c["gates"].append([3, 0, 1]); c["claimed_size"] += 1; run("degenerate_unary_gate", c)
    return res


def main():
    t0 = time.time()
    allok = True
    if len(sys.argv) > 1 and sys.argv[1] == "--controls":
        for p in sys.argv[2:]:
            ok, msg = verify(p)
            print("REAL", p, ok, msg)
            allok &= ok
            for name, nok, nmsg in controls(p):
                print(f"  NEG {name}: {'REJECTED (pass)' if not nok else 'ACCEPTED (FAIL)'} -- {nmsg}")
                allok &= (not nok)
    elif len(sys.argv) > 1:
        for p in sys.argv[1:]:
            ok, msg = verify(p)
            print(p, ok, msg)
            allok &= ok
    else:
        check_sha256sums()
        cdir = os.path.join(PKG_DIR, "certs")
        paths = [os.path.join(cdir, fn) for fn in sorted(os.listdir(cdir)) if fn.endswith(".json")]
        for p in paths:
            ok, msg = verify(p)
            print("REAL", os.path.relpath(p, PKG_DIR), ok, msg)
            allok &= ok
            for name, nok, nmsg in controls(p):
                print(f"  NEG {name}: {'REJECTED (pass)' if not nok else 'ACCEPTED (FAIL)'} -- {nmsg}")
                allok &= (not nok)
    print(f"ALL_PASS={allok} elapsed={time.time() - t0:.2f}s")
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
