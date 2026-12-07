#!/usr/bin/env python3
"""Standalone exact verifier (zero shared search code) for Zarankiewicz lower-bound
certificates: z(23,23;3,4) >= 265, open cells z(n,n;3,4) n=24..32, and
7 rectangular z(m,n;3,3) beats vs iscottyd/zarankiewicz R23.
Checks SHA256SUMS, exact dimensions/0-1/weight, both row-side and col-side
K_{s,t}-freeness, strict improvement over live baselines, and 6 negative controls.
"""
import hashlib
import itertools
import os
import re
import sys
import time

PKG_DIR = os.path.dirname(os.path.abspath(__file__))

# Live primary baselines (Ye Zenodo 24671075 for (3,4) n<=23; iscottyd R23 for (3,3))
BASELINES = {
    (23, 23, 3, 4): (253, "Ye Zenodo 24671075 (2026-11-30)"),
    (24, 24, 3, 4): (258, "Implied 253+5 from Ye n=23"),
    (25, 25, 3, 4): (293, "Implied 288+5 from n=24"),
    (26, 26, 3, 4): (298, "Implied 288+10 from n=24"),
    (27, 27, 3, 4): (303, "Implied 288+15 from n=24"),
    (28, 28, 3, 4): (308, "Implied 288+20 from n=24"),
    (29, 29, 3, 4): (313, "Implied 288+25 from n=24"),
    (30, 30, 3, 4): (318, "Implied 288+30 from n=24"),
    (31, 31, 3, 4): (323, "Implied 288+35 from n=24"),
    (32, 32, 3, 4): (328, "Implied 288+40 from n=24"),
    (13, 25, 3, 3): (148, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
    (13, 26, 3, 3): (152, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
    (13, 27, 3, 3): (156, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
    (13, 28, 3, 3): (160, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
    (14, 26, 3, 3): (159, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
    (14, 27, 3, 3): (164, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
    (14, 28, 3, 3): (169, "iscottyd/zarankiewicz MASTER_TABLE_R23"),
}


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


def verify_matrix(rows, m, n, s, t, claimed_k, lb):
    if len(rows) != m:
        return False, f"row count {len(rows)} != {m}"
    for r_i, row in enumerate(rows):
        if len(row) != n or set(row) - {"0", "1"}:
            return False, f"bad row {r_i}"
    ones = sum(row.count("1") for row in rows)
    if ones != claimed_k:
        return False, f"ones {ones} != claimed {claimed_k}"
    if ones <= lb:
        return False, f"ones {ones} not strictly > baseline {lb}"

    row_masks = [int(r[::-1], 2) for r in rows]
    for comb in itertools.combinations(range(m), s):
        inter = row_masks[comb[0]]
        for idx in comb[1:]:
            inter &= row_masks[idx]
        if inter.bit_count() >= t:
            return False, f"forbidden K_{{{s},{t}}} on rows {comb}"

    # Dual check from column side
    col_masks = []
    for c in range(n):
        mask = 0
        for r in range(m):
            if rows[r][c] == "1":
                mask |= 1 << r
        col_masks.append(mask)
    for comb in itertools.combinations(range(n), t):
        inter = col_masks[comb[0]]
        for idx in comb[1:]:
            inter &= col_masks[idx]
        if inter.bit_count() >= s:
            return False, f"forbidden K_{{{s},{t}}} on cols {comb}"

    return True, f"OK: z({m},{n};{s},{t}) >= {ones} > {lb}"


def main():
    t0 = time.time()
    check_sha256sums()
    cdir = os.path.join(PKG_DIR, "certs")
    all_ok = True
    first = None
    pat = re.compile(r"^z_(\d+)_(\d+)_(\d+)_(\d+)_k(\d+)\.txt$")
    for fn in sorted(os.listdir(cdir)):
        mobj = pat.match(fn)
        if not mobj:
            continue
        m, n, s, t, k = map(int, mobj.groups())
        lb, src = BASELINES[(m, n, s, t)]
        with open(os.path.join(cdir, fn)) as f:
            rows = [line.strip() for line in f if line.strip()]
        if first is None:
            first = (rows, m, n, s, t, k, lb)
        ok, msg = verify_matrix(rows, m, n, s, t, k, lb)
        print(f"REAL certs/{fn}: {ok} | {msg} ({src})", flush=True)
        all_ok &= ok

    rows, m, n, s, t, k, lb = first
    controls = []
    # 1. Planted K_{3,4} in first 3 rows, 4 cols
    r1 = [list(r) for r in rows]
    for i in range(s):
        for j in range(t):
            r1[i][j] = "1"
    r1s = ["".join(r) for r in r1]
    controls.append(("planted_K34", verify_matrix(r1s, m, n, s, t, sum(x.count("1") for x in r1s), lb)))
    # 2. Wrong claimed k (off by one)
    controls.append(("claimed_k_off_by_one", verify_matrix(rows, m, n, s, t, k + 1, lb)))
    # 3. Sub-SOTA tie rejected (delete ones down to lb)
    r3 = [list(r) for r in rows]
    rem = k - lb
    for i in range(m):
        for j in range(n):
            if rem > 0 and r3[i][j] == "1":
                r3[i][j] = "0"
                rem -= 1
    controls.append(("sub_sota_tie", verify_matrix(["".join(r) for r in r3], m, n, s, t, lb, lb)))
    # 4. Truncated row count
    controls.append(("truncated_rows", verify_matrix(rows[:-1], m, n, s, t, k, lb)))
    # 5. Non-binary char
    r5 = ["2" + rows[0][1:]] + rows[1:]
    controls.append(("non_binary_char", verify_matrix(r5, m, n, s, t, k, lb)))
    # 6. Wrong column width
    r6 = [rows[0][:-1]] + rows[1:]
    controls.append(("wrong_col_width", verify_matrix(r6, m, n, s, t, k, lb)))

    for name, (ok, msg) in controls:
        passed = not ok
        print(f"  NEG {name}: {'REJECTED (pass)' if passed else 'ACCEPTED (FAIL)'} -- {msg}", flush=True)
        all_ok &= passed

    print(f"ALL_PASS={all_ok} elapsed={time.time() - t0:.2f}s", flush=True)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
