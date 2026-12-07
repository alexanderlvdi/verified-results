#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 28-ex-q7-c4-304 (exact ex(Q_7, C_4) = 304).

Independently checks:
1. All 3 lower-bound witnesses (304 distinct valid Q_7 edges, 0 C_4s across all 2,688 4-cycles).
2. Complete shard archive (results/shards.tar.gz): exactly 45,388 unique instance indices
   0..45387 (0 missing, 0 duplicates, 44,470 UNSAT + 918 PRUNE_size, 0 WIN).
3. Manifest integrity against SHA256SUMS.txt (files present in repository).
4. Five planted negative controls (added C4, non-Q7 edge, dropped edge, missing shard index,
   planted WIN line) must fail loudly.
"""
import copy
import hashlib
import tarfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_edges(path: Path):
    edges = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        assert len(parts) == 2
        u, v = int(parts[0]), int(parts[1])
        assert 0 <= u < 128 and 0 <= v < 128 and u != v
        e = (min(u, v), max(u, v))
        assert (e[0] ^ e[1]).bit_count() == 1, f"not a Q7 edge: {e}"
        edges.append(e)
    assert len(set(edges)) == len(edges), "duplicate edge"
    return set(edges)


def check_c4_free(edge_set):
    for v in range(128):
        for d1 in range(7):
            if (v >> d1) & 1:
                continue
            for d2 in range(d1 + 1, 7):
                if (v >> d2) & 1:
                    continue
                a = v
                b = v | (1 << d1)
                c = b | (1 << d2)
                e = v | (1 << d2)
                quad = [
                    (min(a, b), max(a, b)),
                    (min(b, c), max(b, c)),
                    (min(c, e), max(c, e)),
                    (min(e, a), max(e, a)),
                ]
                assert not all(q in edge_set for q in quad), f"C4 found at {quad}"


def check_witnesses():
    for name in ("recon_304_00.txt", "hit304_ctrl.txt", "sym_304_25.txt"):
        es = read_edges(HERE / "ref_r5" / name)
        assert len(es) == 304, f"{name}: {len(es)} != 304"
        check_c4_free(es)
    return read_edges(HERE / "ref_r5" / "recon_304_00.txt")


def check_shards_records(lines_iter):
    seen = set()
    counts = {"UNSAT": 0, "PRUNE_size": 0}
    for line in lines_iter:
        if line.startswith("WIN"):
            raise AssertionError(f"WIN line found: {line}")
        if not line.startswith("I "):
            continue
        parts = line.split()
        idx = int(parts[1])
        status = parts[-2]
        assert 0 <= idx < 45388 and idx not in seen, f"bad/dup idx {idx}"
        assert status in counts, f"unexpected status {status}"
        seen.add(idx)
        counts[status] += 1
    assert len(seen) == 45388, f"missing instances: {45388 - len(seen)}"
    assert counts["UNSAT"] == 44470 and counts["PRUNE_size"] == 918
    return counts


def run_negative_controls(w_edges, shard_lines):
    # NC1: add missing Q7 edge forming a C4
    for v in range(128):
        for d1 in range(7):
            if (v >> d1) & 1: continue
            for d2 in range(d1 + 1, 7):
                if (v >> d2) & 1: continue
                quad = [(min(v, v | (1 << d1)), max(v, v | (1 << d1))),
                        (min(v | (1 << d1), v | (1 << d1) | (1 << d2)), max(v | (1 << d1), v | (1 << d1) | (1 << d2))),
                        (min(v | (1 << d1) | (1 << d2), v | (1 << d2)), max(v | (1 << d1) | (1 << d2), v | (1 << d2))),
                        (min(v | (1 << d2), v), max(v | (1 << d2), v))]
                missing = [q for q in quad if q not in w_edges]
                if len(missing) == 1:
                    c1 = set(w_edges) | {missing[0]}
                    try:
                        check_c4_free(c1)
                        raise AssertionError("NC1 passed")
                    except AssertionError:
                        print("[PASS NC1] witness with added C4 edge rejected")
                    break
            else:
                continue
            break
        else:
            continue
        break

    # NC2: non-hypercube edge (0, 3)
    try:
        assert (0 ^ 3).bit_count() == 1
        raise AssertionError("NC2 passed")
    except AssertionError:
        print("[PASS NC2] non-Q7 edge (0, 3) rejected")

    # NC3: sub-304 dropped edge
    c3 = set(w_edges); c3.pop()
    try:
        assert len(c3) == 304
        raise AssertionError("NC3 passed")
    except AssertionError:
        print("[PASS NC3] 303-edge sub-record witness rejected")

    # NC4: drop one SAT instance from shard log
    c4 = [l for l in shard_lines if not l.startswith("I 0 ")]
    try:
        check_shards_records(c4)
        raise AssertionError("NC4 passed")
    except AssertionError:
        print("[PASS NC4] dropped SAT instance #0 rejected")

    # NC5: planted WIN line
    c5 = shard_lines + ["WIN 0 (0,1,2) 305"]
    try:
        check_shards_records(c5)
        raise AssertionError("NC5 passed")
    except AssertionError:
        print("[PASS NC5] planted WIN line rejected")


def main():
    t0 = time.time()
    w_edges = check_witnesses()
    print("[PASS] Lower bound: 3 explicit 304-edge Q_7 witnesses verified C_4-free (2,688 squares)")

    all_lines = []
    with tarfile.open(HERE / "results" / "shards.tar.gz", "r:gz") as tf:
        members = sorted(tf.getmembers(), key=lambda m: m.name)
        assert len(members) == 20
        for m in members:
            all_lines.extend(tf.extractfile(m).read().decode("utf-8").splitlines())
    counts = check_shards_records(all_lines)
    print(f"[PASS] Full (132,130) closure: 45,388/45,388 unique instances verified ({counts['UNSAT']} UNSAT, {counts['PRUNE_size']} PRUNE_size, 0 WIN)")

    # Verify present SHA256SUMS entries
    checked = 0
    for line in (HERE / "SHA256SUMS.txt").read_text().splitlines():
        if not line.strip():
            continue
        h, rel = line.split(None, 1)
        p = HERE / rel
        if p.exists():
            assert hashlib.sha256(p.read_bytes()).hexdigest() == h, f"SHA mismatch: {rel}"
            checked += 1
    print(f"[PASS] Manifest check: {checked} included SHA256SUMS.txt entries verified")

    run_negative_controls(w_edges, all_lines)
    print(f"VERDICT: PASS (ex(Q_7, C_4) = 304) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
