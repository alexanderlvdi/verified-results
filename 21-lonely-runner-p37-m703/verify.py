#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 21-lonely-runner-p37-m703 (|Z| <= 3 orbit closure).

Re-derives all canonical mod-37 orbits of |Z|=3 (46 orbits, 816 sets), |Z|=2 (9 orbits, 153 sets),
and |Z|=1 (1 orbit, 18 sets), checks 100% split/full coverage, identical depthD_nodes_seen per split
orbit, survivors=0 across all certificates, and confirms 4 negative controls are rejected.
"""
import itertools
import re
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
K, P, L = 18, 37, 19


def ab(x):
    return min(x % P, P - x % P)


def canon(Z):
    return min(tuple(sorted(ab(u * i) for i in Z)) for u in range(1, K + 1))


def verify_all(lines_z3, lines_z2, lines_z1):
    # |Z| = 3
    z3_orbs = {}
    for Z in itertools.combinations(range(1, K + 1), 3):
        z3_orbs.setdefault(canon(Z), []).append(Z)
    assert len(z3_orbs) == 46 and sum(len(v) for v in z3_orbs.values()) == 816

    z3_cert = set()
    for line in lines_z3:
        if "SURVIVOR" in line and "survivors=" not in line:
            raise AssertionError("SURVIVOR line present")
        m = re.search(r"ZDONE K=(\d+) p=(\d+) l=(\d+) filter=(\d+) Z=([\d,]+) .*survivors=(\d+)", line)
        assert m, f"Malformed ZDONE line: {line[:80]}"
        assert m.group(1, 2, 3, 4) == ("18", "37", "19", "1"), "Wrong instance"
        assert m.group(6) == "0", "survivors != 0"
        Z = tuple(int(x) for x in m.group(5).split(","))
        assert len(Z) == 3 and len(set(Z)) == 3
        z3_cert.add(canon(Z))
    assert z3_cert == set(z3_orbs), f"Missing |Z|=3 orbits: {len(z3_cert)}/46"

    # |Z| = 2 and |Z| = 1
    def check_split(zsize, exp_orbs, exp_sets, nparts, exp_sd, lines):
        orbs = {}
        for Z in itertools.combinations(range(1, K + 1), zsize):
            orbs.setdefault(canon(Z), []).append(Z)
        assert len(orbs) == exp_orbs and sum(len(v) for v in orbs.values()) == exp_sets
        parts = {}
        for line in lines:
            if "SURVIVOR" in line and "survivors=" not in line:
                raise AssertionError("SURVIVOR line present")
            m = re.search(
                r"ZPART K=(\d+) p=(\d+) l=(\d+) filter=(\d+) Z=([\d,]+) .*splitd=(\d+) part=(\d+)/(\d+) depthD_nodes_seen=(\d+).*survivors=(\d+)",
                line,
            )
            assert m, f"Malformed ZPART line: {line[:80]}"
            assert m.group(1, 2, 3, 4) == ("18", "37", "19", "1"), "Wrong instance"
            assert int(m.group(6)) == exp_sd and int(m.group(8)) == nparts, "Wrong split params"
            assert m.group(10) == "0", "survivors != 0"
            c = canon(tuple(int(x) for x in m.group(5).split(",")))
            part_k = int(m.group(7))
            depth_d = int(m.group(9))
            assert part_k not in parts.setdefault(c, {}), f"Duplicate part {part_k}"
            parts[c][part_k] = depth_d
        assert set(parts) == set(orbs), f"Missing |Z|={zsize} orbits"
        for c, pk in parts.items():
            assert set(pk) == set(range(nparts)), f"Incomplete parts for {c}"
            assert len(set(pk.values())) == 1, f"Inconsistent depthD_nodes_seen for {c}: {set(pk.values())}"
        return len(orbs), exp_sets

    o2, s2 = check_split(2, 9, 153, 16, 2, lines_z2)
    o1, s1 = check_split(1, 1, 18, 64, 3, lines_z1)
    return (len(z3_orbs), 816), (o2, s2), (o1, s1)


def main():
    t0 = time.time()
    l3 = [l for l in (HERE / "certs_z3.txt").read_text().splitlines() if l.strip()]
    l2 = [l for l in (HERE / "certs_z2.txt").read_text().splitlines() if l.strip()]
    l1 = [l for l in (HERE / "certs_z1.txt").read_text().splitlines() if l.strip()]
    r3, r2, r1 = verify_all(l3, l2, l1)
    print(f"[PASS] |Z|=3: {r3[0]}/46 orbits ({r3[1]}/816 sets); |Z|=2: {r2[0]}/9 ({r2[1]}/153); |Z|=1: {r1[0]}/1 ({r1[1]}/18), 0 survivors")

    # 4 Negative Controls
    ncs = [
        ("NC1_dropped_part", l3, l2[:-1], l1),
        ("NC2_tampered_depthD", l3, l2, [re.sub(r"depthD_nodes_seen=\d+", "depthD_nodes_seen=999999", l1[0])] + l1[1:]),
        ("NC3_nonzero_survivors", [l3[0].replace("survivors=0", "survivors=1")] + l3[1:], l2, l1),
        ("NC4_wrong_l38", l3, [l2[0].replace("l=19", "l=38")] + l2[1:], l1),
    ]
    for name, a3, a2, a1 in ncs:
        rejected = False
        try:
            verify_all(a3, a2, a1)
        except AssertionError:
            rejected = True
        assert rejected, f"{name} unexpectedly passed!"
        print(f"[PASS {name}] Rejected corrupted certificate")

    print(f"VERDICT: PASS (Lonely Runner K=18, p=37, l=19 |Z|<=3 closed) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
