#!/usr/bin/env python3
"""Self-contained pure-Python (stdlib only) verifier for our Theta(C_7) > 3.2588407448... record.

Verifies from upstream Sparks/LVfa data pins:
1. Upstream data file SHA256 hashes.
2. Exact 5D independence of all factors F[0..N_f-1] in C_7^{x5} and symmetry of separation matrix S.
3. Exact row separation across all side books k=3..9 (110,168,669 side pairs via bitmasks),
   exact parity (V - D) % 2 == 0, and exact (J_k, Q_k) totals.
4. Exact outer BPZ/Tandon node DAG, S3b/K4a label expansion, 22,001 rectangles, and 379,320 tail
   pair checks, proving exact 700D independent set mass M_new > M_Sparks and strict 700th-root enclosure.
5. Negative controls (--negative-controls) verifying 4 adversarial corruptions fail loudly.
"""

import argparse
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

UPSTREAM_PINS = {
    "data/bpz_seed.json": "fc10630c2b33803fbac4987fb3d195cfa0c7af308e1cc46a66a0f39e74fdc5e8",
    "data/rules.json": "074adea9b28907e5a14cb40a1f7f34509e6c0a99d103ad915cd8c6044e479e80",
    "data/exchanges.txt": "6c51c1bb85045e7afb575f1d570ea9e13ac52211375a646f854b645b3c9be131",
    "data/rectangles.json.gz": "3ce42a57757da666b9ed07b705b023d28907be6bf02f97636f247e7f3092055c",
    "data/side_codes.json.gz": "f2ea7024449d3ead04400230b39c5fbca54c667844a1a52c4d360a3e3e392db1",
    "data/claim.json": "7d3d4a30d56e071bd94c92d88be528515a4880f48fcc04b4ade5827e719ef2bb",
}

SPARKS_M = (
    "13937863427720427753504937070199174890111691991321544804939252421026374813333677776279833760378978547"
    "14168636661137928836954945278696637954881147740658334706105716816872977799840761738553331329248082188"
    "13401171987852273877509461747948237758270688213117533297991579716601634473827674148235416661201531952"
    "677962373180634886269469455473645030682122639219240887361"
)
SPARKS_ROOT = "3.258840743626256307481363428131"


def load_json(path: Path):
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    return json.loads(raw)


def verify_all(cert_path: Path, upstream_dir: Path, corrupt_mode=None):
    t_start = time.time()
    for rel, expected_sha in UPSTREAM_PINS.items():
        actual_sha = hashlib.sha256((upstream_dir / rel).read_bytes()).hexdigest()
        assert actual_sha == expected_sha, f"Upstream pin mismatch for {rel}"

    cert = json.loads(cert_path.read_text())
    if corrupt_mode == "bad_factor":
        cert["factors"][-1] = list(cert["factors"][-1]) + [cert["factors"][-1][0]]
    elif corrupt_mode == "bad_edit":
        cert["edits"]["4"][0][2] = 0
    elif corrupt_mode == "bad_sidecount":
        cert["sideCounts"]["4"][1] = str(int(cert["sideCounts"]["4"][1]) + 1)
    elif corrupt_mode == "bad_root":
        r = cert["root"]
        cert["root"] = r[:-1] + str((int(r[-1]) + 1) % 10)

    b = load_json(upstream_dir / "data/bpz_seed.json")
    code = load_json(upstream_dir / "data/side_codes.json.gz")
    rects = load_json(upstream_dir / "data/rectangles.json.gz")
    rules = load_json(upstream_dir / "data/rules.json")

    # 1. Build C_7^{x5} geometry and verify all factors
    N = 16807
    coords = [tuple((x // (7**i)) % 7 for i in range(5)) for x in range(N)]
    near_bits = [0] * N
    for x in range(N):
        a = coords[x]
        q = [0]
        for i in range(5):
            q = [p + ((a[i] + t) % 7) * (7**i) for p in q for t in (-1, 0, 1)]
        mask = 0
        for p in q:
            mask |= 1 << p
        near_bits[x] = mask

    def near_mask_of(pts):
        m = 0
        for x in pts:
            m |= near_bits[x]
        return m

    h_mask = near_mask_of(b["PH"])
    v_mask = near_mask_of(b["PV"])
    O = [x[0] for x in b["private_pairs"]]
    os_set = set(O)
    N0 = [x for x in b["X"] if not ((h_mask >> x) & 1) and not ((v_mask >> x) & 1)]
    D = [x for x in b["X"] if (h_mask >> x) & 1]
    A = [x for x in b["X"] if (v_mask >> x) & 1]
    Z = [x for x in N0 if x not in (4092, 15643)] + [6494, 15685]
    F = [[x for x in b["I0"] if x not in os_set], N0, A, D, O, b["PH"], b["PV"], Z] + cert["factors"]

    point_pairs = 0
    pts_mask = []
    ne_mask = []
    for fi, fac in enumerate(F):
        assert len(set(fac)) == len(fac), f"Duplicate vertex in factor F[{fi}]"
        pm = 0
        nm = 0
        for x in fac:
            assert isinstance(x, int) and 0 <= x < N, f"Out-of-range vertex {x}"
            assert not ((nm >> x) & 1), f"Factor F[{fi}] not independent at {x}"
            pm |= 1 << x
            nm |= near_bits[x]
        point_pairs += len(fac) * (len(fac) - 1) // 2
        pts_mask.append(pm)
        ne_mask.append(nm)

    nF = len(F)
    S = [[(ne_mask[i] & pts_mask[j]) == 0 for j in range(nF)] for i in range(nF)]
    for i in range(nF):
        for j in range(nF):
            assert S[i][j] == S[j][i], "Separation asymmetry"

    even_mask = ne_mask[1]
    odd_mask = near_mask_of(A + D)
    W = []
    for fac in F:
        hh = [0, 0, 0, 0]
        for x in fac:
            a, b0, c, d0, e = coords[x]
            y = a + 7 * ((2 - c) % 7) + 49 * e + 343 * b0 + 2401 * ((2 - d0) % 7)
            hh[((even_mask >> y) & 1) + 2 * ((odd_mask >> y) & 1)] += 1
        z0, e0, o0, t0 = hh
        W.append((z0 + e0 + o0 + t0, e0 + o0 + t0, e0 + o0, e0 - o0))

    # 2. Verify all side books k=3..9
    L = "BNADOHVZ"
    side_pairs = 0
    for k in range(3, 10):
        rows = [[L.index(c) for c in w] for w in code[str(k)]]
        n = len(rows)
        for i, j, a in cert["edits"][str(k)]:
            assert 0 <= i < n and 0 <= j < k and 0 <= a < nF
            rows[i][j] = a
        cols = [[0] * nF for _ in range(k)]
        for i, row in enumerate(rows):
            bit = 1 << i
            for j, a in enumerate(row):
                cols[j][a] |= bit
        con = [[0] * nF for _ in range(k)]
        for j in range(k):
            for a in range(nF):
                m = 0
                for b_idx in range(nF):
                    if not S[a][b_idx]:
                        m |= cols[j][b_idx]
                con[j][a] = m

        J = 0
        Q = 0
        for i, row in enumerate(rows):
            m = (1 << n) - 1
            for j in range(k):
                m &= con[j][row[j]]
            assert m == (1 << i), f"Side row separation failed at k={k}, row={i}"
            pj = pu = pv = pd = 1
            for a in row:
                ws, wu, wv, wd = W[a]
                pj *= ws
                pu *= wu
                pv *= wv
                pd *= wd
            assert (pv - pd) % 2 == 0, f"Parity failed at k={k}, row={i}"
            J += pj
            Q += pj - pu + (pv - pd) // 2

        assert [str(J), str(Q)] == cert["sideCounts"][str(k)], f"sideCounts mismatch at k={k}"
        side_pairs += n * (n - 1) // 2

    # 3. Verify outer BPZ/Tandon DAG, rectangle separation, mass, and strict root enclosure
    ALPHA = "BNADOHV"
    REL = {p for x in "BO BH BV NA ND NO NH NV AD AH DV".split() for p in (x, x[1] + x[0])}
    FLIP = {"A": "D", "D": "A", "H": "V", "V": "H"}

    def calc_weights(rule, fs):
        out = {}
        for a in ALPHA:
            tot = 0
            for w in rule[a]:
                prod = 1
                for j, l in enumerate(w):
                    prod *= fs[j][l]
                tot += prod
            out[a] = tot
        return out

    side_map = {k: (int(v[0]), int(v[1])) for k, v in cert["sideCounts"].items()}
    for k in range(2, 10):
        j_v, q_v = side_map[str(k)]
        assert j_v >= q_v >= 0

    seed_s = dict(zip(ALPHA, [359, 322, 19, 26, 8, 8, 8]))
    nodes = []
    idx_map = []
    dedup = {}
    for ni, r in enumerate(rects["nodes"]):
        op = r[0]
        args = r[1:]
        arity = {"b": 0, "f": 1, "p": 2, "h": 3}[op]
        assert len(args) == arity + (2 if op == "h" else 0)
        for v in args[:arity]:
            assert isinstance(v, int) and 0 <= v < ni
        if op == "h":
            assert args[arity] in ("own", "flat") and args[arity + 1] in ("own", "flat")
        key = (op, *[idx_map[v] for v in args[:arity]], *args[arity:])
        if key in dedup:
            idx_map.append(dedup[key])
            continue
        if op == "b":
            g = {"key": key, "frame": "base", "width": 5, "ord": True, "s": seed_s}
        elif op == "f":
            a = nodes[key[1]]
            fr = a["frame"][2:] if a["frame"].startswith("f:") else "f:" + a["frame"]
            g = {"key": key, "frame": fr, "width": a["width"], "ord": a["ord"],
                 "s": {x: a["s"][FLIP.get(x, x)] for x in ALPHA}}
        else:
            l, rgt = key[1], key[2]
            a, b_node = nodes[l], nodes[rgt]
            s = calc_weights(rules["S2a"], [a["s"], b_node["s"]])
            if op == "h":
                src, hm, vm = key[3], key[4], key[5]
                x = nodes[src]
                assert x["width"] == a["width"] and x["frame"] == a["frame"]

                def sp(m):
                    if m == "own":
                        f_val = a["s"]["A"] + a["s"]["D"]
                        return a["s"]["N"] + f_val, f_val
                    assert a["ord"]
                    return side_map[str(a["width"] // 5)]

                jh, qh = sp(hm)
                jv, qv = sp(vm)
                s["N"] = x["s"]["N"] * b_node["s"]["N"] + qh * b_node["s"]["D"] + qv * b_node["s"]["A"]
                s["A"] = x["s"]["A"] * b_node["s"]["N"] + (jh - qh) * b_node["s"]["D"]
                s["D"] = x["s"]["D"] * b_node["s"]["N"] + (jv - qv) * b_node["s"]["A"]
            assert all(v >= 0 for v in s.values())
            g = {"key": key, "frame": f"p:{l},{rgt}", "width": a["width"] + b_node["width"],
                 "ord": (op == "p" and a["ord"] and b_node["ord"]), "s": s}
        dedup[key] = len(nodes)
        idx_map.append(len(nodes))
        nodes.append(g)

    memo = {}

    def ns(i, a, j, b_lbl):
        k_ns = (i, a, j, b_lbl)
        if k_ns in memo:
            return memo[k_ns]
        if a + b_lbl not in REL:
            memo[k_ns] = False
            return False
        if i == j:
            memo[k_ns] = True
            return True
        u, v = nodes[i], nodes[j]
        if u["width"] != v["width"] or u["frame"] != v["frame"]:
            memo[k_ns] = False
            return False
        if a in "BOHV" or b_lbl in "BOHV":
            memo[k_ns] = True
            return True
        p, q = u["key"], v["key"]
        if p[0] == "f" and q[0] == "f":
            res = ns(p[1], FLIP.get(a, a), q[1], FLIP.get(b_lbl, b_lbl))
            memo[k_ns] = res
            return res
        if p[0] not in "ph" or q[0] not in "ph" or p[1] != q[1] or p[2] != q[2]:
            memo[k_ns] = False
            return False
        x, h1, v1 = p[3:] if p[0] == "h" else (p[1], "own", "own")
        y, h2, v2 = q[3:] if q[0] == "h" else (q[1], "own", "own")
        ab = "".join(sorted((a, b_lbl)))
        if ab == "AN" and h1 != h2:
            memo[k_ns] = False
            return False
        if ab == "DN" and v1 != v2:
            memo[k_ns] = False
            return False
        res = ns(x, a, y, b_lbl)
        memo[k_ns] = res
        return res

    reps = []
    for r in rects["representations"]:
        assert len(r) in (1, 3)
        ids = [idx_map[i] for i in r]
        gs = [nodes[i] for i in ids]
        if len(r) == 3:
            assert [g["width"] for g in gs] == [40, 80, 55]
        s = gs[0]["s"] if len(ids) == 1 else calc_weights(rules["S3b"], [g["s"] for g in gs])
        reps.append({"ids": ids, "width": sum(g["width"] for g in gs), "s": s})

    ports = []
    for r_idx, a in rects["tokens"]:
        w = reps[r_idx]["s"][a]
        assert w > 0
        ports.append((reps[r_idx]["ids"], a, w, reps[r_idx]["width"]))

    np_cnt = len(ports)
    sep_ports = [[False] * np_cnt for _ in range(np_cnt)]
    for u_i in range(np_cnt):
        ui_ids, ua, _, _ = ports[u_i]
        for v_i in range(u_i, np_cnt):
            vi_ids, va, _, _ = ports[v_i]
            if ui_ids == vi_ids:
                val = (ua + va) in REL
            elif len(ui_ids) == 1 and len(vi_ids) == 1:
                val = ns(ui_ids[0], ua, vi_ids[0], va)
            else:
                val = False
            sep_ports[u_i][v_i] = sep_ports[v_i][u_i] = val

    def wt(tup):
        res = 1
        for i in tup:
            res *= ports[i][2]
        return res

    def sep_tup(t1, t2):
        for x, y in zip(t1, t2):
            if sep_ports[x][y]:
                return True
        return False

    parents = rects["parents"]
    templates = rects["templates"]
    tails = rects["tail_triples"]

    mass = 0
    rc = 0
    unresolved = 0
    checks = 0
    p_info = []
    for i, p in enumerate(parents):
        pre = p[:7]
        pw = wt(pre)
        t_list = [tails[j] for j in templates[p[7]]]
        rc += len(t_list)
        tw = 0
        for j in range(len(t_list)):
            tw += wt(t_list[j])
            for k in range(j):
                checks += 1
                assert sep_tup(t_list[j], t_list[k])
        mass += pw * tw
        p_info.append((pre, t_list))

    for i in range(len(p_info)):
        pre_i, ti = p_info[i]
        for j in range(i):
            pre_j, tj = p_info[j]
            if not sep_tup(pre_i, pre_j):
                unresolved += 1
                for x in ti:
                    for y in tj:
                        checks += 1
                        assert sep_tup(x, y)

    assert rc == 22001 and unresolved == 4571 and checks == 379320
    assert mass == int(cert["M"])
    assert mass > int(SPARKS_M), f"Did not beat Sparks M! {mass} <= {SPARKS_M}"

    root_int = int(cert["root"].replace(".", ""))
    scale = 10**21000
    assert (root_int**700) < mass * scale < ((root_int + 1) ** 700), "Strict root enclosure failed"
    assert cert["root"] > SPARKS_ROOT

    elapsed = time.time() - t_start
    print(
        f"[PASS] Verified M > M_Sparks: root={cert['root']} (vs Sparks {SPARKS_ROOT}), "
        f"sidePairs={side_pairs}, pointPairs={point_pairs}, tailChecks={checks} in {elapsed:.2f}s"
    )


def run_negative_controls(cert_path: Path, upstream_dir: Path):
    controls = [
        ("bad_factor", "Duplicate vertex in new 5D factor"),
        ("bad_edit", "Incompatible side-code edit breaks row separation"),
        ("bad_sidecount", "Forged +1 in sideCounts Q_4"),
        ("bad_root", "Corrupted last digit of 700th root"),
    ]
    for mode, desc in controls:
        try:
            verify_all(cert_path, upstream_dir, corrupt_mode=mode)
        except AssertionError as e:
            print(f"[PASS NC:{mode}] Correctly rejected ({desc}): {e}")
        else:
            raise RuntimeError(f"Negative control {mode} unexpectedly passed!")
    print(f"ALL {len(controls)} NEGATIVE CONTROLS PASSED")


if __name__ == "__main__":
    HERE = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--cert",
        default=str(HERE / "candidate_cert.json"),
    )
    ap.add_argument(
        "--upstream",
        default=str(HERE / "upstream"),
    )
    ap.add_argument("--no-negative-controls", action="store_true")
    args = ap.parse_args()
    verify_all(Path(args.cert), Path(args.upstream))
    if not args.no_negative_controls:
        run_negative_controls(Path(args.cert), Path(args.upstream))
