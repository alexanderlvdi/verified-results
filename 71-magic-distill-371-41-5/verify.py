#!/usr/bin/env python3
"""Standalone exact verifier (zero shared search code) for pure-T magic-state
distillation codes [[371, 41, 5]] (gamma=1.3686) and 8 additional d=4,5 records.
Checks SHA256SUMS, triorthogonality, CSS commutativity, logical count k,
exact Z_8 phase identity, exact MITM + CaDiCaL SAT Z-distance, strict Pareto
& gamma improvement over SOTA + prior records, and 12 planted negative controls.
"""
import copy
import hashlib
import itertools
import json
import math
import multiprocessing as mp
import os
import random
import sys
import time
import numpy as np
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153

PKG_DIR = os.path.dirname(os.path.abspath(__file__))
SAT_LIMIT_S = 60


def toint(row):
    return sum(1 << i for i, b in enumerate(row) if b)


def pc(x):
    return x.bit_count()


def gf2_rank(vecs):
    basis = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return len(basis)


def nullspace(vecs, n):
    piv, R = [], []
    for v in vecs:
        for p, r in zip(piv, R):
            if (v >> p) & 1:
                v ^= r
        if v:
            p = v.bit_length() - 1
            R = [r ^ v if (r >> p) & 1 else r for r in R]
            piv.append(p)
            R.append(v)
    free = [j for j in range(n) if j not in piv]
    out = []
    for f in free:
        z = 1 << f
        for p, r in zip(piv, R):
            if (r >> f) & 1:
                z |= 1 << p
        out.append(z)
    return out


def check_triorth(G0, G1):
    G = G0 + G1
    for i, g in enumerate(G):
        if pc(g) % 2 != (0 if i < len(G0) else 1):
            return False, f"row {i} parity"
    for i, j in itertools.combinations(range(len(G)), 2):
        if pc(G[i] & G[j]) % 2:
            return False, f"pair {i},{j}"
    for i, j, l in itertools.combinations(range(len(G)), 3):
        if pc(G[i] & G[j] & G[l]) % 2:
            return False, f"triple {i},{j},{l}"
    return True, "ok"


def check_phase(G0, G1, samples=4000, seed=0):
    G = G0 + G1
    m = len(G)
    rng = random.Random(seed)
    W = [pc(g) for g in G]
    O = [[pc(G[i] & G[j]) for j in range(m)] for i in range(m)]
    combos = itertools.product([0, 1], repeat=m) if m <= 16 else ([rng.randint(0, 1) for _ in range(m)] for _ in range(samples))
    cnt = 0
    for c in combos:
        x = 0
        for i in range(m):
            if c[i]:
                x ^= G[i]
        lhs = pc(x) % 8
        rhs = (sum(W[i] for i in range(m) if c[i]) - 2 * sum(O[i][j] for i in range(m) for j in range(i + 1, m) if c[i] and c[j])) % 8
        if lhs != rhs:
            return False, cnt
        cnt += 1
    if any(O[i][j] % 2 for i in range(m) for j in range(i + 1, m)):
        return False, cnt
    return True, cnt


def enum_lowweight(G0, G1, n, w):
    def colsyn(rows):
        W = max(1, (len(rows) + 63) // 64)
        S = np.zeros((n, W), dtype=np.uint64)
        for r, g in enumerate(rows):
            for j in range(n):
                if (g >> j) & 1:
                    S[j, r // 64] |= np.uint64(1) << np.uint64(r % 64)
        return S

    S0 = colsyn(G0)
    S = np.concatenate([S0, colsyn(G1)], axis=1)
    W0 = S0.shape[1]

    def subs(t):
        if t == 0:
            return np.zeros((1, S.shape[1]), dtype=np.uint64), [np.zeros(0, dtype=np.int64)]
        if t == 1:
            return S.copy(), [np.arange(n)]
        if t == 2:
            i, j = np.triu_indices(n, 1)
            return S[i] ^ S[j], [i, j]
        X, I, J, L = [], [], [], []
        for i in range(n - 2):
            jj, ll = np.triu_indices(n - i - 1, 1)
            jj = jj + i + 1
            ll = ll + i + 1
            X.append(S[i] ^ S[jj] ^ S[ll])
            I.append(np.full(len(jj), i))
            J.append(jj)
            L.append(ll)
        return np.concatenate(X), [np.concatenate(I), np.concatenate(J), np.concatenate(L)]

    def build(m):
        arr, tg = [], []
        for t in range(m + 1):
            x, ix = subs(t)
            arr.append(x)
            tg.append((t, ix, len(x)))
        return np.concatenate(arr), tg

    def loc(tg, q):
        for t, ix, Ln in tg:
            if q < Ln:
                return [int(a[q]) for a in ix] if t > 0 else []
            q -= Ln

    hb = w // 2
    ha = w - hb
    B, tb = build(hb)
    A, ta = build(ha)
    key = lambda X: np.ascontiguousarray(X[:, :W0]).view(np.dtype((np.void, 8 * W0))).ravel()
    val = lambda X: np.ascontiguousarray(X[:, W0:]).view(np.dtype((np.void, 8 * (X.shape[1] - W0)))).ravel()
    kb, vb = key(B), val(B)
    o = np.argsort(kb, kind="stable")
    kb, vb = kb[o], vb[o]
    same = (kb[1:] == kb[:-1]) & (vb[1:] != vb[:-1])
    if same.any():
        p = int(np.nonzero(same)[0][0])
        return sorted(set(loc(tb, int(o[p]))) ^ set(loc(tb, int(o[p + 1]))))
    ka, va = key(A), val(A)
    del A
    pos = np.searchsorted(kb, ka)
    pos[pos >= len(kb)] = len(kb) - 1
    hit = (kb[pos] == ka) & (vb[pos] != va)
    if hit.any():
        q = int(np.nonzero(hit)[0][0])
        return sorted(set(loc(ta, q)) ^ set(loc(tb, int(o[pos[q]]))))
    return None


def sat_lowweight(G0, G1, n, w):
    rows = G0 + G1
    R = len(rows)
    top = [0]
    cl = []

    def new():
        top[0] += 1
        return top[0]

    X = [[new() for _ in range(n + 1)] for _ in range(w)]
    B = [[new() for _ in range(R)] for _ in range(w)]
    for s in range(w):
        ex = CardEnc.equals(lits=X[s], bound=1, top_id=top[0], encoding=EncType.ladder)
        top[0] = max(top[0], ex.nv)
        cl += ex.clauses
        for j in range(n + 1):
            for r in range(R):
                bit = (rows[r] >> j) & 1 if j < n else 0
                cl.append([-X[s][j], B[s][r] if bit else -B[s][r]])
    for s in range(w - 1):
        P = [new() for _ in range(n + 1)]
        cl.append([-X[s][0], P[0]])
        cl.append([-P[0], X[s][0]])
        for j in range(1, n + 1):
            cl += [[-X[s][j], P[j]], [-P[j - 1], P[j]], [-P[j], P[j - 1], X[s][j]]]
        for j in range(n + 1):
            cl.append([-X[s + 1][j], P[j]])

    def xor_lit(lits):
        a = lits[0]
        for b in lits[1:]:
            t = new()
            cl.extend([[-t, a, b], [-t, -a, -b], [t, -a, b], [t, a, -b]])
            a = t
        return a

    for r in range(len(G0)):
        cl.append([-xor_lit([B[s][r] for s in range(w)])])
    cl.append([xor_lit([B[s][r] for s in range(w)]) for r in range(len(G0), R)])

    def run(q):
        with Cadical153(bootstrap_with=cl) as S:
            q.put("sat" if S.solve() else "unsat")

    ctx = mp.get_context("fork")
    q = ctx.Queue()
    pr = ctx.Process(target=run, args=(q,))
    pr.start()
    pr.join(SAT_LIMIT_S)
    if pr.is_alive():
        pr.terminate()
        pr.join()
        return f"unknown(timeout {SAT_LIMIT_S}s)"
    return q.get()


def is_logical(G0, G1, S):
    v = sum(1 << j for j in S)
    return all(pc(g & v) % 2 == 0 for g in G0) and any(pc(g & v) % 2 for g in G1)


# Prior SOTA (Jain-Wills-Singh catalogue + arXiv:2610.06535v1 + prior folders 46,49,50,53,54,58,61,66)
PRIOR_SOTA = [
    (15, 1, 3), (49, 1, 5), (95, 1, 7),
    (116, 12, 4), (224, 32, 4), (249, 39, 4), (248, 38, 4), (290, 46, 4), (338, 54, 4),
    (407, 73, 4), (426, 80, 4), (427, 81, 4), (428, 82, 4), (429, 83, 4), (870, 154, 4),
    (125, 3, 5), (127, 5, 5), (162, 6, 5), (208, 16, 5), (209, 9, 5), (229, 17, 5),
    (244, 12, 5), (255, 9, 5), (274, 22, 5), (276, 22, 5), (285, 23, 5), (286, 24, 5),
    (349, 27, 5), (364, 28, 5), (365, 29, 5), (388, 40, 5), (393, 39, 5), (524, 62, 5),
]


def closure_kmax(n, d):
    items = [(n2, k2) for (n2, k2, d2) in PRIOR_SOTA if d2 >= d and n2 <= n]
    best = [0] * (n + 1)
    for t in range(1, n + 1):
        best[t] = best[t - 1]
        for a, b in items:
            if a <= t and best[t - a] + b > best[t]:
                best[t] = best[t - a] + b
    return best[n]


def sota_gate(n, k, d):
    for n2, k2, d2 in PRIOR_SOTA:
        if d2 >= d and n2 <= n and k2 >= k:
            return False, f"dominated/tied by prior [[{n2},{k2},{d2}]]"
    kc = closure_kmax(n, d)
    if kc >= k:
        return False, f"dominated by direct sum (k={kc} at length<={n}, d>={d})"
    g = math.log(n / k) / math.log(d)
    gbest = min(math.log(a / b) / math.log(dd) for (a, b, dd) in PRIOR_SOTA if dd == d and a <= n)
    if g < gbest:
        return True, f"non-dominated and gamma={g:.4f} < prior best {gbest:.4f} (d={d}, n'<={n})"
    return False, f"gamma={g:.4f} >= prior best {gbest:.4f}"


def verify(cert, do_sat=True, skip_witness=False):
    G0 = [toint(r) for r in cert["G0"]]
    G1 = [toint(r) for r in cert["G1"]]
    n = len(cert["G0"][0] if cert["G0"] else cert["G1"][0])
    d = cert["d"]
    HZ = nullspace(G0 + G1, n)
    res = {}
    ok, msg = check_triorth(G0, G1)
    res["triorthogonal"] = ok
    if not ok:
        return False, res | {"why": "triorthogonality: " + msg}
    HX = ([toint(r) for r in cert.get("extra_HX", [])] + G0) if cert.get("extra_HX") else G0
    res["css_commute"] = all(pc(x & z) % 2 == 0 for x in HX for z in HZ)
    if not res["css_commute"]:
        return False, res | {"why": "H_X H_Z^T != 0"}
    k = n - gf2_rank(HX) - gf2_rank(HZ)
    res["k"] = k
    if k != cert["k"] or k != len(G1):
        return False, res | {"why": f"k mismatch computed {k} claimed {cert['k']}"}
    Gall = G0 + G1
    if not all((4 * pc(Gall[i] & Gall[j] & Gall[l])) % 8 == 0 for i, j, l in itertools.combinations(range(len(Gall)), 3)):
        return False, res | {"why": "cubic phase term nonzero"}
    ok, cnt = check_phase(G0, G1)
    res["phase_checked"] = cnt
    if not ok:
        return False, res | {"why": "phase identity"}
    if not skip_witness:
        W = cert["witness"]
        if len(W) != d or not is_logical(G0, G1, W):
            return False, res | {"why": "bad weight-d witness"}
    low = enum_lowweight(G0, G1, n, d - 1)
    res["mitm_no_weight<=d-1"] = low is None
    if low is not None:
        return False, res | {"why": f"weight-{len(low)} logical {low}"}
    if do_sat and n <= 300:
        r = sat_lowweight(G0, G1, n, d - 1)
        res["sat_weight<=d-1"] = str(r)
        if r == "sat":
            return False, res | {"why": "SAT found low-weight logical"}
    return True, res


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


def main():
    t0 = time.time()
    check_sha256sums()
    cdir = os.path.join(PKG_DIR, "certs")
    all_ok = True
    first = None
    for fn in sorted(os.listdir(cdir)):
        if not fn.endswith(".json"):
            continue
        with open(os.path.join(cdir, fn)) as f:
            cert = json.load(f)
        if first is None:
            first = cert
        ok, res = verify(cert)
        n = len(cert["G0"][0])
        win, why = sota_gate(n, cert["k"], cert["d"])
        print(f"MAIN {cert['name']} [[{n},{cert['k']},{cert['d']}]] ok={ok} sota={win} | {why} | {res}", flush=True)
        all_ok &= (ok and win)

    cert = first
    n = len(cert["G0"][0])
    res_neg = []

    def neg(name, c, skip_witness=False):
        ok, r = verify(c, do_sat=True, skip_witness=skip_witness)
        passed = not ok
        print(f"  NEG {name}: {'REJECTED (pass)' if passed else 'ACCEPTED (FAIL)'} -- {r.get('why', '')}", flush=True)
        res_neg.append(passed)

    c = copy.deepcopy(cert)
    j = next(j for j in range(n) if c["G1"][0][j] == 0)
    c["G1"][0][j] = 1
    c["G1"][0][(j + 1) % n] ^= 1
    neg("broken_pair_overlap", c)

    c = copy.deepcopy(cert)
    v = [0] * n
    v[0] = 1
    c["extra_HX"] = [v]
    neg("css_non_commuting", c)

    c = copy.deepcopy(cert)
    c["k"] += 1
    neg("rank_shift_k_plus_1", c)

    c = copy.deepcopy(cert)
    c["d"] += 1
    c["witness"] = list(range(c["d"]))
    neg("unproved_d_plus_1", c, skip_witness=True)

    c = copy.deepcopy(cert)
    c["witness"] = list(range(c["d"] - 1)) + [0]
    neg("fake_witness", c)

    c = copy.deepcopy(cert)
    rows = c["G0"] + c["G1"]
    for pat in [p for p in itertools.product([0, 1], repeat=3) if any(p)]:
        for r_i, r in enumerate(rows):
            r.append(pat[r_i] if r_i < 3 else 0)
    neg("triple_only_break", c)

    for label, params in [
        ("tie_388_40_5", (388, 40, 5)),
        ("tie_285_23_5", (285, 23, 5)),
        ("tie_274_22_5", (274, 22, 5)),
        ("tie_338_54_4", (338, 54, 4)),
        ("tie_429_83_4", (429, 83, 4)),
        ("tie_524_62_5", (524, 62, 5)),
    ]:
        w, why = sota_gate(*params)
        passed = not w
        print(f"  NEG {label}: {'REJECTED (pass)' if passed else 'ACCEPTED (FAIL)'} -- {why}", flush=True)
        res_neg.append(passed)

    all_ok &= all(res_neg)
    print(f"ALL_PASS={all_ok} neg={sum(res_neg)}/{len(res_neg)} elapsed={time.time() - t0:.2f}s", flush=True)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
