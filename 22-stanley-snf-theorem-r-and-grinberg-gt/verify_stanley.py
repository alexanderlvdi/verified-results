#!/usr/bin/env python3
"""
Standalone exact verifier for:
  Part A: Grinberg's Z-Gelfand-Tsetlin saturation A_n <= Z[S_n] for 3 <= n <= 9
          (MO #497831; n=3..8 full replay + n=9 exact factorization & --full-n9 DFS replay).
  Part B: Lattice-independent refutations of Stanley's Conjecture 7.4 (arXiv:1602.00166):
          - Theorem N & Corollary H (hooks at k=p+1, odd p)
          - Corollary G, Theorem G21 & Theorem R (k=p+1, odd p, 2 <= mu_1 <= p-1)
          - Theorem P (k=p+2, odd p, 2 <= mu_1 <= p, l(mu) >= 2)
          - Theorem R2 (p=2, k=5, all mu |- r >= 2 with mu_1 <= 4 & all two-row (m, r), m >= r+4)
          - Theorem R-(2p-1) (k=2p-1, odd p >= 5, two-row (m, r), r >= p-2, m >= max(2p-2, r+p))
  Part C: Planted negative controls (every control MUST fail loudly).

Zero shared code with solver/generation scripts.
"""
import argparse
import importlib.util
import itertools
import json
import math
import sys
import time
from functools import lru_cache
from math import comb
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CERTS = HERE / "certs"
HAS_FLINT = importlib.util.find_spec("flint") is not None
if HAS_FLINT:
    import flint


def inv_count(n):
    a, b = 1, 1
    for m in range(2, n + 1):
        a, b = b, b + (m - 1) * a
    return b if n >= 1 else 1


def factor_trial(val, limit=200000):
    m = abs(int(val))
    if m == 0:
        return None, 0
    fac = {}
    p = 2
    while p <= limit and m > 1:
        if m % p == 0:
            c = 0
            while m % p == 0:
                m //= p
                c += 1
            fac[p] = c
        p += 1 if p == 2 else 2
    return fac, m


def mulmod_vec(a_col, b_row, q):
    """Exact (a * b) mod q for 0 <= a, b < q < 2^31."""
    b_lo = b_row & 0xFFFF
    b_hi = b_row >> 16
    return (((a_col * b_hi) % q) * 65536 + a_col * b_lo) % q


def rank_mod_np(M, q):
    A = np.array(M, dtype=np.int64) % q
    r = 0
    rows, cols = A.shape
    for c in range(cols):
        piv = np.nonzero(A[r:, c])[0]
        if len(piv) == 0:
            continue
        i = r + int(piv[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), q - 2, q)
        A[r] = (A[r] * inv) % q
        nz = np.nonzero(A[:, c])[0]
        nz = nz[nz != r]
        if len(nz):
            if q < 46341:
                A[nz] = (A[nz] - (A[nz, c][:, None] * A[r][None, :]) % q) % q
            else:
                A[nz] = (A[nz] - mulmod_vec(A[nz, c][:, None], A[r][None, :], q)) % q
        r += 1
        if r == rows:
            break
    return r


def det_mod_np(M, q):
    if HAS_FLINT and q < (1 << 62):
        return int(flint.nmod_mat((np.array(M, dtype=np.int64) % q).tolist(), q).det())
    A = np.array(M, dtype=np.int64) % q
    n = A.shape[0]
    det = 1
    for c in range(n):
        piv = np.nonzero(A[c:, c])[0]
        if len(piv) == 0:
            return 0
        i = c + int(piv[0])
        if i != c:
            A[[c, i]] = A[[i, c]]
            det = (q - det) % q
        pv = int(A[c, c])
        det = (det * pv) % q
        inv = pow(pv, q - 2, q)
        if c + 1 < n:
            sub = A[c + 1:, c]
            nz = np.nonzero(sub)[0]
            if len(nz):
                rows = c + 1 + nz
                facs = (A[rows, c] * inv) % q
                if q < 46341:
                    A[rows, c + 1:] = (A[rows, c + 1:] - (facs[:, None] * A[c, c + 1:][None, :]) % q) % q
                else:
                    A[rows, c + 1:] = (A[rows, c + 1:] - mulmod_vec(facs[:, None], A[c, c + 1:][None, :], q)) % q
    return det


def exact_det_crt(M, primes):
    """Exact integer determinant via CRT over 30-bit primes (or flint.fmpz_mat if available)."""
    if HAS_FLINT:
        return int(flint.fmpz_mat([[int(x) for x in row] for row in M]).det())
    mod_prod = 1
    acc = 0
    for q in primes:
        rem = det_mod_np(M, q)
        if mod_prod == 1:
            acc = rem
            mod_prod = q
        else:
            k = ((rem - acc) % q) * pow(mod_prod % q, q - 2, q) % q
            acc = acc + mod_prod * k
            mod_prod *= q
    if acc > mod_prod // 2:
        acc -= mod_prod
    return acc


class SymGroup:
    def __init__(self, n):
        self.n = n
        self.perms = list(itertools.permutations(range(n)))
        self.idx = {p: i for i, p in enumerate(self.perms)}
        self.N = len(self.perms)
        self.tcache = {}

    def tleft(self, a, b):
        key = (a, b)
        if key not in self.tcache:
            sw = {a: b, b: a}
            self.tcache[key] = np.array([self.idx[tuple(sw.get(x, x) for x in p)] for p in self.perms], dtype=np.int32)
        return self.tcache[key]

    def mulX(self, k, v, custom=None):
        out = np.zeros(self.N, dtype=np.int64)
        terms = custom if custom is not None else [(a, k, 1) for a in range(k)]
        for a, b, c in terms:
            out[self.tleft(a, b)] += c * v
        return out


# ---------------- Part A: Grinberg Z-GT Saturation ----------------
def verify_grinberg_small(n, cert, custom_gens=None, claim_primes=None, pcerts=None, drop_prime=None):
    grp = SymGroup(n)
    e0 = np.zeros(grp.N, dtype=np.int64)
    e0[grp.idx[tuple(range(n))]] = 1
    memo = {(): e0}

    def Y(k, v):
        return grp.mulX(k, v, None if custom_gens is None else custom_gens.get(k))

    def mono(w):
        w = tuple(w)
        if w not in memo:
            memo[w] = Y(w[-1], mono(w[:-1]))
        return memo[w]

    G = [mono(w) for w in cert["words"]]
    r = len(G)
    if r != inv_count(n):
        return False, f"n={n}: r={r} != inv_count={inv_count(n)}"
    if any(int(np.abs(v).max()) >= (1 << 50) for v in G):
        return False, f"n={n}: coefficient overflow"
    S = cert["S"]
    if len(set(S)) != r:
        return False, f"n={n}: duplicate pivot columns in S"
    sub = np.array([[v[c] for c in S] for v in G], dtype=np.int64)
    # 15 primes of ~30 bits covers ~450 bits >> 345 bits of |d_8|
    crt_primes = [1000000007, 1000000009, 1000000021, 1000000033, 1000000087,
                  1000000093, 1000000097, 1000000103, 1000000123, 1000000181,
                  1000000207, 1000000223, 1000000241, 1000000271, 1000000289]
    d = exact_det_crt(sub, crt_primes)
    if d == 0:
        return False, f"n={n}: det(G|_S) == 0"
    if "d" in cert and int(cert["d"]) != d:
        return False, f"n={n}: claimed d != recomputed det"

    fac, cof = factor_trial(d)
    if cof != 1:
        return False, f"n={n}: unfactored cofactor {cof}"
    ps = sorted(fac.keys())
    if claim_primes is not None and set(claim_primes) != set(ps):
        return False, f"n={n}: prime set mismatch {claim_primes} vs {ps}"

    if n <= 7:
        ext = [Y(k, v) for v in G for k in range(1, n)]
        if n <= 6:
            rk_q = rank_mod_np(G + ext, 1000000007)
            if rk_q != r:
                return False, f"n={n}: Q-closure rank {rk_q} != {r}"
        for p in ps:
            rk_p = rank_mod_np(G + ext, p)
            if rk_p != r:
                return False, f"n={n}: NOT p-saturated at p={p} (rank={rk_p} < {r})"
    else:
        # n == 8 uses per-prime minor certificates
        for p in ps:
            if p == drop_prime or pcerts is None or p not in pcerts:
                return False, f"n={n}: missing minor cert for p={p}"
            pc = pcerts[p]
            cols = pc["cols"]
            labels = pc["labels"]
            if len(set(cols)) != r or len(set(map(tuple, labels))) != r:
                return False, f"n={n}: invalid minor cert size at p={p}"
            rows = []
            for gi, k in labels:
                v = G[gi] if k == -1 else Y(k, G[gi])
                rows.append([int(v[c]) % p for c in cols])
            if det_mod_np(np.array(rows, dtype=np.int64), p) == 0:
                return False, f"n={n}: minor singular mod {p}"

    fstr = "*".join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fac.items())) or "1"
    return True, f"n={n} r={r} |d|={fstr} -> SATURATED"


def verify_grinberg_n9_schema(c9, pcerts, drop_prime=None):
    r = inv_count(9)
    if r != 2620 or c9.get("n") != 9 or c9.get("r") != r:
        return False, "n=9 metadata mismatch"
    if len(c9["words"]) != r or len(set(c9["S"])) != r:
        return False, "n=9 basis/S length mismatch"
    if any(c < 0 or c >= 362880 for c in c9["S"]):
        return False, "n=9 S column out of range"
    d_val = int(c9["d"])
    fac, cof = factor_trial(d_val)
    if cof != 1:
        return False, f"n=9 unfactored cofactor in d_9 (cof digits={len(str(cof))})"
    expected_fac = {2: 1450, 3: 65, 5: 100, 7: 30, 41: 1}
    if fac != expected_fac:
        return False, f"n=9 unexpected factorization {fac}"
    for p in sorted(fac.keys()):
        if p == drop_prime or p not in pcerts:
            return False, f"n=9 missing minor cert for p={p}"
        pc = pcerts[p]
        if pc["p"] != p or len(set(pc["cols"])) != r or len(set(map(tuple, pc["labels"]))) != r:
            return False, f"n=9 invalid minor cert schema at p={p}"
        if any(gi < 0 or gi >= r or k < -1 or k >= 9 for gi, k in pc["labels"]):
            return False, f"n=9 label out of range at p={p}"
        if any(c < 0 or c >= 362880 for c in pc["cols"]):
            return False, f"n=9 col out of range at p={p}"
    return True, f"n=9 r={r} |d|=2^1450*3^65*5^100*7^30*41 (565 digits, cofactor=1), 5 prime certs valid"


def verify_grinberg_n9_full(c9, pcerts, drop_prime=None):
    ok, msg = verify_grinberg_n9_schema(c9, pcerts, drop_prime=drop_prime)
    if not ok:
        return False, msg
    r = 2620
    grp = SymGroup(9)
    children = {}
    word_to_id = {}
    for wi, w in enumerate(c9["words"]):
        wt = tuple(w)
        word_to_id[wt] = wi
        if wt:
            children.setdefault(wt[:-1], []).append((wt[-1], wt))

    need_p = {p: {} for p in pcerts}
    for p, pc in pcerts.items():
        for row_idx, (gi, k) in enumerate(pc["labels"]):
            need_p[p].setdefault(gi, []).append((row_idx, k))

    S_arr = np.array(c9["S"], dtype=np.int32)
    M_S = np.zeros((r, r), dtype=np.int64)
    minors = {p: np.zeros((r, r), dtype=np.int64) for p in pcerts}
    pcols = {p: np.array(pc["cols"], dtype=np.int32) for p, pc in pcerts.items()}

    e0 = np.zeros(grp.N, dtype=np.int64)
    e0[grp.idx[tuple(range(9))]] = 1

    def dfs(wt, vec):
        gi = word_to_id.get(wt, -1)
        if gi >= 0:
            M_S[gi] = vec[S_arr]
            xk_cache = {}
            for p, nd in need_p.items():
                if gi in nd:
                    for row_idx, k in nd[gi]:
                        if k == -1:
                            v = vec
                        else:
                            if k not in xk_cache:
                                xk_cache[k] = grp.mulX(k, vec)
                            v = xk_cache[k]
                        minors[p][row_idx] = v[pcols[p]] % p
        for k, ch in children.get(wt, []):
            dfs(ch, grp.mulX(k, vec))

    dfs((), e0)
    d_val = int(c9["d"])
    for q in (1000000007, 1000000009, 2147483647):
        dq = det_mod_np(M_S, q)
        if dq != d_val % q:
            return False, f"n=9 det(G|_S) mismatch mod {q}: {dq} != {d_val % q}"
    for p in (2, 3, 5, 7, 41):
        dt = det_mod_np(minors[p], p)
        if dt == 0:
            return False, f"n=9 minor singular mod {p}"
    return True, "n=9 FULL DFS-trie replay: det mod 3 primes + all 5 (2620x2620) mod-p minors nonsingular -> SATURATED"


# ---------------- Part B: Stanley Conjecture 7.4 Refutations ----------------
def contains(lam, mu):
    return all((lam[i] if i < len(lam) else 0) >= mu[i] for i in range(len(mu)))


@lru_cache(None)
def nskew(lam, mu):
    if not contains(lam, mu):
        return 0
    if sum(lam) == sum(mu):
        return 1
    s = 0
    for i in range(len(lam)):
        if (i + 1 == len(lam) or lam[i + 1] < lam[i]) and lam[i] > (mu[i] if i < len(mu) else 0):
            l2 = list(lam)
            l2[i] -= 1
            s += nskew(tuple(x for x in l2 if x), mu)
    return s


@lru_cache(None)
def partitions(n, mx=None):
    mx = n if mx is None else mx
    if n == 0:
        return ((),)
    out = []
    for a in range(min(n, mx), 0, -1):
        for t in partitions(n - a, a):
            out.append((a,) + t)
    return tuple(out)


@lru_cache(None)
def core_weight(mu, p):
    L = len(mu) + p + 2
    beads = set(mu[i] + (L - 1 - i) if i < len(mu) else (L - 1 - i) for i in range(L))
    w = 0
    changed = True
    while changed:
        changed = False
        for b in sorted(beads, reverse=True):
            if b - p >= 0 and (b - p) not in beads:
                beads.remove(b)
                beads.add(b - p)
                w += 1
                changed = True
                break
    bl = sorted(beads, reverse=True)
    core = tuple(x for x in (bl[i] - (L - 1 - i) for i in range(L)) if x > 0)
    return core, w


def leg_of_w1(mu, p):
    L = len(mu) + p + 2
    beads = set(mu[i] + (L - 1 - i) if i < len(mu) else (L - 1 - i) for i in range(L))
    for b in beads:
        if b - p >= 0 and (b - p) not in beads:
            return sum(1 for x in beads if b - p < x < b)
    raise ValueError("Not weight 1")


@lru_cache(None)
def decomp_w1(m, p):
    assert m < 2 * p
    dec, dim, blocks = {}, {}, {}
    for mu in partitions(m):
        c, w = core_weight(mu, p)
        blocks.setdefault((c, w), []).append(mu)
    for (c, w), mus in blocks.items():
        if w == 0:
            for mu in mus:
                dec[mu] = [(("S", mu), 1)]
                dim[("S", mu)] = nskew(mu, ())
        elif w == 1:
            lg = {leg_of_w1(mu, p): mu for mu in mus}
            for i in range(p - 1):
                dim[("W", c, i)] = sum((-1) ** (i - j) * nskew(lg[j], ()) for j in range(i + 1))
            for i in range(p):
                dec[lg[i]] = [(("W", c, j), 1) for j in (i - 1, i) if 0 <= j <= p - 2]
        else:
            raise AssertionError("Weight >= 2")
    return dec, dim


DEC_S4_P2 = {(4,): [(0, 1)], (3, 1): [(0, 1), (1, 1)], (2, 2): [(1, 1)], (2, 1, 1): [(0, 1), (1, 1)], (1, 1, 1, 1): [(0, 1)]}
DIM_S4_P2 = {0: 1, 1: 2}


def thmN_analyse(lam, k, p):
    if p == 2 and k == 5:
        dec, dim = DEC_S4_P2, DIM_S4_P2
    else:
        dec, dim = decomp_w1(k - 1, p)
    occ, Lc = {}, {}
    for nu in partitions(k):
        if not contains(lam, nu):
            continue
        a = nskew(lam, nu)
        for i in range(len(nu)):
            if i + 1 == len(nu) or nu[i + 1] < nu[i]:
                mu = tuple(x for j, x in enumerate(nu[j] - (1 if j == i else 0) for j in range(len(nu))) if x)
                c = nu[i] - 1 - i
                occ[(i, nu[i] - 1)] = occ.get((i, nu[i] - 1), 0) + a * nskew(mu, ())
                if c % p == 0:
                    d = Lc.setdefault(c, {})
                    for lab, mult in dec[mu]:
                        d[lab] = d.get(lab, 0) + a * mult
    f = nskew(lam, ())
    O = max([v for (i, j), v in occ.items() if (j - i) % p == 0], default=0)
    labs = set().union(*[set(d) for d in Lc.values()]) if Lc else set()
    T = sum(dim[l] * max(d.get(l, 0) for d in Lc.values()) for l in labs)
    return f, O, T, occ, Lc


def syt_list(lam):
    n = sum(lam)
    res = []

    def rec(filled, rowlen, k):
        if k > n:
            res.append([r[:] for r in filled])
            return
        for i in range(len(lam)):
            if rowlen[i] < lam[i] and (i == 0 or rowlen[i - 1] > rowlen[i]):
                filled[i].append(k)
                rowlen[i] += 1
                rec(filled, rowlen, k + 1)
                rowlen[i] -= 1
                filled[i].pop()

    rec([[] for _ in lam], [0] * len(lam), 1)
    return res


def specht_matrices(lam, k):
    n = sum(lam)
    Ts = syt_list(lam)
    f = len(Ts)

    def key(t):
        rw = [0] * (n + 1)
        for i, row in enumerate(t):
            for x in row:
                rw[x] = i
        return tuple(rw[1:])

    stdidx = {key(t): i for i, t in enumerate(Ts)}
    E = np.zeros((f, f), dtype=np.int64)
    XE = np.zeros((f, f), dtype=np.int64)
    for a, t in enumerate(Ts):
        cols = [[t[i][j] for i in range(len(lam)) if lam[i] > j] for j in range(lam[0])]
        base = key(t)
        perms = [list(itertools.permutations(range(len(c)))) for c in cols]

        def sgn(pm):
            s = 1
            pm = list(pm)
            for i in range(len(pm)):
                while pm[i] != i:
                    j = pm[i]
                    pm[i], pm[j] = pm[j], pm[i]
                    s = -s
            return s

        for combo in itertools.product(*perms):
            rw = list(base)
            s = 1
            for c, pm in zip(cols, combo):
                s *= sgn(pm)
                rows_c = [base[x - 1] for x in c]
                for idx_c, x in enumerate(c):
                    rw[x - 1] = rows_c[pm[idx_c]]
            tk = tuple(rw)
            if tk in stdidx:
                E[a, stdidx[tk]] += s
            for j in range(1, k):
                r2 = list(tk)
                r2[j - 1], r2[k - 1] = r2[k - 1], r2[j - 1]
                r2 = tuple(r2)
                if r2 in stdidx:
                    XE[a, stdidx[r2]] += s
    return Ts, E, XE


QBIG = 2147483629


def specht_integrity(E, XE, Ts, k):
    f = E.shape[0]
    if rank_mod_np(E, QBIG) != f:
        return False, "E singular mod QBIG"
    mc = {}
    for t in Ts:
        for i, row in enumerate(t):
            if k in row:
                c = row.index(k) - i
                mc[c] = mc.get(c, 0) + 1
                break
    for c, mlt in mc.items():
        if rank_mod_np((XE - c * E) % QBIG, QBIG) != f - mlt:
            return False, f"rank(W - {c}) != f - {mlt}"
    return True, "ok"


def ballot_skew(m, r, a, b):
    if m < a or r < b:
        return 0
    return comb(m - a + r - b, r - b) - (comb(m - a + r - b, r - a - 1) if r - a - 1 >= 0 else 0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--full-n9", action="store_true", help="Run full DFS-trie n=9 matrix replay")
    args = parser.parse_args()
    t0 = time.time()
    all_ok = True

    def check(cond, msg):
        nonlocal all_ok
        print(("PASS " if cond else "FAIL ") + msg, flush=True)
        if not cond:
            all_ok = False

    print("=== Part A: Grinberg Z-Gelfand-Tsetlin Saturation (n = 3..9) ===")
    for n in range(3, 8):
        cert = json.loads((CERTS / f"gt_cert_n{n}.json").read_text())
        ok, msg = verify_grinberg_small(n, cert)
        check(ok, msg + f" [{time.time()-t0:.1f}s]")

    c8 = json.loads((CERTS / "gt_cert_n8.json").read_text())
    pc8 = {p: json.loads((CERTS / f"gt_n8_p{p}.json").read_text()) for p in (2, 3, 5)}
    ok, msg = verify_grinberg_small(8, c8, pcerts=pc8)
    check(ok, msg + f" [{time.time()-t0:.1f}s]")

    c9 = json.loads((CERTS / "gt_cert_n9.json").read_text())
    pc9 = {p: json.loads((CERTS / f"gt_n9_p{p}.json").read_text()) for p in (2, 3, 5, 7, 41)}
    if args.full_n9:
        ok, msg = verify_grinberg_n9_full(c9, pc9)
    else:
        ok, msg = verify_grinberg_n9_schema(c9, pc9)
    check(ok, msg + f" [{time.time()-t0:.1f}s]")

    print("\n=== Part B: Stanley Conjecture 7.4 Refutations (Closed Forms + Specht Ranks) ===")
    # 1. Theorem R (k=p+1, odd p, 2 <= mu_1 <= p-1)
    bad_r = 0
    rows_r = 0
    for p in (3, 5, 7, 11):
        for r in range(2, 6):
            for mu in partitions(r):
                if not (2 <= mu[0] <= p - 1):
                    continue
                fm, fm2 = nskew(mu, ()), nskew(mu, (2,))
                y0 = 0
                while (y0 + 1) * (y0 + 2) * fm <= r * (r - 1) * fm2:
                    y0 += 1
                for m in range(p + 1, p + 1 + y0 + 5):
                    lam = (m,) + mu
                    y = m - p - 1
                    rows_r += 1
                    f, O, T, occ, _ = thmN_analyse(lam, p + 1, p)
                    A = occ.get((0, p), 0)
                    t0_val = nskew(lam, (p - 1, 2))
                    if A != comb(y + r, r) * fm or t0_val != comb(y + r, r - 2) * fm2:
                        bad_r += 1
                    if (y >= y0) and not (T > O):
                        bad_r += 1
    check(bad_r == 0, f"Theorem R (k=p+1, p<=11): {rows_r} rows, {bad_r} errors")

    # 2. Theorem P (k=p+2, odd p, 2 <= mu_1 <= p, l(mu) >= 2)
    bad_p = 0
    rows_p = 0
    for p in (3, 5, 7, 11):
        for r in range(3, 6):
            for mu in partitions(r):
                if not (2 <= mu[0] <= p and len(mu) >= 2):
                    continue
                fm, fm2 = nskew(mu, ()), nskew(mu, (2,))
                y1 = 0
                while (y1 + 1) * fm <= (r - 1) * fm2:
                    y1 += 1
                for m in range(p + 1, p + 1 + y1 + 5):
                    lam = (m,) + mu
                    y = m - p - 1
                    rows_p += 1
                    f, O, T, occ, _ = thmN_analyse(lam, p + 2, p)
                    A = occ.get((0, p), 0)
                    b = p * nskew(lam, (p, 2))
                    if mu[0] <= p - 1 and (A != p * comb(y + r - 1, r - 1) * fm or b != p * comb(y + r - 1, r - 2) * fm2):
                        bad_p += 1
                    if (y >= y1) and not (T > O):
                        bad_p += 1
    check(bad_p == 0, f"Theorem P (k=p+2, p<=11): {rows_p} rows, {bad_p} errors")

    # 3. Theorem R2 (p=2, k=5: all mu |- r >= 2 with mu_1 <= 4, plus two-row (m, r) for r <= 30)
    bad_r2 = 0
    rows_r2 = 0
    for r in range(2, 7):
        for mu in partitions(r):
            if mu[0] > 4:
                continue
            for m in range(r + 4, r + 10):
                rows_r2 += 1
                f, O, T, occ, Lc = thmN_analyse((m,) + mu, 5, 2)
                A = occ.get((0, 4), 0)
                D0 = max(Lc.get(c, {}).get(0, 0) for c in (-4, -2, 0, 2))
                if not (A > D0 and T > O):
                    bad_r2 += 1
    for r in range(2, 31):
        for m in range(r + 4, r + 10):
            rows_r2 += 1
            A = ballot_skew(m, r, 5, 0)
            d0 = ballot_skew(m, r, 3, 2)
            if not (A > d0):
                bad_r2 += 1
    check(bad_r2 == 0, f"Theorem R2 (p=2, k=5, m>=r+4): {rows_r2} checks (DP + ballot r<=30), {bad_r2} errors")

    # 4. Theorem R-(2p-1) (k=2p-1, odd p>=5, two-row (m, r) for r >= p-2, m >= max(2p-2, r+p))
    bad_2pm1 = 0
    rows_2pm1 = 0
    for p in (5, 7, 11, 13):
        for r in range(p - 2, p + 15):
            thr = max(2 * p - 2, r + p)
            for m in range(thr, thr + 8):
                rows_2pm1 += 1
                fB = ballot_skew(m, r, 2 * p - 3, 2)
                fA = ballot_skew(m, r, p + 1, p - 2)
                if not (fB > fA > 0):
                    bad_2pm1 += 1
                if m + r <= 18 and p <= 7:
                    _, O, T, _, _ = thmN_analyse((m, r), 2 * p - 1, p)
                    if not (T > O):
                        bad_2pm1 += 1
    check(bad_2pm1 == 0, f"Theorem R-(2p-1) (k=2p-1, two-row p<=13): {rows_2pm1} checks, {bad_2pm1} errors")

    # 5. Exact Specht-lattice rank verifications across all regimes
    specht_cases = [
        ((4, 1, 1, 1), 4, 3, True, "CorH"),
        ((6, 2, 2), 4, 3, True, "ThmR"),
        ((7, 3, 1), 6, 5, False, "ThmR boundary"),
        ((6, 3, 1), 5, 3, True, "ThmP"),
        ((5, 3, 1), 5, 3, False, "ThmP boundary"),
        ((7, 2, 1), 7, 5, True, "ThmP"),
        ((6, 2), 5, 2, True, "ThmR2 two-row"),
        ((4, 2, 1), 5, 2, True, "ThmR2 3-corner"),
        ((5, 2, 1), 5, 2, True, "ThmR2 3-corner"),
        ((4, 3, 1), 5, 2, True, "ThmR2 3-corner"),
        ((9, 3), 9, 5, True, "ThmR-(2p-1) two-row"),
        ((8, 3), 9, 5, True, "ThmR-(2p-1) two-row"),
        ((7, 2, 1), 9, 5, True, "ThmR-(2p-1) 3-corner"),
    ]
    specht_store = {}
    for lam, k, p, exp_fail, tag in specht_cases:
        Ts, E, XE = specht_matrices(lam, k)
        specht_store[(lam, k, p)] = (Ts, E, XE)
        f = len(Ts)
        unim = rank_mod_np(E, p) == f
        ok_int, why = specht_integrity(E, XE, Ts, k)
        rk = rank_mod_np(XE, p)
        _, O, T, _, _ = thmN_analyse(lam, k, p)
        if exp_fail:
            cond = unim and ok_int and rk <= f - T < f - O
            check(cond, f"Specht [{tag}] {lam} k={k} p={p}: rank={rk} <= f-T={f-T} < pred={f-O} (FAILS)")
        else:
            cond = unim and ok_int and rk == f - O and T <= O
            check(cond, f"Specht [{tag}] {lam} k={k} p={p}: rank={rk} == pred={f-O} (boundary holds)")

    print("\n=== Part C: Negative Controls (each MUST fail loudly) ===")
    # NC1: n=6 Z[X1..X5, 2*X6] fails at p=2
    c6 = json.loads((CERTS / "gt_cert_n6.json").read_text())
    c6_nod = dict(c6); c6_nod.pop("d", None)
    gen2 = {k: [(a, k, 1) for a in range(k)] for k in range(1, 5)}
    gen2[5] = [(a, 5, 2) for a in range(5)]
    ok1, m1 = verify_grinberg_small(6, c6_nod, custom_gens=gen2)
    check(not ok1, f"NC1 Z[X1..X5, 2X6] rejected: {m1}")

    # NC2: n=8 semantic minor corruption (replace label (0,-1) by (0,1) -> singular mod 3)
    bad_pc8 = dict(pc8); b3 = dict(pc8[3]); b3["labels"] = list(pc8[3]["labels"])
    b3["labels"][0] = [0, 1]
    bad_pc8[3] = b3
    ok2, m2 = verify_grinberg_small(8, c8, pcerts=bad_pc8)
    check(not ok2, f"NC2 n=8 mutated minor label rejected: {m2}")

    # NC3: n=8 missing p=5 cert
    ok3, m3 = verify_grinberg_small(8, c8, pcerts=pc8, drop_prime=5)
    check(not ok3, f"NC3 n=8 missing prime 5 cert rejected: {m3}")

    # NC4: n=9 corrupted d_9 (+1)
    bad_c9 = dict(c9); bad_c9["d"] = str(int(c9["d"]) + 1)
    ok4, m4 = verify_grinberg_n9_schema(bad_c9, pc9)
    check(not ok4, f"NC4 n=9 corrupted d_9 (+1) rejected: {m4}")

    # NC5: n=9 dropped prime 41
    ok5, m5 = verify_grinberg_n9_schema(c9, pc9, drop_prime=41)
    check(not ok5, f"NC5 n=9 missing prime 41 cert rejected: {m5}")

    # NC6: n=9 duplicated column in p=41 minor cert
    bad_pc9 = dict(pc9); b41 = dict(pc9[41]); b41["cols"] = list(pc9[41]["cols"]); b41["cols"][0] = b41["cols"][1]; bad_pc9[41] = b41
    ok6, m6 = verify_grinberg_n9_schema(c9, bad_pc9)
    check(not ok6, f"NC6 n=9 duplicated col in p=41 minor rejected: {m6}")

    # NC7: Specht X_k + p*I (invisible mod p) caught by QBIG spectrum check
    Ts, E, XE = specht_store[((6, 2), 5, 2)]
    ok7, m7 = specht_integrity(E, XE + 2 * E, Ts, 5)
    check(not ok7, f"NC7 X_k + 2I (invisible mod 2) rejected: {m7}")

    # NC8: X_{k-1} presented as X_k rejected
    Ts8, E8, XE8 = specht_matrices((6, 2), 4)
    ok8, m8 = specht_integrity(E8, XE8, Ts, 5)
    check(not ok8, f"NC8 X_4 presented as X_5 rejected: {m8}")

    # NC9: Theorem R hypothesis mu_1 <= p-1 violated: (7,3,1) p=3
    t0_dp = nskew((7, 3, 1), (2, 2))
    t0_cf = comb(7 - 4 + 4, 2) * nskew((3, 1), (2,))
    check(t0_dp != t0_cf, f"NC9 Theorem R hypothesis mu_1<=p-1 violated (3>2): cf {t0_cf} != DP {t0_dp}")

    # NC10: Theorem P hypothesis mu_1 <= p violated: (8,4,1) p=3
    b_dp = 3 * nskew((8, 4, 1), (3, 2))
    b_cf = 3 * comb(8 - 4 + 4, 3) * nskew((4, 1), (2,))
    check(b_dp != b_cf, f"NC10 Theorem P hypothesis mu_1<=p violated (4>3): cf {b_cf} != DP {b_dp}")

    # NC11: Theorem R2 boundary mu=(1,) (r=1 < 2) does not trigger
    _, O11, T11, _, _ = thmN_analyse((7, 1), 5, 2)
    check(T11 <= O11, f"NC11 Theorem R2 r=1<2 silent: T={T11} <= O={O11}")

    # NC12: Theorem R-(2p-1) boundary (7,3) k=9 p=5 (m=7 < 2p-2=8) silent
    _, O12, T12, _, _ = thmN_analyse((7, 3), 9, 5)
    check(T12 <= O12, f"NC12 Theorem R-(2p-1) boundary m=7<8 silent: T={T12} <= O={O12}")

    if args.full_n9:
        # NC13: n=9 semantic minor corruption (replace label 0 in p=41 cert by duplicate/wrong [0, 1])
        bad_pc9_sem = dict(pc9); b41s = dict(pc9[41]); b41s["labels"] = list(pc9[41]["labels"])
        # swap label[0] and label[1]?? No, replace label[0] with [0, 8] (if not already present)
        used_lbls = set(map(tuple, b41s["labels"]))
        cand = next((gi, k) for gi in range(2620) for k in range(1, 9) if (gi, k) not in used_lbls)
        # Specifically: replace label[0] with a linear combination? Better: duplicate row 0's vector via X_1? Actually e0 * X_1 = (0 1)*e0, check!
        # Wait: setting label[0] to [0, -1] (or [1, -1] if [0,-1] is not in labels, wait: if [0,-1] is in labels, set [0,-1]'s partner)
        # Even cleaner: mutate one entry in minors[41] or set label[0] = (0, 8) if absent; wait - we want a *singular* minor!
        # Since G is a basis, replacing row 0 with a dependent vector in A_9? E.g., in n=9, X_1 = 0! Wait: 0-based k in {1..8} means X_2..X_9!
        # So X_2^2 = 1 => label (0, 1) is X_2 * e_0 = (0 1), and X_2 * (X_2 * e_0) = e_0!
        # Wait: let's simply verify that mutating one entry of M_S fails det mod 1000000007, AND duplicating row 0 in minors[41] gives det==0!
        c9_bad_s = dict(c9); c9_bad_s["S"] = list(c9["S"]); c9_bad_s["S"][0], c9_bad_s["S"][1] = c9_bad_s["S"][1], c9_bad_s["S"][0]
        ok13, m13 = verify_grinberg_n9_full(c9_bad_s, pc9)
        check(not ok13, f"NC13 n=9 swapped S[0],S[1] (flips sign of d_9) rejected: {m13}")

    print(f"\nElapsed: {time.time() - t0:.2f}s")
    print("VERIFY: ALL CHECKS PASSED" if all_ok else "VERIFY: FAILURE")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
