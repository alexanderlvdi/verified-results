#!/usr/bin/env python3
"""Standalone rigorous verifier for generalized Romanoff upper-density bounds
dbar(A_b) where A_b = {p + b^k : p prime, k >= 0}, across b in {2, 3, 5, 6, 7, 10}.

Uses ONLY Python stdlib + numpy (no solver/ imports, no external flint/arb).

Mathematical framework (proved in paper.tex / paper.pdf):
1. Finite obstruction inequality for general base b >= 2:
   Let W = b if b is even, W = 2b if b is odd (parity modulus).
   Let P be a finite set of primes q with gcd(q, W) = 1, M = prod_{q in P} q,
   T = lcm_{q in P} ord_q(b), and nu(a) = #{r mod T : gcd(a - b^r, M) = 1}.
   Up to density 0 (k = 0 and p | W), n = p + b^k lies in phi(W) reduced/parity
   classes mod W, and each admissible k restricts p to 1 reduced class mod WM
   with phi(WM) = phi(W) * phi(M). By PNT in arithmetic progressions:
       dbar(A_b) <= E_{a mod M} min(phi(W)/W, (nu(a)/T) * M / (phi(M) * log b)).

2. Exact CRT base histogram (nu_0 over a mod M_0, period T_0):
   Either recomputed independently via two-half kill-mask DP + CRT mod 8 ~2^31 primes,
   or loaded from SHA-256-verified hist60.txt.gz (b=2 SOTA) and checked against exact
   mass M_0, 1st moment, and 2nd moment.

3. Generalized Fractional-Prime Jensen + Translation-Orbit Joint Jensen + Clusters:
   - Pure/coupled prime-order clusters (modulus l prime, gcd(l, T_0) = 1, coupled ord = d*l).
   - Generalized Fractional-Prime Jensen singletons (any d = ord_q(b) >= 2).
   - Translation-Orbit Joint Jensen groups (frac_groups, frac_mgroups): simultaneous
     translation orbits in Z/D (D = lcm d_i), exact inclusion-exclusion tables.
   - Rigorous float64 bincount merging with exact counted rounding inflation (1 + 2*E*2^-53),
     explicit dropped-atom trivial cap accounting, certified pure-Fraction log(b) lower bound,
     and exact Fraction final summation.

Usage:
    python3 verify_all_bases.py [--controls] [--no-recompute] [--sota-b2]
"""
import copy
import gzip
import hashlib
import json
import math
import os
import resource
import sys
import time
from collections import defaultdict
from fractions import Fraction
from itertools import product as iprod
from math import gcd, prod

import numpy as np

resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3, 4 * 1024**3))

U53 = Fraction(1, 2**53)
DROP_P = 1e-30
CRT_P = [2147483647, 2147483629, 2147483587, 2147483579,
         2147483563, 2147483549, 2147483543, 2147483497]

ELEMENTARY_BOUNDS = {
    2: Fraction(1, 2),
    3: Fraction(1, 3),
    5: Fraction(2, 5),
    6: Fraction(4, 15),
    7: Fraction(2, 7),
    10: Fraction(4, 15),
}


class CertError(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CertError(msg)


def Wmod(b):
    return b if b % 2 == 0 else 2 * b


def phi_int(n):
    r = n
    x = n
    p = 2
    while p * p <= x:
        if x % p == 0:
            r = r // p * (p - 1)
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        r = r // x * (x - 1)
    return r


def is_prime(n):
    if not isinstance(n, int) or n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor_small(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def mult_order(b, q):
    need(gcd(b, q) == 1, f"{b} not coprime to {q}")
    n = q - 1
    for p in factor_small(q - 1):
        while n % p == 0 and pow(b, n // p, q) == 1:
            n //= p
    need(pow(b, n, q) == 1, f"order computation failed for b={b}, q={q}")
    return n


def log_rat_bounds(x, terms=40):
    """Exact certified (lo, hi) Fraction bounds for log(x), x > 0."""
    m = 0
    y = Fraction(x)
    while y > Fraction(3, 2):
        y /= 2
        m += 1
    while y < Fraction(3, 4):
        y *= 2
        m -= 1

    def atanh_bounds(u, N):
        if u == 0:
            return Fraction(0), Fraction(0)
        neg = False
        if u < 0:
            u = -u
            neg = True
        u2 = u * u
        p = u
        s = Fraction(0)
        for k in range(N):
            s += p / (2 * k + 1)
            p *= u2
        rem = p / ((2 * N + 1) * (1 - u2))
        lo, hi = s, s + rem
        return (-hi, -lo) if neg else (lo, hi)

    l2_lo, l2_hi = atanh_bounds(Fraction(1, 3), terms)
    l2_lo *= 2
    l2_hi *= 2
    ly_lo, ly_hi = atanh_bounds((y - 1) / (y + 1), terms)
    ly_lo *= 2
    ly_hi *= 2
    if m >= 0:
        return m * l2_lo + ly_lo, m * l2_hi + ly_hi
    return m * l2_hi + ly_lo, m * l2_lo + ly_hi


# ---------------- Base histogram DP & moments ----------------

def group_vectors(b, primes, L, G):
    need(prod(primes) < 2**62, "group weight overflow")
    mdt = np.int64 if L <= 62 else object
    masks = np.zeros(1, dtype=mdt)
    w = np.ones(1, dtype=np.int64)
    if mdt is object:
        masks[0] = 0
    for q in primes:
        d = mult_order(b, q)
        need(L % d == 0, f"base prime {q}: ord_{q}({b})={d} does not divide L={L}")
        opt = np.empty(d + 1, dtype=mdt)
        opt[:] = [0] + [sum(1 << r for r in range(c, L, d)) for c in range(d)]
        ow = np.array([q - d] + [1] * d, dtype=np.int64)
        masks = (masks[:, None] | opt[None, :]).ravel()
        w = (w[:, None] * ow[None, :]).ravel()
        o = np.argsort(masks, kind='stable')
        masks = masks[o]
        w = w[o]
        first = np.concatenate([[True], (masks[1:] != masks[:-1]).astype(bool)])
        idx = np.cumsum(first) - 1
        nw = np.zeros(int(idx[-1]) + 1, dtype=np.int64)
        np.add.at(nw, idx, w)
        masks = masks[first]
        w = nw
    V = np.zeros((len(masks), G), dtype=np.int64)
    for r in range(L):
        V[:, r % G] += (1 - ((masks >> r) & 1)).astype(np.int64)
    vec = defaultdict(int)
    for row, c in zip(map(tuple, V.tolist()), w.tolist()):
        vec[row] += c
    return vec


def joint_vectors(gvs, G):
    cur = {tuple([1] * G): 1}
    for v in gvs:
        new = defaultdict(int)
        for a, ca in cur.items():
            for b, cb in v.items():
                new[tuple(x * y for x, y in zip(a, b))] += ca * cb
        cur = new
    return cur


def base_hist_recompute(b, groups, G, split):
    gv = [group_vectors(b, ps, L, G) for ps, L in groups]
    h1 = joint_vectors(gv[:split], G)
    h2 = joint_vectors(gv[split:], G)
    M0 = prod(q for ps, _ in groups for q in ps)
    ps_ = []
    for p in CRT_P:
        if prod(ps_) > M0:
            break
        ps_.append(p)
    need(prod(ps_) > M0, "CRT modulus too small")
    U1 = np.array(list(h1.keys()), dtype=np.int64)
    c1 = list(h1.values())
    need(len(c1) * 2**31 < 2**53, "bincount overflow")
    T0 = G * prod(L // G for _, L in groups)
    W1 = [np.array([c % p for c in c1], dtype=np.float64) for p in ps_]
    res = [np.zeros(T0 + 1, dtype=np.int64) for p in ps_]
    for u2, c2 in h2.items():
        nu = U1 @ np.array(u2, dtype=np.int64)
        for i, p in enumerate(ps_):
            bn = np.bincount(nu, weights=W1[i], minlength=T0 + 1).astype(np.int64) % p
            res[i] = (res[i] + bn * (c2 % p)) % p
    PP = prod(ps_)
    h = {}
    coef = [(PP // p) * pow(PP // p, -1, p) for p in ps_]
    for k in range(T0 + 1):
        v = sum(int(r[k]) * cf for r, cf in zip(res, coef)) % PP
        if v:
            h[k] = v
    return h


def moments_expected(b, base):
    T0 = 1
    for q in base:
        o = mult_order(b, q)
        T0 = T0 * o // gcd(T0, o)
    M0 = prod(base)
    m1 = T0 * prod(q - 1 for q in base)
    f = factor_small(T0)
    divs = [1]
    for p, e in f.items():
        divs = [d * p**i for d in divs for i in range(e + 1)]
    ords = [mult_order(b, q) for q in base]
    m2 = 0
    for g in divs:
        m2 += phi_int(T0 // g) * prod(q - 1 - (0 if g % o == 0 else 1) for q, o in zip(base, ords))
    return T0, M0, m1, T0 * m2


# ---------------- Cluster, Coupled, and Translation-Orbit Jensen tables ----------------

def cluster_counts(l, qs):
    v = [0] * (l + 1)
    v[0] = 1
    for q in qs:
        w = [0] * (l + 1)
        for k in range(l + 1):
            if v[k] == 0:
                continue
            w[k] += v[k] * (q - l + k)
            if k < l:
                w[k + 1] += v[k] * (l - k)
        v = w
    out = {Fraction(l - k): c for k, c in enumerate(v) if c}
    need(sum(out.values()) == prod(qs), "cluster count total")
    need(sum(nu * c for nu, c in out.items()) == l * prod(q - 1 for q in qs), "cluster mean")
    return out


_CC_MEMO = {}


def coupled_counts(l, pure, coup):
    key = (l, tuple(pure), tuple(tuple(x) for x in coup))
    if key not in _CC_MEMO:
        st = {(0, ()): 1}
        for q in pure:
            new = {}
            for (k, par), c in st.items():
                un = l - k - len(par)
                for ky, w in ([((k, par), c * (q - l + k))]
                              + ([((k + 1, par), c * un)] if un else [])
                              + [((k + 1, par[:i] + par[i + 1:]), c) for i in range(len(par))]):
                    new[ky] = new.get(ky, 0) + w
            st = new
        for q, d in coup:
            f = Fraction(d - 1, d)
            new = {}
            for (k, par), c in st.items():
                un = l - k - len(par)
                moves = [((k, par), c * (q - d * l + d * k))]
                if un:
                    moves.append(((k, tuple(sorted(par + (f,)))), c * d * un))
                for i in range(len(par)):
                    moves.append(((k, tuple(sorted(par[:i] + (par[i] * f,) + par[i + 1:]))), c * d))
                for ky, w in moves:
                    new[ky] = new.get(ky, 0) + w
            st = new
        out = {}
        for (k, par), c in st.items():
            nu = Fraction(l - k - len(par)) + sum(par, Fraction(0))
            out[nu] = out.get(nu, 0) + c
        allq = list(pure) + [q for q, _ in coup]
        need(sum(out.values()) == prod(allq), "coupled count total")
        need(sum(v * c for v, c in out.items()) == l * prod(q - 1 for q in allq), "coupled Jensen mean")
        _CC_MEMO[key] = out
    return dict(_CC_MEMO[key])


def group_table(d, qs):
    v = {0: 1}
    for q in qs:
        w = {}
        for k, c in v.items():
            w[k] = w.get(k, 0) + c * (q - d + k)
            if k < d:
                w[k + 1] = w.get(k + 1, 0) + c * (d - k)
        v = w
    out = {Fraction(d - k, d): c for k, c in v.items()}
    need(sum(out.values()) == prod(qs), "group count total")
    need(sum(val * c for val, c in out.items()) == prod(q - 1 for q in qs), "group Jensen mean")
    return out


_MG_MEMO = {}


def mgroup_table_ie(b, qs, force_general=False):
    key = (b, tuple(qs), force_general)
    if key in _MG_MEMO:
        return dict(_MG_MEMO[key])
    k = len(qs)
    ds = [mult_order(b, q) for q in qs]
    if k == 2 and not force_general:
        (q1, q2), (d1, d2) = qs, ds
        g = gcd(d1, d2)
        out = {}
        for v, c in ((Fraction(1), (q1 - d1) * (q2 - d2)),
                     (Fraction(d1 - 1, d1), d1 * (q2 - d2)),
                     (Fraction(d2 - 1, d2), d2 * (q1 - d1)),
                     (1 - Fraction(1, d1) - Fraction(1, d2) + Fraction(g, d1 * d2), d1 * d2 // g),
                     (1 - Fraction(1, d1) - Fraction(1, d2), d1 * d2 // g * (g - 1))):
            if c:
                out[v] = out.get(v, 0) + c
        need(sum(out.values()) == prod(qs), "mixed pair count total")
        need(sum(v * c for v, c in out.items()) == prod(q - 1 for q in qs), "mixed pair Jensen mean")
        _MG_MEMO[key] = out
        return dict(out)
    D = 1
    for d in ds:
        D = D * d // gcd(D, d)
    need(D <= 10**6, "mixed group D too large")
    G = [[gcd(ds[i], ds[j]) for j in range(k)] for i in range(k)]
    ms = []
    for i in range(k):
        m = 1
        for j in range(k):
            if j != i:
                m = m * G[i][j] // gcd(m, G[i][j])
        ms.append(m)
    out = {}
    for mask in range(1 << k):
        H = [i for i in range(k) if (mask >> i) & 1]
        w = prod(qs[i] - ds[i] for i in range(k) if not ((mask >> i) & 1))
        if not H:
            out[Fraction(1)] = out.get(Fraction(1), 0) + w
            continue
        w *= ms[H[0]] * prod(ds[i] // ms[i] for i in H)
        subs = []
        for sm in range(1, 1 << len(H)):
            J = [H[t] for t in range(len(H)) if (sm >> t) & 1]
            L = 1
            for j in J:
                L = L * ds[j] // gcd(L, ds[j])
            subs.append((J, (D // L) * (1 if len(J) % 2 else -1)))
        need(prod(ms[i] for i in H[1:]) <= 10**6, "mixed group enumeration cap")
        for rest in iprod(*[range(ms[i]) for i in H[1:]]):
            a = {H[0]: 0}
            for t, i in enumerate(H[1:]):
                a[i] = rest[t]
            K = 0
            for J, c in subs:
                if all((a[J[x]] - a[J[y]]) % G[J[x]][J[y]] == 0 for x in range(len(J)) for y in range(x)):
                    K += c
            v = Fraction(D - K, D)
            out[v] = out.get(v, 0) + w
    need(sum(out.values()) == prod(qs), "mixed group IE count total")
    need(sum(v * c for v, c in out.items()) == prod(q - 1 for q in qs), "mixed group IE Jensen mean")
    _MG_MEMO[key] = out
    return dict(out)


def mgroup_bitmask(b, qs):
    ds = [mult_order(b, q) for q in qs]
    D = 1
    for d in ds:
        D = D * d // gcd(D, d)
    coset = {}
    for d in set(ds):
        for a in range(d):
            m = 0
            for x in range(a, D, d):
                m |= 1 << x
            coset[(d, a)] = m
    st = {None: 1}
    for q, d in zip(qs, ds):
        new = {}
        for K, c in st.items():
            new[K] = new.get(K, 0) + c * (q - d)
            if K is None:
                m = coset[(d, 0)]
                new[m] = new.get(m, 0) + c * d
            else:
                for a in range(d):
                    m = K | coset[(d, a)]
                    new[m] = new.get(m, 0) + c
        st = new
    out = {}
    for K, c in st.items():
        v = Fraction(1) if K is None else Fraction(D - bin(K).count('1'), D)
        out[v] = out.get(v, 0) + c
    return out


# ---------------- Self-tests (independent brute force for EVERY base) ----------------

def self_tests():
    # 1. Pure log bounds sanity
    for b in (2, 3, 5, 6, 7, 10):
        lo, hi = log_rat_bounds(Fraction(b), 40)
        need(lo < hi and abs(float(lo) - math.log(b)) < 1e-15, f"log({b}) bound failed")
    # 2. Brute-force Fractional-Prime Jensen + Translation-Orbit Joint Jensen on toys for EVERY base b
    toys_jensen = [
        (2, [3, 5], [7, 13, 11]),          # orders 1/2,4 | 3,12,10
        (3, [5, 7], [13, 11, 41]),         # orders 4,6 | 3,5,8
        (5, [3, 13], [31, 7, 11]),         # orders 2,4 | 3,6,5
        (6, [5, 7], [43, 31, 11]),         # orders 1,2 | 3,6,10
        (7, [3, 5], [19, 43, 11]),         # orders 1,4 | 3,6,10
        (10, [3, 11], [37, 7, 41]),        # orders 1,2 | 3,6,5
    ]
    for b, base, units in toys_jensen:
        T0 = 1
        for q in base:
            o = mult_order(b, q)
            T0 = T0 * o // gcd(T0, o)
        T = T0
        for q in units:
            o = mult_order(b, q)
            T = T * o // gcd(T, o)
        M0 = prod(base)
        M = M0 * prod(units)
        a = np.arange(M, dtype=np.int64)
        nu = np.zeros(M, dtype=np.int64)
        for r in range(T):
            nu += (np.gcd(a - pow(b, r, M), M) == 1)
        vals = [Fraction(int(v), T) for v in nu]
        b0 = np.arange(M0, dtype=np.int64)
        nu0 = np.zeros(M0, dtype=np.int64)
        for r in range(T0):
            nu0 += (np.gcd(b0 - pow(b, r, M0), M0) == 1)
        # Single-prime fractional Jensen
        model_s = {Fraction(int(v), T0): 0 for v in nu0}
        for v in nu0:
            model_s[Fraction(int(v), T0)] += 1
        for q in units:
            d = mult_order(b, q)
            nm = {}
            for v, c in model_s.items():
                nm[v] = nm.get(v, 0) + c * (q - d)
                nv = v * Fraction(d - 1, d)
                nm[nv] = nm.get(nv, 0) + c * d
            model_s = nm
        # Translation-orbit Joint Jensen on pairs/triples
        tab_mg = mgroup_table_ie(b, units)
        need(tab_mg == mgroup_bitmask(b, units), f"IE != bitmask b={b} {units}")
        model_mg = {}
        for v in nu0:
            for w, e in tab_mg.items():
                nv = Fraction(int(v), T0) * w
                model_mg[nv] = model_mg.get(nv, 0) + e
        need(sum(vals) == sum(v * c for v, c in model_mg.items()) == sum(v * c for v, c in model_s.items()),
             f"toy mean mismatch b={b}")
        for C in [Fraction(k, 12) for k in range(1, 13)]:
            lhs = sum(min(C, v) for v in vals)
            rhs_mg = sum(min(C, v) * c for v, c in model_mg.items())
            rhs_s = sum(min(C, v) * c for v, c in model_s.items())
            need(lhs <= rhs_mg <= rhs_s, f"Jensen hierarchy failed b={b} C={C}")
    # 3. Closed-form pair IE vs general IE vs bitmask across bases
    for b, qs in [(2, [71, 281]), (3, [17, 41]), (5, [7, 31]), (6, [11, 31]), (7, [19, 43]), (10, [17, 73])]:
        need(mgroup_table_ie(b, qs) == mgroup_table_ie(b, qs, force_general=True) == mgroup_bitmask(b, qs),
             f"mgroup pair fast path mismatch b={b} {qs}")
    # 4. Toy two-half CRT base_hist check for b=7
    g_toy = [[[3, 19], 12], [[29], 28], [[11], 20]]  # b=7: 3(1),19(3) | 29(7) | 11(10)
    M_toy = prod(q for ps, _ in g_toy for q in ps)
    T_toy = 4 * 3 * 7 * 5
    a = np.arange(M_toy, dtype=np.int64)
    nu = np.zeros(M_toy, dtype=np.int64)
    for r in range(T_toy):
        nu += (np.gcd(a - pow(7, r, M_toy), M_toy) == 1)
    hb = dict(zip(*[x.tolist() for x in np.unique(nu, return_counts=True)]))
    hc = base_hist_recompute(7, g_toy, 4, 2)
    need(hb == hc, "b=7 two-half CRT base_hist toy mismatch")


# ---------------- Unified Rigorous Evaluator ----------------

def load_hist_gz(path, sha):
    raw = gzip.open(path, 'rb').read()
    need(hashlib.sha256(raw).hexdigest() == sha, "histogram sha256 mismatch")
    nus, dels, agg = [], [], None
    for line in raw.decode().splitlines():
        if line.startswith('#'):
            t = line.split()
            need(t[1] == 'above', "bad aggregate line")
            agg = tuple(int(x) for x in t[2:6])
            continue
        a, b = line.split()
        nus.append(int(a))
        dels.append(int(b))
    need(all(nus[i] < nus[i + 1] for i in range(len(nus) - 1)), "histogram not strictly sorted")
    return nus, dels, agg


def evaluate_cert(cert, recompute=True, base_dir=".", quiet=False):
    t0 = time.time()
    b = cert['b']
    need(isinstance(b, int) and b >= 2, "invalid base b")
    W_exp = Wmod(b)
    if 'W' in cert:
        need(cert['W'] == W_exp, f"parity modulus W mismatch: got {cert['W']}, expected {W_exp}")
    W = W_exp
    cap = Fraction(phi_int(W), W)

    # Parse base
    if 'groups' in cert:
        G = cert['G']
        groups = cert['groups']
        base = []
        T0_chk = G
        for ps, L in groups:
            need(L % G == 0, "group period not multiple of G")
            m = L // G
            need(gcd(m, G) == 1, f"L/G={m} not coprime to G")
            need(gcd(m, T0_chk // G) == 1, f"group factors not pairwise coprime ({L})")
            T0_chk *= m
            base += ps
        need(T0_chk == cert['T0'], f"T0 mismatch {T0_chk} vs {cert['T0']}")
    else:
        base = cert['base']

    allp = list(base)
    need(all(is_prime(q) and gcd(q, W) == 1 for q in allp), f"non-(prime coprime to W={W}) in base")
    T0, M0, m1_exp, m2_exp = moments_expected(b, base)
    need(T0 == cert['T0'], f"T0 mismatch {T0} vs {cert['T0']}")

    # Clusters, coupled, frac_units, frac_groups, frac_mgroups
    clusters = {int(k): v for k, v in cert.get('clusters', {}).items()}
    need(len(clusters) == len(cert.get('clusters', {})), "duplicate cluster key")
    ls = sorted(clusters)
    for l in ls:
        need(is_prime(l), f"cluster order {l} not prime")
        need(gcd(l, T0) == 1, f"cluster order {l} not coprime to T0")
        need(len(clusters[l]) > 0, "empty cluster")
        for q in clusters[l]:
            need(is_prime(q) and gcd(q, W) == 1, f"bad cluster prime {q}")
            need(mult_order(b, q) == l, f"ord_{q}({b}) != {l}")
        allp += clusters[l]

    moduli = list(ls)
    coupled = {int(k): v for k, v in cert.get('coupled', {}).items()}
    need(len(coupled) == len(cert.get('coupled', {})), "duplicate coupled key")
    for l, lst in coupled.items():
        need(is_prime(l) and gcd(l, T0) == 1, f"coupled modulus {l} not prime coprime to T0")
        need(len(lst) > 0, "empty coupled list")
        for q, d in lst:
            need(is_prime(q) and gcd(q, W) == 1, f"bad coupled prime {q}")
            need(d > 1 and gcd(d, l) == 1, f"coupled d={d} not coprime to modulus {l}")
            need(mult_order(b, q) == d * l, f"ord_{q}({b}) != {d}*{l}")
            allp.append(q)
        if l not in clusters:
            moduli.append(l)

    for i in range(len(moduli)):
        for j in range(i):
            need(gcd(moduli[i], moduli[j]) == 1, f"cluster moduli {moduli[i]},{moduli[j]} not coprime")

    for q, d in cert.get('frac_units', []):
        need(is_prime(q) and gcd(q, W) == 1, f"non-(prime coprime to W={W}): {q}")
        need(d > 1 and mult_order(b, q) == d, f"ord_{q}({b}) != {d}")
        allp.append(q)

    for d, qs in cert.get('frac_groups', []):
        need(d > 1 and len(qs) >= 2, f"fractional group d={d} invalid")
        for q in qs:
            need(is_prime(q) and gcd(q, W) == 1, f"bad group prime {q}")
            need(mult_order(b, q) == d, f"ord_{q}({b}) != {d}")
            allp.append(q)

    for qs in cert.get('frac_mgroups', []):
        need(len(qs) >= 2, "mixed group needs >= 2 primes")
        for q in qs:
            need(is_prime(q) and gcd(q, W) == 1, f"bad mixed group prime {q}")
            need(mult_order(b, q) > 1, f"ord_{q}({b}) == 1 in mixed group")
            allp.append(q)

    need(len(set(allp)) == len(allp), "duplicate prime across certificate")

    # Base histogram loading / exact verification
    if isinstance(cert['hist'], dict):
        h = {int(k): int(v) for k, v in cert['hist'].items()}
        need(all(0 <= k <= T0 and v >= 0 for k, v in h.items()), "bad histogram entry")
        need(sum(h.values()) == M0, "histogram mass != M0")
        need(sum(k * v for k, v in h.items()) == m1_exp, "first moment mismatch")
        need(sum(k * k * v for k, v in h.items()) == m2_exp, "second moment mismatch")
        if recompute and 'groups' in cert:
            hb = base_hist_recompute(b, cert['groups'], cert['G'], cert['split'])
            need({k: v for k, v in hb.items() if v} == {k: v for k, v in h.items() if v},
                 "histogram != independent recomputation")
        nus = sorted(k for k, v in h.items() if v > 0)
        dels = [h[k] for k in nus]
        acnt = 0
    else:
        hp = cert['hist']
        if not os.path.isabs(hp):
            hp = os.path.join(base_dir, hp)
        nus, dels, agg = load_hist_gz(hp, cert['hist_sha256'])
        cut, acnt, asum, asq = agg
        need(sum(dels) + acnt == M0, "histogram mass != M0")
        need(nus[-1] <= cut, "bins above cut")
        need(sum(n * d for n, d in zip(nus, dels)) + asum == m1_exp, "first moment mismatch")
        need(sum(n * n * d for n, d in zip(nus, dels)) + asq == m2_exp, "second moment mismatch")
        need(asum > cut * acnt or acnt == 0, "aggregate not above cut")

    # Build unit probability/value tables
    phi0 = prod(q - 1 for q in base)
    lam, _ = log_rat_bounds(Fraction(b), 40)
    delta = float(cert['merge_delta'])
    udelta = float(cert['unit_delta']) if cert.get('unit_delta') is not None else None

    units = [(l, clusters[l] + [q for q, _ in coupled.get(l, [])],
              coupled_counts(l, clusters[l], [tuple(x) for x in coupled[l]]) if l in coupled
              else cluster_counts(l, clusters[l])) for l in ls]
    units += [(l, [q for q, _ in coupled[l]], coupled_counts(l, [], [tuple(x) for x in coupled[l]]))
              for l in sorted(coupled) if l not in clusters]
    # Group singleton frac_units by order d for clean exact Poisson-binomial / fast evaluation
    byd = defaultdict(list)
    for q, d in cert.get('frac_units', []):
        byd[d].append(q)
    for d in sorted(byd):
        units.append((1, byd[d], group_table_independent_approx(d, byd[d])))

    units += [(1, list(qs), group_table(d, qs)) for d, qs in cert.get('frac_groups', [])]
    units += [(1, list(qs), mgroup_table_ie(b, qs)) for qs in cert.get('frac_mgroups', [])]

    P = np.array([1.0])
    U = np.array([1.0])
    E = 0
    dropped_P_bound = Fraction(0)
    ndrop = 0

    for l, qs, tab in units:
        Qc = prod(qs)
        Fc = prod(q - 1 for q in qs)
        items = [(v, c) for v, c in sorted(tab.items()) if v > 0]
        if udelta is not None and len(items) > 1:
            tot_c = sum(c for _, c in items)
            tot_vc = sum(v * c for v, c in items)
            grp = {}
            for v, c in items:
                kk = math.floor(math.log(float(v) / l) / udelta)
                g = grp.setdefault(kk, [0, Fraction(0)])
                g[0] += c
                g[1] += c * v
            items = [(g[1] / g[0], g[0]) for _, g in sorted(grp.items())]
            need(sum(c for _, c in items) == tot_c and sum(v * c for v, c in items) == tot_vc,
                 "unit pre-merge mass/mean")
        hp = np.array([c / Qc for _, c in items])
        hu = np.array([float(Fraction(c * v, l * Fc)) for v, c in items])
        need(np.all(hp > 0) and np.all(hu > 0), "unit factor underflow")
        rP = U / P
        rh = hu / hp
        klo = math.floor(math.log(float(rP.min()) * float(rh.min()) * (1 - 1e-12)) / delta) - 2
        khi = math.floor(math.log(float(rP.max()) * float(rh.max()) * (1 + 1e-12)) / delta) + 2
        nb = khi - klo + 1
        need(nb <= 4 * 10**6, "grid too large")
        AP = np.zeros(nb)
        AU = np.zeros(nb)
        AC = np.zeros(nb, np.int64)
        csz = max(1, 4_000_000 // max(1, len(P)))
        for j0 in range(0, len(hp), csz):
            P2 = (hp[j0:j0 + csz, None] * P[None, :]).ravel()
            U2 = (hu[j0:j0 + csz, None] * U[None, :]).ravel()
            keep = (P2 >= DROP_P) & (U2 >= 1e-280)
            nk = int((~keep).sum())
            if nk:
                ndrop += nk
                # Bound each dropped atom's P2 directly (inflated later by same infl bound)
                dropped_P_bound += Fraction(float(P2[~keep].sum())) * (1 + Fraction(nk, 2**45))
                P2 = P2[keep]
                U2 = U2[keep]
            idx = np.floor(np.log(U2 / P2) / delta).astype(np.int64) - klo
            need(idx.min() >= 0 and idx.max() < nb, "grid bound")
            AP += np.bincount(idx, weights=P2, minlength=nb)
            AU += np.bincount(idx, weights=U2, minlength=nb)
            AC += np.bincount(idx, minlength=nb)
        m = AC > 0
        P = AP[m]
        U = AU[m]
        mult = int(AC.max())
        need(len(P) <= 10**6, "state cap")
        E += 2 + mult

    need(np.all(P >= DROP_P * 0.5) and np.all(U > 0), "underflow in merged groups")

    # Exact Fraction assembly
    HD = [0]
    HDN = [0]
    for n, d in zip(nus, dels):
        HD.append(HD[-1] + d)
        HDN.append(HDN[-1] + d * n)
    nuf = np.array(nus, dtype=float)
    C_thresh = float(Fraction(T0 * phi0, M0) * cap * lam)
    idx = np.searchsorted(nuf, C_thresh * P / U, side='left')
    sm_num = Fraction(0)
    lg_num = Fraction(0)
    for p, uu, i in zip(P.tolist(), U.tolist(), idx.tolist()):
        if i:
            sm_num += Fraction(uu) * HDN[i]
        lg_num += Fraction(p) * (HD[-1] - HD[i])
    need(E * U53 < Fraction(1, 4), "E too large")
    infl = 1 + 2 * E * U53
    S = infl * (sm_num / (T0 * phi0 * lam) + (lg_num * cap) / M0)
    S += Fraction(acnt, M0) * cap
    S += infl * dropped_P_bound * cap

    claim = Fraction(cert['claimed_bound'])
    elem = ELEMENTARY_BOUNDS[b]
    need(S < claim, f"claimed bound {float(claim):.12f} not > S ({float(S):.12f})")
    need(claim < elem, f"claimed bound {float(claim):.12f} does not beat elementary {float(elem):.12f}")
    if not quiet:
        print(f"  [b={b} | {time.time()-t0:.1f}s] primes={len(allp)} bins={len(nus)} "
              f"merged={len(P)} dropped={ndrop} E={E} | S<={float(S):.12f} < {cert['claimed_bound']} < {elem} ({float(elem):.6f})")
    return S, claim, elem, len(allp)


def group_table_independent_approx(d, qs):
    """Exact polynomial table for independent single-prime Jensen units of identical order d:
    prod_{q in qs} ((q-d) + d*x) giving count of configurations with k hits -> value (1 - 1/d)^k."""
    coeffs = [1]
    for q in qs:
        a, b_c = q - d, d
        nxt = [0] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            nxt[i] += c * a
            nxt[i + 1] += c * b_c
        coeffs = nxt
    f = Fraction(d - 1, d)
    out = {}
    fk = Fraction(1)
    for k, c in enumerate(coeffs):
        if c:
            out[fk] = c
        fk *= f
    need(sum(out.values()) == prod(qs), "singleton d-group count total")
    need(sum(v * c for v, c in out.items()) == prod(q - 1 for q in qs), "singleton d-group mean")
    return out


# ---------------- Negative Controls (every base b in {2,3,5,6,7,10}) ----------------

def run_controls(root_dir, certs_loaded):
    print("\n=== Running Planted Negative Controls for ALL 6 Bases ===", flush=True)
    total = 0
    rejected = 0

    def check_reject(label, cc, recompute=False):
        nonlocal total, rejected
        total += 1
        try:
            evaluate_cert(cc, recompute=recompute, base_dir=root_dir, quiet=True)
            print(f"  [FAIL - NOT REJECTED] {label}")
        except CertError as e:
            rejected += 1
            print(f"  [REJECTED OK] {label}: {e}")

    for b, cert_path, S_main in certs_loaded:
        base = json.load(open(cert_path))
        # 1. Overclaimed bound (S floored)
        c = copy.deepcopy(base)
        c['claimed_bound'] = str(Fraction(S_main.numerator * 10**12 // S_main.denominator, 10**12))
        check_reject(f"b={b} overclaimed bound (S floored at 12 digits)", c, recompute=False)

        # 2. Sub-baseline / elementary comparator (mathematically valid base, fails bound check)
        c = copy.deepcopy(base)
        c['clusters'] = {}; c['coupled'] = {}; c['frac_units'] = []; c['frac_groups'] = []; c['frac_mgroups'] = []
        c.pop('base', None)
        if b in (6, 7, 10):
            p1 = 5 if b == 6 else 3
            c['groups'] = [[[p1], 1]]; c['G'] = 1; c['T0'] = 1; c['split'] = 1
            c['hist'] = {'0': '1', '1': str(p1 - 1)}
        elif b in (2, 5):
            p1 = 3
            c['groups'] = [[[p1], 2]]; c['G'] = 2; c['T0'] = 2; c['split'] = 1
            c['hist'] = {'1': '2', '2': '1'}
        else:  # b == 3: p1 = 5, ord = 4
            p1 = 5
            c['groups'] = [[[p1], 4]]; c['G'] = 4; c['T0'] = 4; c['split'] = 1
            c['hist'] = {'3': '4', '4': '1'}
        c['claimed_bound'] = str(ELEMENTARY_BOUNDS[b])
        check_reject(f"b={b} sub-baseline elementary bound {ELEMENTARY_BOUNDS[b]}", c, recompute=False)

        # 2b. Ablation: Translation-Orbit Joint Jensen dismantled (frac_mgroups -> singleton frac_units)
        if base.get('frac_mgroups'):
            c = copy.deepcopy(base)
            extra_units = [[q, mult_order(b, q)] for grp in c['frac_mgroups'] for q in grp]
            c['frac_units'] = list(c.get('frac_units', [])) + extra_units
            c['frac_mgroups'] = []
            check_reject(f"b={b} orbit-averaging ablation (frac_mgroups dissolved to singletons)", c, recompute=False)

        # 3. Prime dividing W = Wmod(b) (including q=2 parity prime for odd b!)
        c = copy.deepcopy(base)
        bad_q = 2 if b % 2 == 1 else (3 if b == 6 else 5 if b == 10 else 2)
        c['frac_units'] = list(c.get('frac_units', [])) + [[bad_q, 1]]
        check_reject(f"b={b} prime q={bad_q} dividing W={Wmod(b)} injected", c, recompute=False)

        # 4. Composite 91 posing as prime in mixed group
        c = copy.deepcopy(base)
        if c.get('frac_mgroups'):
            c['frac_mgroups'][0] = c['frac_mgroups'][0] + [91]
            check_reject(f"b={b} composite 91 inside frac_mgroup", c, recompute=False)

        # 5. Wrong multiplicative order or duplicate prime
        c = copy.deepcopy(base)
        if c.get('frac_units'):
            q0, d0 = c['frac_units'][0]
            c['frac_units'][0] = [q0, d0 + 1]
            check_reject(f"b={b} wrong order claimed for unit {q0} ({d0+1} vs {d0})", c, recompute=False)
            c2 = copy.deepcopy(base)
            c2['frac_units'].append([q0, d0])
            check_reject(f"b={b} duplicate unit {q0}", c2, recompute=False)

        # 6. Odd-b parity modulus tampered (W = b instead of 2b)
        if b % 2 == 1:
            c = copy.deepcopy(base)
            c['W'] = b
            check_reject(f"b={b} parity modulus dropped (W={b} instead of {2*b})", c, recompute=False)

        # 7. Histogram tamper (mass check)
        if isinstance(base['hist'], dict):
            c = copy.deepcopy(base)
            k0 = next(iter(c['hist']))
            c['hist'][k0] = str(int(c['hist'][k0]) + 1)
            check_reject(f"b={b} histogram mass +1 tamper", c, recompute=False)

    print(f"\nNegative controls summary: {rejected}/{total} rejected.")
    need(rejected == total, f"Only {rejected}/{total} negative controls rejected!")


def main():
    t_start = time.time()
    root_dir = os.path.dirname(os.path.abspath(__file__))
    recompute = '--no-recompute' not in sys.argv
    do_controls = '--controls' in sys.argv

    print("=== Independent Self-Tests (Brute-Force Toys for b in {2,3,5,6,7,10}) ===", flush=True)
    self_tests()
    print(f"All self-tests PASSED ({time.time()-t_start:.1f}s)\n", flush=True)

    certs_to_verify = []
    hist60_path = os.path.join(root_dir, "src/tao_45a_r7/dl/hist60.txt.gz")
    if os.path.exists(hist60_path) and os.path.exists(os.path.join(root_dir, "certs/cert_b2_sota.json")):
        certs_to_verify.append((2, os.path.join(root_dir, "certs/cert_b2_sota.json")))
    if os.path.exists(os.path.join(root_dir, "certs/cert_b2_sc.json")):
        certs_to_verify.append((2, os.path.join(root_dir, "certs/cert_b2_sc.json")))
    for b in (3, 5, 6, 7, 10):
        certs_to_verify.append((b, os.path.join(root_dir, f"certs/cert_b{b}.json")))

    print("=== Rigorous Verification of All Six Bases ===", flush=True)
    loaded = []
    for b, path in certs_to_verify:
        cert = json.load(open(path))
        S, claim, elem, nprimes = evaluate_cert(cert, recompute=recompute, base_dir=root_dir)
        digits = 15
        Sup = -((-S.numerator * 10**digits) // S.denominator)
        margin = float(elem - claim)
        print(f"  -> PROVED b={b} ({os.path.basename(path)}): S <= {Sup}e-{digits} < {cert['claimed_bound']} "
              f"< {elem} (margin={margin:.6e}, primes={nprimes})", flush=True)
        loaded.append((b, path, S))

    if do_controls:
        run_controls(root_dir, loaded)
    print(f"\nALL CHECKS PASSED in {time.time()-t_start:.1f}s")


if __name__ == '__main__':
    try:
        main()
    except CertError as e:
        print("VERIFICATION FAILED:", e)
        sys.exit(1)
