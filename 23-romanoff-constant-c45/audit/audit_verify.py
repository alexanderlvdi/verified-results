#!/usr/bin/env python3
"""Independent auditor verifier for the Romanoff upper-bound certificate (45a).

Math (derived from scratch):
  S = E_{a mod M} min(1/2, K * nu(a)/T),  K = prod_{q in P} q/(q-1) / lam,  lam < log 2.
For a prime q of order d: a = 0 mod q or a outside <2> (prob 1 - d/q): no constraint;
otherwise s_q uniform mod d, constraint r != s_q (mod d).
  base primes (d | T0): exact histogram of nu0 over a mod M0.
  cluster modulus l (coprime to T0, pairwise coprime): pure primes with ord = l are exact;
    coupled primes with ord = d*l, gcd(d,l)=1, d>1: average over s mod d (Jensen, nu affine in
    that indicator, min concave) -> residue weight (1-1/d) at s mod l, hit prob d/q per residue.
  fractional unit (q,d): fully averaged -> factor (1-1/d) w.p. d/q, else 1.
Then nu/T <= (nu0/T0) * prod_c Y_c * prod_u F_u with independent factors (CRT).
Any merging of atoms of an independent factor's partial product into its conditional mean
is a Jensen upper bound (z -> E h(z R) concave for concave h, R >= 0 independent).
"""
import sys, json, gzip, hashlib, math, time, argparse
from math import gcd
from fractions import Fraction
import numpy as np
from sympy import isprime, n_order, divisors, totient

T_START = time.time()
def log(*a):
    print(f"[{time.time()-T_START:6.1f}s]", *a, flush=True)

class Reject(Exception):
    pass

def need(c, msg):
    if not c:
        raise Reject(msg)

def lcm(a, b):
    return a // gcd(a, b) * b

def check_structure(c):
    base = [int(x) for x in c['base']]
    T0 = int(c['T0'])
    clusters = {int(k): [int(q) for q in v] for k, v in c['clusters'].items()}
    coupled = {int(k): [(int(q), int(d)) for q, d in v] for k, v in c.get('coupled', {}).items()}
    frac = [(int(q), int(d)) for q, d in c.get('frac_units', [])]
    need(not c.get('superclusters'), "superclusters not supported by auditor")
    allp = list(base) + [q for v in clusters.values() for q in v] + \
        [q for v in coupled.values() for q, _ in v] + [q for q, _ in frac]
    need(len(allp) == len(set(allp)), "duplicate prime")
    for q in allp:
        need(q > 2 and isprime(q), f"not an odd prime: {q}")
    L = 1
    for q in base:
        d = n_order(2, q)
        need(T0 % d == 0, f"base prime {q} order {d} does not divide T0")
        L = lcm(L, d)
    need(L == T0, f"T0 mismatch: lcm={L} claimed {T0}")
    mods = sorted(set(clusters) | set(coupled))
    for l in mods:
        need(l > 1 and gcd(l, T0) == 1, f"modulus {l} not coprime to T0")
    for i in range(len(mods)):
        for j in range(i + 1, len(mods)):
            need(gcd(mods[i], mods[j]) == 1, f"moduli {mods[i]},{mods[j]} not coprime")
    for l, qs in clusters.items():
        for q in qs:
            need(n_order(2, q) == l, f"pure prime {q}: ord != {l}")
    for l, lst in coupled.items():
        for q, d in lst:
            need(d > 1 and gcd(d, l) == 1, f"coupled {q}: bad d={d} for l={l}")
            need(n_order(2, q) == d * l, f"coupled {q}: ord != {d}*{l}")
    for q, d in frac:
        need(d >= 1 and n_order(2, q) == d, f"frac {q}: ord != {d}")
    return base, T0, clusters, coupled, frac, allp

def check_hist(path, sha, base, T0):
    raw = gzip.open(path, 'rb').read()
    need(hashlib.sha256(raw).hexdigest() == sha, "histogram sha256 mismatch")
    vs, cs = [], []
    agg = None
    m0 = m1 = m2 = 0
    for line in raw.decode().splitlines():
        if not line.strip():
            continue
        if line.startswith('#'):
            parts = line.split()
            need(agg is None and parts[1] == 'above', "bad aggregate line")
            cut = int(parts[2]); n, s1, s2 = int(parts[3]), int(parts[4]), int(parts[5])
            need(s1 > cut * n or n == 0, "aggregate inconsistent with cut")
            agg = (cut, n, s1, s2)
            m0 += n; m1 += s1; m2 += s2
            continue
        v, n = line.split()
        v = int(v); n = int(n)
        need(0 <= v <= T0 and n >= 0, "bad bin")
        vs.append(v); cs.append(n)
        m0 += n; m1 += n * v; m2 += n * v * v
    M0 = 1
    for q in base:
        M0 *= q
    need(m0 == M0, "histogram mass != M0")
    P1 = 1
    for q in base:
        P1 *= (q - 1)
    need(m1 == T0 * P1, "first moment mismatch")
    # second moment: sum_a nu^2 = T0 * sum_{t mod T0} prod_q (q-2 + [d_q | t])
    ords = [n_order(2, q) for q in base]
    tot = 0
    for g in divisors(T0):
        pr = 1
        for q, d in zip(base, ords):
            pr *= (q - 2 + (1 if g % d == 0 else 0))
        tot += int(totient(T0 // g)) * pr
    need(m2 == T0 * tot, "second moment mismatch")
    need(len(set(vs)) == len(vs), "duplicate bin")
    return np.array(vs, dtype=np.float64), cs, agg, M0

def cluster_dist(l, pures, coups):
    """Exact distribution of Y = (1/l) sum_x prod_q g_q(x), symmetric DP over occupied weights."""
    # state: tuple sorted of weights (<1) of occupied residues -> prob (Fraction-free float, exact-ish)
    st = {(): 1.0}
    events = [(q, 1.0, 0.0) for q in pures] + [(q, float(d), 1.0 - 1.0 / d) for q, d in coups]
    for q, dd, f in events:
        hitp = dd / q  # prob of hitting one specific residue x mod l (pure: 1/q, coupled: d/q)
        new = {}
        for s, p in st.items():
            n = len(s)
            # no hit
            p0 = p * (1.0 - hitp * l)
            new[s] = new.get(s, 0.0) + p0
            # hit a free residue
            if l - n > 0:
                t = tuple(sorted(s + (f,)))
                new[t] = new.get(t, 0.0) + p * hitp * (l - n)
            for i in range(n):
                t = tuple(sorted(s[:i] + (s[i] * f,) + s[i + 1:]))
                new[t] = new.get(t, 0.0) + p * hitp
        st = new
    vals = {}
    for s, p in st.items():
        y = (l - len(s) + sum(s)) / l
        vals[y] = vals.get(y, 0.0) + p
    ys = np.array(list(vals.keys())); ps = np.array(list(vals.values()))
    return ys, ps

def merge(z, p, h, lmin):
    # atoms with z < e^lmin go to one bucket: there every final term a*z*R (R<=1) is in the linear
    # part of min(1/2, .), so this merge is lossless (and is a valid Jensen merge anyway)
    lz = np.log(np.maximum(z, 1e-300))
    idx = np.floor(np.maximum(lz, lmin) / h).astype(np.int64)
    idx -= idx.min()
    P = np.bincount(idx, weights=p)
    PZ = np.bincount(idx, weights=p * z)
    m = P > 0
    return PZ[m] / P[m], P[m]

NW = 4

def group_product(factors, h, lmin):
    z = np.array([1.0]); p = np.array([1.0])
    for ys, ps in factors:
        z = (z[:, None] * ys[None, :]).ravel(); p = (p[:, None] * ps[None, :]).ravel()
        if len(z) > 4000:
            z, p = merge(z, p, h, lmin)
    return merge(z, p, h, lmin)

def outer_merge(z1, p1, z2, p2, h, lmin):
    # exact outer product, accumulated chunkwise into one fixed log grid (= one Jensen merge)
    base_idx = math.floor(lmin / h)
    nb = -base_idx + 2
    P = np.zeros(nb); PZ = np.zeros(nb)
    for i in range(0, len(z1), 500):
        z = (z1[i:i+500, None] * z2[None, :]).ravel(); p = (p1[i:i+500, None] * p2[None, :]).ravel()
        lz = np.log(np.maximum(z, 1e-300))
        idx = np.floor(np.maximum(lz, lmin) / h).astype(np.int64) - base_idx
        P += np.bincount(idx, weights=p, minlength=nb); PZ += np.bincount(idx, weights=p * z, minlength=nb)
    m = P > 0
    return PZ[m] / P[m], P[m]

def evaluate(c, h=1e-4, infl=1e-10):
    base, T0, clusters, coupled, frac, allp = check_structure(c)
    log(f"structure OK: {len(allp)} primes, base {len(base)}, moduli {len(set(clusters)|set(coupled))}, "
        f"pure {sum(map(len,clusters.values()))}, coupled {sum(map(len,coupled.values()))}, frac {len(frac)}")
    vs, cs, agg, M0 = check_hist(c['hist_path'], c['hist_sha256'], base, T0)
    log(f"histogram OK: {len(vs)} bins, mass/moments exact")
    factors = []
    meanerr = 0.0
    for l in sorted(set(clusters) | set(coupled)):
        ys, ps = cluster_dist(l, clusters.get(l, []), coupled.get(l, []))
        expm = 1.0
        for q in clusters.get(l, []) + [q for q, _ in coupled.get(l, [])]:
            expm *= (1 - 1 / q)
        meanerr = max(meanerr, abs(ps.sum() - 1), abs((ys * ps).sum() - expm))
        factors.append((ys, ps))
    for q, d in frac:
        factors.append((np.array([1.0, 1.0 - 1.0 / d]), np.array([1.0 - d / q, d / q])))
    log(f"factor distributions built ({len(factors)}); max mass/mean deviation {meanerr:.2e}")
    need(meanerr < 1e-12, "cluster DP mass/mean check failed")
    lam = np.nextafter(np.nextafter(math.log(2), 0), 0)
    K = 1.0
    for q in allp:
        K *= q / (q - 1)
    K /= lam
    amax = K * vs.max() / T0
    lmin = math.log(0.5 / amax) - 1e-6
    log(f"K={K:.6f}, linear-region cutoff log z < {lmin:.4f}")
    groups = [factors[i::NW] for i in range(NW)]
    from multiprocessing import Pool
    with Pool(NW) as pool:
        parts = pool.starmap(group_product, [(g, h, lmin) for g in groups])
    z, p = parts[0]
    for z2, p2 in parts[1:]:
        z, p = outer_merge(z, p, z2, p2, h, lmin)
    log(f"product distribution: {len(z)} atoms, mass {p.sum():.15f}")
    # final sum
    o = np.argsort(z); z = z[o]; p = p[o]
    cpz = np.concatenate([[0.0], np.cumsum(p * z)])
    cp = np.concatenate([[0.0], np.cumsum(p)])
    a = K * vs / T0                 # min(1/2, a z)
    zstar = np.where(a > 0, 0.5 / np.where(a > 0, a, 1), np.inf)
    j = np.searchsorted(z, zstar, side='left')
    termv = a * cpz[j] + 0.5 * (cp[-1] - cp[j])
    S = 0.0
    w = np.array([float(Fraction(n, M0)) for n in cs])
    S = math.fsum((w * termv).tolist())
    if agg is not None:
        S += float(Fraction(agg[1], M0)) * 0.5
    S *= (1 + infl)
    log(f"rigorous-ish upper sum S <= {S:.13f} (h={h}, inflation {infl})")
    return S

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cert'); ap.add_argument('--h', type=float, default=1e-4)
    ap.add_argument('--histdir', default='..')
    ap.add_argument('--claim', default=None)
    a = ap.parse_args()
    c = json.load(open(a.cert))
    import os
    c['hist_path'] = os.path.join(a.histdir, c['hist'])
    try:
        S = evaluate(c, a.h)
        claim = float(a.claim or c['claimed_bound'])
        need(S < claim, f"claimed bound {claim} not > S={S:.13f}")
        print(f"ACCEPT: S <= {S:.13f} < claim {claim}; SOTA 0.489439341500339 margin {0.489439341500339-S:.6e}", flush=True)
    except Reject as e:
        print(f"REJECT: {e}", flush=True)
        sys.exit(1)

if __name__ == '__main__':
    main()
