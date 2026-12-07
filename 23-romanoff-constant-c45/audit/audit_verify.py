#!/usr/bin/env python3
"""Round-8 AUDITOR verifier for 45a (Romanoff upper bound). Written from scratch this round,
no code shared with ../verify_win.py or earlier auditors.

Bound: dbar(A) <= S = E_{a mod M} min(1/2, Kc * nu(a)/T),  Kc = prod_q q/(q-1) / lambda, lambda < log 2.
Jensen reductions (each is a conditional expectation of an independent CRT coordinate taken inside
the concave map u -> min(1/2, Kc*u), so each can only raise S):
 * frac unit q (d=ord_q 2 > 1): factor 1 w.p. 1-d/q, 1-1/d w.p. d/q.
 * orbit group g: average over common shift a -> a*2^t (mod prod g): factor 1-|U|/D, U = union of
   progressions s_q mod d_q over active q, D = lcm d_q.
 * cluster modulus l (coprime to T0 and to every other modulus): exact
   Y = (1/l) sum_{x mod l} prod_q w_q(x); pure prime (ord=l) kills residue s w.p. 1/q per residue;
   coupled (ord=d*l, gcd(d,l)=1, d>1) multiplies residue s by (1-1/d) w.p. d/q per residue.
 * base: exact histogram of nu0 (mod T0).
Then S <= E min(1/2, Kc*(nu0/T0)*Z), Z = product of independent factors; Z's law is built on a
log grid merging each bucket to its conditional mean (Jensen, upper bound).
"""
import sys, json, gzip, hashlib, math, time, os
from math import gcd
from fractions import Fraction
from itertools import combinations
import numpy as np
from sympy import isprime, n_order, divisors, totient

T0_ = time.time()
def log(*a): print(f"[{time.time()-T0_:6.1f}s]", *a, flush=True)
class Reject(Exception): pass
def need(c, m):
    if not c: raise Reject(m)

_ord = {}
def order2(q):
    if q not in _ord: _ord[q] = int(n_order(2, q))
    return _ord[q]

def structure(c):
    base = [int(x) for x in c['base']]; T0 = int(c['T0'])
    cl = {int(k): [int(q) for q in v] for k, v in c['clusters'].items()}
    cp = {int(k): [(int(q), int(d)) for q, d in v] for k, v in c.get('coupled', {}).items()}
    fr = [(int(q), int(d)) for q, d in c.get('frac_units', [])]
    gr = [[int(q) for q in g] for g in c.get('frac_mgroups', [])]
    need(not c.get('superclusters'), "superclusters unsupported")
    allp = base + [q for v in cl.values() for q in v] + [q for v in cp.values() for q, _ in v] \
        + [q for q, _ in fr] + [q for g in gr for q in g]
    need(len(allp) == len(set(allp)), "duplicate prime")
    for q in allp: need(q > 2 and isprime(q), f"not odd prime {q}")
    L = 1
    for q in base:
        L = math.lcm(L, order2(q))
    need(L == T0, f"T0 != lcm of base orders ({L})")
    mods = sorted(set(cl) | set(cp))
    for l in mods: need(l > 1 and gcd(l, T0) == 1, f"modulus {l} not coprime to T0")
    P = 1
    for l in mods:
        need(gcd(P, l) == 1, f"modulus {l} not coprime to other moduli"); P *= l
    for l, qs in cl.items():
        for q in qs: need(order2(q) == l, f"pure {q} order != {l}")
    for l, v in cp.items():
        for q, d in v:
            need(d > 1 and gcd(d, l) == 1 and order2(q) == d * l, f"coupled {q} bad (d={d}, l={l})")
    for q, d in fr: need(d > 1 and order2(q) == d, f"frac {q}: ord != {d}")
    for g in gr:
        need(len(g) >= 2, "group size < 2")
        for q in g: need(order2(q) > 1, "group prime order 1")
    return base, T0, cl, cp, fr, gr, allp

def histogram(path, sha, base, T0):
    raw = gzip.open(path, 'rb').read()
    need(hashlib.sha256(raw).hexdigest() == sha, "histogram sha256 mismatch")
    vs = []; ns = []; aggn = 0; aggs1 = 0; m0 = m1 = m2 = 0; seen = set()
    for line in raw.decode().split('\n'):
        if not line: continue
        if line[0] == '#':
            t = line.split(); need(t[1] == 'above' and aggn == 0, "bad agg")
            cut, n, s1, s2 = map(int, t[2:6])
            need(n >= 0 and s1 >= (cut + 1) * n and s2 >= (cut + 1) * s1, "agg inconsistent")
            aggn = n; aggs1 = s1; m0 += n; m1 += s1; m2 += s2; continue
        a, b = line.split(); v = int(a); n = int(b)
        need(0 <= v <= T0 and n >= 0 and v not in seen, "bad bin"); seen.add(v)
        vs.append(v); ns.append(n); m0 += n; m1 += n * v; m2 += n * v * v
    M0 = math.prod(base)
    need(m0 == M0, "histogram mass != M0")
    need(m1 == T0 * math.prod(q - 1 for q in base), "first moment mismatch")
    # sum_a nu^2 = sum_{r,r'} #{a: ok at r and r'} = T0 * sum_{t mod T0} prod_q (q - 2 + [ord_q | t])
    ords = [order2(q) for q in base]; tot = 0
    for g in divisors(T0):
        tot += int(totient(T0 // g)) * math.prod(q - 2 + (g % d == 0) for q, d in zip(base, ords))
    need(m2 == T0 * tot, "second moment mismatch")
    # aggregate classes (nu0 > cut): by concavity in nu0 (Jensen over these classes, Z independent of them)
    # sum_agg min(1/2, c nu0 Z) <= n_agg * min(1/2, c * (s1/n_agg) * Z): treat as one bin at the mean nu0.
    if aggn:
        vs.append(aggs1 / aggn); ns.append(aggn)
    return np.array(vs, dtype=np.float64), np.array([n / M0 for n in ns]), 0.0

def cluster_law(l, pures, coups):
    st = {(): Fraction(1)}
    ev = [(Fraction(1, q), Fraction(0)) for q in pures] + [(Fraction(d, q), Fraction(d - 1, d)) for q, d in coups]
    for hp, f in ev:
        new = {}
        for s, p in st.items():
            k = len(s)
            new[s] = new.get(s, 0) + p * (1 - hp * l)
            if k < l:
                t = tuple(sorted(s + (f,))); new[t] = new.get(t, 0) + p * hp * (l - k)
            for i in range(k):
                t = tuple(sorted(s[:i] + (s[i] * f,) + s[i + 1:])); new[t] = new.get(t, 0) + p * hp
        st = new
    law = {}
    for s, p in st.items():
        y = (Fraction(l - len(s)) + sum(s)) / l; law[y] = law.get(y, 0) + p
    need(sum(law.values()) == 1, f"cluster {l} mass")
    mean = math.prod(Fraction(q - 1, q) for q in pures + [q for q, _ in coups])
    need(sum(y * p for y, p in law.items()) == mean, f"cluster {l} mean")
    return law

def count_compat(ds, edges):
    """# tuples (s_i mod d_i) with s_i = s_j mod gcd(d_i,d_j) for all edges (brute force on reduced residues)."""
    n = len(ds)
    # forest: each edge constraint independent -> prod d / prod g
    par = list(range(n))
    def f(x):
        while par[x] != x: x = par[x]
        return x
    forest = True
    for i, j in edges:
        a, b = f(i), f(j)
        if a == b: forest = False; break
        par[a] = b
    if forest:
        return math.prod(ds) // math.prod(gcd(ds[i], ds[j]) for i, j in edges)
    G = [1] * n
    for i, j in edges:
        g = gcd(ds[i], ds[j]); G[i] = math.lcm(G[i], g); G[j] = math.lcm(G[j], g)
    mult = math.prod(ds[i] // G[i] for i in range(n))
    need(math.prod(G) <= 3 * 10 ** 7, "group too large for brute force")
    grids = np.meshgrid(*[np.arange(Gi, dtype=np.int64) for Gi in G], indexing='ij', sparse=True)
    ok = np.ones([Gi for Gi in G], dtype=bool)
    for i, j in edges:
        g = gcd(ds[i], ds[j]); ok &= (grids[i] % g) == (grids[j] % g)
    return mult * int(ok.sum())

def group_law(g):
    ds = [order2(q) for q in g]; n = len(g); D = math.lcm(*ds)
    law = {}
    for mask in range(1, 1 << n):
        A = [i for i in range(n) if mask >> i & 1]
        pA = math.prod(Fraction(ds[i], g[i]) if i in A else 1 - Fraction(ds[i], g[i]) for i in range(n))
        E = list(combinations(range(len(A)), 2)); dA = [ds[i] for i in A]
        N = {}
        for em in range(1 << len(E)):
            N[em] = count_compat(dA, [E[k] for k in range(len(E)) if em >> k & 1])
        tot = math.prod(dA)
        for em in range(1 << len(E)):   # exact pattern prob via Moebius over supersets
            c = 0
            for sup in range(1 << len(E)):
                if sup & em == em: c += (-1) ** bin(sup ^ em).count('1') * N[sup]
            if c == 0: continue
            comp = {(E[k][0], E[k][1]) for k in range(len(E)) if em >> k & 1}
            U = 0
            for r in range(1, len(A) + 1):
                for S in combinations(range(len(A)), r):
                    if all((a, b) in comp for a, b in combinations(S, 2)):
                        U += (-1) ** (r + 1) * (D // math.lcm(*[dA[i] for i in S]))
            y = 1 - Fraction(U, D); law[y] = law.get(y, 0) + pA * Fraction(c, tot)
    p0 = math.prod(1 - Fraction(d, q) for q, d in zip(g, ds)); law[Fraction(1)] = law.get(Fraction(1), 0) + p0
    need(sum(law.values()) == 1, f"group {g} mass")
    need(sum(y * p for y, p in law.items()) == math.prod(Fraction(q - 1, q) for q in g), f"group {g} mean")
    return law

class Grid:
    """Law of Z (0 < Z <= 1) on a dense log grid: slot u <-> index i = top - u (i.e. log z ~ i*h),
    slot holds mass P and first moment PZ of all atoms merged into it (merge = Jensen, any partition is valid).
    Indices below `floor` are merged into the floor slot (linear region of the final map: lossless)."""
    def __init__(s, h, lmin):
        s.h = h; s.floor = math.floor(lmin / h)
        s.P = np.array([1.0]); s.PZ = np.array([1.0]); s.base = 0   # slot k <-> index base + k
    def _regrid(s, P, PZ, base):
        m = P > 0
        k = np.nonzero(m)[0]
        z = PZ[m] / P[m]
        i = np.floor(np.log(np.maximum(z, 1e-300)) / s.h).astype(np.int64)
        i = np.maximum(i, s.floor)
        nb = int(i.min()); i -= nb
        s.P = np.bincount(i, weights=P[m]); s.PZ = np.bincount(i, weights=PZ[m]); s.base = nb
    def mul(s, ys, ps):
        ys = np.asarray(ys, dtype=np.float64); ps = np.asarray(ps, dtype=np.float64)
        keep = ps > 0; ys = ys[keep]; ps = ps[keep]
        ly = np.log(np.maximum(ys, 1e-300))
        j = np.maximum(np.floor(ly / s.h).astype(np.int64), s.floor)
        jb = int(j.min()); jj = j - jb
        Q = np.bincount(jj, weights=ps); QY = np.bincount(jj, weights=ps * ys)   # factor pre-merged (Jensen)
        nz = np.nonzero(Q)[0]
        if len(nz) <= 64:
            L = len(s.P) + len(Q) - 1
            P = np.zeros(L); PZ = np.zeros(L)
            for t in nz:
                P[t:t + len(s.P)] += s.P * Q[t]; PZ[t:t + len(s.P)] += s.PZ * QY[t]
        else:
            P = np.convolve(s.P, Q); PZ = np.convolve(s.PZ, QY)
        s._regrid(P, PZ, s.base + jb)
    def regrid(s, h):
        s.h = h; s.floor = math.floor(s.lmin_ / h) if hasattr(s, 'lmin_') else s.floor
        s._regrid(s.P, s.PZ, s.base)
    def atoms(s):
        m = s.P > 0
        return s.PZ[m] / s.P[m], s.P[m]

def evaluate(c, histdir, hf=3e-6, hc=2e-5, infl=1e-9, quick_struct=None, ftail=0.03):
    base, T0, cl, cp, fr, gr, allp = quick_struct or structure(c)
    log(f"structure OK: {len(allp)} primes; base {len(base)}, moduli {len(set(cl)|set(cp))}, "
        f"pure {sum(map(len, cl.values()))}, coupled {sum(map(len, cp.values()))}, frac {len(fr)}, groups {len(gr)}")
    vs, w, wagg = histogram(os.path.join(histdir, c['hist']), c['hist_sha256'], base, T0)
    log(f"histogram OK: {len(vs)} bins, sha/mass/moment1/moment2 exact")
    lam = np.nextafter(np.nextafter(math.log(2), 0), 0)
    Kc = math.prod(Fraction(q, q - 1) for q in allp)
    Kc = float(Kc) * (1 + 1e-15) / lam
    amax = Kc * vs.max() / T0
    lmin = math.log(0.5 / amax) - 1e-9   # below this every final term is linear -> merging lossless
    # frac/group phase: tail far below the bulk is merged into one floor slot (a valid Jensen merge)
    mlog = sum(d / q * math.log1p(-1.0 / d) for q, d in fr)
    G = Grid(hf, max(lmin, mlog - ftail)); G.lmin_ = lmin
    for q, d in fr:
        G.mul([1.0, 1.0 - 1.0 / d], [1.0 - d / q, d / q])
    log(f"frac units done: {len(G.P)} atoms, mass {G.P.sum():.16f}; mass merged into tail floor slot {G.P[0]:.3e}")
    G.regrid(hc)
    for g in gr:
        law = group_law(g); ks = sorted(law)
        G.mul([float(k) for k in ks], [float(law[k]) for k in ks])
    log(f"orbit groups done (exact laws, mass/mean checked): {len(G.P)} atoms")
    for l in sorted(set(cl) | set(cp)):
        law = cluster_law(l, cl.get(l, []), cp.get(l, [])); ks = sorted(law)
        G.mul([float(k) for k in ks], [float(law[k]) for k in ks])
    z, p = G.atoms()
    log(f"clusters done: {len(z)} atoms, mass {p.sum():.16f}")
    lost = max(0.0, 1.0 - p.sum())
    o = np.argsort(z); z = z[o]; p = p[o]
    cpz = np.concatenate([[0.0], np.cumsum(p * z)]); cpm = np.concatenate([[0.0], np.cumsum(p)])
    a = Kc * vs / T0
    zs = np.where(a > 0, 0.5 / np.maximum(a, 1e-300), np.inf)
    j = np.searchsorted(z, zs, side='left')
    term = a * cpz[j] + 0.5 * (cpm[-1] - cpm[j])
    S = math.fsum((w * term).tolist()) + 0.5 * wagg + 0.5 * lost
    S *= (1 + infl)
    log(f"S <= {S:.13f}  (hf={hf}, hc={hc}, relative inflation {infl}, lost mass {lost:.2e})")
    return S

def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument('cert'); ap.add_argument('--histdir', default='..')
    ap.add_argument('--hf', type=float, default=3e-6); ap.add_argument('--hc', type=float, default=2e-5)
    ap.add_argument('--claim', default=None)
    a = ap.parse_args()
    c = json.load(open(a.cert))
    try:
        S = evaluate(c, a.histdir, a.hf, a.hc)
        claim = Fraction(a.claim or c['claimed_bound'])
        need(Fraction(S) < claim, f"claimed bound {float(claim)} not > S={S:.13f}")
        print(f"ACCEPT: S <= {S:.13f} < claim {float(claim)}; SOTA 0.489439341500339 margin {0.489439341500339 - S:.6e}", flush=True)
    except Reject as e:
        print(f"REJECT: {e}", flush=True); sys.exit(1)

if __name__ == '__main__':
    main()
