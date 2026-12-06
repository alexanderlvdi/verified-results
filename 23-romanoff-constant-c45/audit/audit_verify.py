#!/usr/bin/env python3
"""Independent auditor verifier for the C_45a (Romanoff) upper-density certificate.
No code shared with the solver. Mathematical basis (re-derived by the auditor):

 dbar(A) <= E_{a mod M}[ min(1/2, K * nu(a)/T) ],  K = (M/phi(M))/log 2,  nu(a)/T = density of r mod T
 with gcd(a-2^r, M) = 1, where T is any common period of 2^r mod q for every q in P.

 Each residue a mod q is an independent uniform coordinate (CRT), and nu/T = mean_r prod_q chi_q(r).
 Jensen (concavity of t -> min(1/2, K t)): for a fixed prime q, the q values of (a mod q) can be
 replaced, inside a group where nu is affine in that coordinate's indicators, by their average.
  * fractional unit q, ord d: factor 1 w.p. (q-d)/q, (1-1/d) w.p. d/q    (average over the d hit classes)
  * coupled prime q of ord d*l, gcd(d,l)=1, attached to modulus l: average over the d classes mod d with
    fixed class mod l -> point j mod l gets weight *(1-1/d)
  * pure prime of ord l: kills point j mod l exactly.
 With T0 and the cluster moduli l pairwise coprime, r mod T0 and r mod l_c are jointly uniform, so
 nu~/T = (nu0/T0) * prod_c X_c * prod_u F_u  with independent factors.
 Final bound E[min(1/2, K*Y0*Z)], Z = prod X_c prod F_u.  Further Jensen: merging atoms of the
 independent partial product Z into their conditional mean can only increase the bound (rigorous).
 Floating point: every quantity is a positive product/quotient/sum; relative error <= ~1e-11 total;
 we inflate the final bound by (1 + 1e-8).
"""
import sys, json, gzip, hashlib, math, time
from fractions import Fraction
from math import gcd
import numpy as np
import sympy

T_START = time.time()
SOTA = Fraction(489439341500339, 10**15)
PUB_SHA = "faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046"


def log(*a):
    print(f"[{time.time()-T_START:6.1f}s]", *a, flush=True)


class Bad(Exception):
    pass


def req(cond, msg):
    if not cond:
        raise Bad(msg)


def order2(q):
    return int(sympy.n_order(2, q))


def lcm(a, b):
    return a // gcd(a, b) * b


# ---------- cluster distribution (auditor's own DP) ----------
def cluster_dist(l, pure, coup):
    """Distribution of X = (sum_{j mod l} w_j)/l as {Fraction X: count}, total count = prod q.
    State: sorted tuple of weights of points touched so far (0 = killed)."""
    states = {(): 1}
    for q in pure:
        nxt = {}
        for s, c in states.items():
            free = l - len(s)
            def add(k, v):
                nxt[k] = nxt.get(k, 0) + v
            add(s, c * (q - l))                         # a mod q not a power of 2
            for i in range(len(s)):                     # hits an already touched point
                add(tuple(sorted(s[:i] + (Fraction(0),) + s[i+1:])), c)
            if free:
                add(tuple(sorted(s + (Fraction(0),))), c * free)
        states = nxt
    for q, d in coup:
        f = Fraction(d - 1, d)
        nxt = {}
        for s, c in states.items():
            free = l - len(s)
            def add(k, v):
                nxt[k] = nxt.get(k, 0) + v
            add(s, c * (q - d * l))
            for i in range(len(s)):
                add(tuple(sorted(s[:i] + (s[i] * f,) + s[i+1:])), c * d)
            if free:
                add(tuple(sorted(s + (f,))), c * d * free)
        states = nxt
    out = {}
    for s, c in states.items():
        x = (Fraction(l - len(s)) + sum(s, Fraction(0))) / l
        out[x] = out.get(x, 0) + c
    tot = 1
    for q in list(pure) + [q for q, _ in coup]:
        tot *= q
    req(sum(out.values()) == tot, "cluster mass")
    return out, tot


# ---------- toy brute-force check of the whole inequality chain ----------
def toy_chain(base, l, pure, coup, frac):
    P = base + pure + [q for q, _ in coup] + frac
    ords = {q: order2(q) for q in P}
    T = 1
    for q in P:
        T = lcm(T, ords[q])
    T0 = 1
    for q in base:
        T0 = lcm(T0, ords[q])
    M = 1
    for q in P:
        M *= q
    # exact nu(a)/T over all a mod M, directly from the definition gcd(a-2^r, M) = 1
    a = np.arange(M, dtype=np.int64)
    cnt = np.zeros(M, dtype=np.int64)
    for r in range(T):
        cnt += (np.gcd(a - pow(2, r, M), M) == 1)
    exact = {}
    for v, c in zip(*np.unique(cnt, return_counts=True)):
        exact[Fraction(int(v), T)] = int(c)
    # model
    M0 = 1
    for q in base:
        M0 *= q
    b = np.arange(M0, dtype=np.int64); c0 = np.zeros(M0, dtype=np.int64)
    for r in range(T0):
        c0 += (np.gcd(b - pow(2, r, M0), M0) == 1)
    model = {}
    for v, c in zip(*np.unique(c0, return_counts=True)):
        model[Fraction(int(v), T0)] = int(c)
    facs = [cluster_dist(l, pure, coup)[0]] if (pure or coup) else []
    for q in frac:
        d = ords[q]; facs.append({Fraction(1): q - d, Fraction(d - 1, d): d})
    for f in facs:
        nm = {}
        for x, c in model.items():
            for y, e in f.items():
                nm[x * y] = nm.get(x * y, 0) + c * e
        model = nm
    req(sum(exact.values()) == sum(model.values()) == M, "toy mass")
    req(sum(v * c for v, c in exact.items()) == sum(v * c for v, c in model.items()), "toy mean")
    for C in sorted(set(exact) | set(model)):
        lhs = sum(min(C, v) * c for v, c in exact.items())
        rhs = sum(min(C, v) * c for v, c in model.items())
        req(lhs <= rhs, f"toy Jensen chain fails C={C} {base} {l} {pure} {coup} {frac}")
    return T, T0


def self_tests():
    # orders not dividing T0, coupled primes, fractional units, pure kills
    toy_chain([3], 5, [31], [(11, 2)], [13])          # T0=2; 11 ord 10 = 2*5; 13 ord 12
    toy_chain([7], 5, [], [(11, 2), (151, 3)], [])    # 151 ord 15 = 3*5, two coupled
    toy_chain([5], 3, [7], [(151, 5)], [17])          # 17 ord 8, T0=4
    toy_chain([3, 5], 7, [127], [], [11])             # 11 ord 10 not dividing T0=4
    log("toy brute-force chain checks passed (exact rationals)")


# ---------- main certificate check ----------
def verify(cert, hist_path, verbose=True, h=None):
    if h is None:
        h = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-4
    base = [int(q) for q in cert['base']]
    T0 = int(cert['T0'])
    clusters = {int(k): [int(q) for q in v] for k, v in cert['clusters'].items()}
    coupled = {int(k): [(int(q), int(d)) for q, d in v] for k, v in cert.get('coupled', {}).items()}
    frac = [(int(q), int(d)) for q, d in cert['frac_units']]
    req(not cert.get('superclusters'), "superclusters not supported by auditor")
    allp = base + [q for v in clusters.values() for q in v] + [q for v in coupled.values() for q, _ in v] + [q for q, _ in frac]
    req(len(allp) == len(set(allp)), "duplicate prime")
    for q in allp:
        req(q > 2 and sympy.isprime(q), f"{q} not an odd prime")
    # base period
    t = 1
    for q in base:
        t = lcm(t, order2(q))
    req(t == T0, f"T0 mismatch: lcm={t} cert={T0}")
    moduli = sorted(set(clusters) | set(coupled))
    for l in moduli:
        req(l > 1 and gcd(l, T0) == 1, f"modulus {l} not coprime to T0")
    for i in range(len(moduli)):
        for j in range(i):
            req(gcd(moduli[i], moduli[j]) == 1, f"moduli {moduli[i]},{moduli[j]} not coprime")
    for l, v in clusters.items():
        for q in v:
            req(order2(q) == l, f"pure prime {q}: ord {order2(q)} != {l}")
    for l, v in coupled.items():
        for q, d in v:
            req(d > 1 and gcd(d, l) == 1, f"coupled {q}: d={d} invalid for l={l}")
            req(order2(q) == d * l, f"coupled {q}: ord {order2(q)} != {d}*{l}")
    for q, d in frac:
        req(d > 1 and order2(q) == d, f"frac {q}: ord {order2(q)} != {d}")
    if verbose:
        log(f"structure OK: {len(allp)} distinct odd primes, base {len(base)}, moduli {len(moduli)}, frac {len(frac)}")

    # histogram
    raw = gzip.open(hist_path, 'rb').read()
    req(hashlib.sha256(raw).hexdigest() == cert['hist_sha256'] == PUB_SHA, "histogram sha256 != published")
    vals, cnts, agg = [], [], None
    for line in raw.decode().split('\n'):
        if not line:
            continue
        if line.startswith('#'):
            p = line.split(); req(p[1] == 'above', "agg"); agg = [int(x) for x in p[2:6]]; continue
        x, y = line.split(); vals.append(int(x)); cnts.append(int(y))
    req(agg is not None, "no aggregate")
    cut, acnt, asum, asq = agg
    req(all(vals[i] < vals[i+1] for i in range(len(vals)-1)) and vals[-1] <= cut and vals[0] >= 0, "hist order")
    M0 = 1
    for q in base:
        M0 *= q
    mass = sum(cnts) + acnt
    s1 = sum(v * c for v, c in zip(vals, cnts)) + asum
    s2 = sum(v * v * c for v, c in zip(vals, cnts)) + asq
    req(mass == M0, "hist mass != M0")
    e1 = T0
    for q in base:
        e1 *= q - 1
    req(s1 == e1, "hist first moment")
    # second moment: sum_{r,s mod T0} prod_q (q - 2 + [ord_q | r-s]) = T0 * sum_{g | T0} phi(T0/g) prod(...)
    ords = [order2(q) for q in base]
    e2 = 0
    for g in sympy.divisors(T0):
        pr = 1
        for q, o in zip(base, ords):
            pr *= (q - 1) if g % o == 0 else (q - 2)
        e2 += int(sympy.totient(T0 // g)) * pr
    e2 *= T0
    req(s2 == e2, "hist second moment")
    req(acnt * cut < asum <= acnt * T0, "aggregate consistency")
    if verbose:
        log(f"histogram OK: sha, mass, 1st & 2nd moment ({len(vals)} bins, aggregate {acnt} classes above {cut})")

    # constant K = prod q/(q-1) / lambda, lambda = float(log 2) < log 2  (checked)
    lam = Fraction(math.log(2))
    req(lam < Fraction(6931471805599453094, 10**19), "lambda")
    req(lam > Fraction(6931471805599452, 10**16), "lambda sanity")
    num, den = 1, 1
    for q in allp:
        num *= q; den *= q - 1
    Kfr = Fraction(num, den) / lam
    K = float(Kfr) * (1 + 1e-15)

    # factor distributions as (probabilities, values) float arrays
    factors = []
    for q, d in frac:
        factors.append((np.array([(q - d) / q, d / q]), np.array([1.0, (d - 1) / d])))
    meanprod = Fraction(1)
    for l in moduli:
        dist, tot = cluster_dist(l, clusters.get(l, []), coupled.get(l, []))
        xs = sorted(dist)
        mean = sum(x * c for x, c in dist.items()) / tot
        qs = clusters.get(l, []) + [q for q, _ in coupled.get(l, [])]
        em = Fraction(1)
        for q in qs:
            em *= Fraction(q - 1, q)
        req(mean == em, f"cluster {l} mean identity")   # mean of X_c = prod (1-1/q)
        factors.append((np.array([dist[x] / tot for x in xs]), np.array([float(x) for x in xs])))
    if verbose:
        log(f"factor tables built: {len(factors)} independent factors")

    # Z distribution with Jensen (mean-preserving) bucket merging in log space
    c = 0.5
    lowkey = math.floor(math.log(c / K) / h) - 1
    W = np.array([1.0]); V = np.array([1.0])
    # order: high-variance factors last is irrelevant for rigour; process as listed
    for p, x in factors:
        W2 = np.concatenate([W * pk for pk in p]); V2 = np.concatenate([V * xk for xk in x])
        keep = W2 > 0
        W2, V2 = W2[keep], V2[keep]
        key = np.floor(np.log(np.maximum(V2, 1e-300)) / h).astype(np.int64)
        np.maximum(key, lowkey, out=key)
        key -= lowkey
        Wn = np.bincount(key, weights=W2); WVn = np.bincount(key, weights=W2 * V2)
        nz = Wn > 0
        W = Wn[nz]; V = WVn[nz] / Wn[nz]
    if verbose:
        log(f"Z distribution: {len(W)} merged atoms, total prob {W.sum():.15f}")
    order = np.argsort(V); V = V[order]; W = W[order]
    cumW = np.cumsum(W[::-1])[::-1]          # sum_{i>=k} W
    cumWV = np.concatenate([[0.0], np.cumsum(W * V)])  # sum_{i<k} W V
    y = np.array(vals, dtype=np.float64) / T0
    pc = np.array([float(x) for x in cnts]) / float(M0)   # counts up to ~1e75: float ok (relative 1e-16)
    with np.errstate(divide='ignore'):
        thr = np.where(y > 0, c / (K * y), np.inf)
    k = np.searchsorted(V, thr, side='left')            # atoms with V >= thr -> capped
    capped = np.where(k < len(V), cumW[np.minimum(k, len(V) - 1)], 0.0)
    lin = K * y * cumWV[k]
    S_main = float(np.sum(pc * (c * capped + lin)))
    S_agg = 0.5 * acnt / M0
    S = (S_main + S_agg) * (1 + 1e-8)
    Sfr = Fraction(S)
    if verbose:
        log(f"rigorous upper bound S <= {S:.15f}  (h={h})")
    return Sfr


def main():
    path = sys.argv[1]; hist = sys.argv[2]
    cert = json.load(open(path))
    S = verify(cert, hist)
    claimed = Fraction(cert['claimed_bound'])
    print(f"RESULT S={float(S):.15f} claimed={float(claimed)} below_claim={S < claimed} below_SOTA={S < SOTA} margin_vs_SOTA={float(SOTA - S):.6e}", flush=True)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--selftest':
        self_tests()
    else:
        main()
