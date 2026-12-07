#!/usr/bin/env python3
"""Standalone rigorous verifier (round 3: merged-atom evaluation + Jensen fractional units) for a Romanoff upper-density certificate (C_45a).

Written from scratch; imports nothing from solver/.  Inequality (Erdos obstruction):
    dbar(A) <= sum_{a mod M} min( 1/(2M), nu(a) / (T phi(M) log 2) ),
    nu(a) = #{ r mod T : gcd(a - 2^r, M) = 1 },  M = prod P, T = lcm ord_q(2).
P = base (exact published nu0 histogram over a mod M0, period T0) + clusters (primes sharing an
odd prime order l, l coprime to T0 and to the other cluster orders).  By CRT, nu = nu0 * prod_c nu_c.

Rigour notes:
 * log 2 is replaced by a rational lambda < log 2 (only enlarges every small term).
 * Each (class, atom) pair is assigned to the "small" branch nu/(T phi lambda) or to the "trivial"
   branch 1/(2M).  Since min(x,y) <= x and min(x,y) <= y, ANY assignment gives an upper bound;
   floats are used only to choose the assignment, all summation is exact integer arithmetic.
 * The aggregate line of base classes with nu0 > cut is charged the trivial term 1/(2M).

ROUND 3 (Jensen-averaged "fractional" primes).  A prime q with ord_q(2) = d*m, d | T0, d > 1, and m = 1 or m a
cluster modulus (prime l coprime to T0 and to all other unit moduli) is admitted without enlarging T:
 T = lcm(T0, unit moduli) is unchanged.  For a in a fixed residue class modulo M/q, the q residues of a mod q
 split as: q - d*m residues (a not a power of 2 mod q) kill nothing; for each (a0 mod d, j mod m) exactly one
 residue kills the r with r = a0 mod d and r = j mod m.  nu(a) = sum_{r0 in S0} sum_j W_j(r0) is an affine
 function of the indicators [r0 = a0 mod d] that this prime controls (each prime enters as one 0/1 factor),
 and t -> min(1/(2M), t/(T phi lambda)) is concave, so averaging over the d choices of a0 (Jensen) gives
   sum_{a0} min(.., nu_{a0}) <= d * min(.., mean_{a0} nu_{a0}),
 and the mean replaces the factor [r0 != a0 mod d] by (1 - 1/d).  Applying this successively to every
 fractional prime yields nu~ = nu0 * prod_units nu~_c with nu~_c = sum_j (0 if a pure prime kills j else
 prod_{coupled primes hitting j} (1-1/d)), counted with multiplicity d per hit; for m = 1 the unit factor is
 1 (q-d classes) or 1-1/d (d classes).  The exact rational unit tables are checked to have total mass
 prod q and first moment l*prod(q-1) (the Jensen mean identity), and a brute-force toy instance checks
 sum_a min(C, nu(a)) <= sum min(C, nu~) for many C.
ROUND 4 (orders need not divide T0; super-clusters dissolved).  The Jensen step above never uses d | T0:
 take T = lcm of ALL orders (base, clusters, coupled d*l, fractional d).  The base factor depends on r mod T0,
 the unit factors of cluster l on r mod l, and every averaged prime's factor becomes constant (fractional) or a
 function of r mod l only (coupled, requires gcd(d, l) = 1 so that its hit set is the CRT product of a class mod d
 and a class mod l).  Hence nu~(a)/T = (nu0/T0) * prod_c (nu~_c/l): the factor T/(T0 prod l) cancels between nu and
 T in nu/(T phi lambda), and the evaluation below (which works with nu/T) is unchanged.  A prime q of any order
 d > 1 can therefore be a fractional unit, and a coupled prime needs only ord_q(2) = d*l with gcd(d, l) = 1 (d may
 contain other cluster moduli; e.g. the old super-cluster primes of order l1*l2 become coupled primes of cluster
 l2 with d = l1).  Exact brute-force toy instances with orders NOT dividing T0 are checked in self_test_round4().
ROUND 5: optional per-unit exact Jensen pre-merge (cert field unit_delta), see evaluate().
Usage: python3 verify_win.py CERT.json [--quiet] [--controls]
"""
import gzip, hashlib, json, math, sys, time
from fractions import Fraction
from math import gcd, prod
import numpy as np
import resource
resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3, 4 * 1024**3))

SOTA = Fraction(489439341500339, 10**15)
T0_GLOBAL = 12252240


class CertError(Exception):
    pass


def need(c, msg):
    if not c:
        raise CertError(msg)


def isprime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor_small(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1; n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def mult_order2(q):
    n = q - 1
    for p in factor_small(q - 1):
        while n % p == 0 and pow(2, n // p, q) == 1:
            n //= p
    need(pow(2, n, q) == 1, "order computation failed")
    return n


def log2_lo(k=60):
    # log 2 = sum_{j>=1} 1/(j 2^j)  (series of -log(1-1/2)); partial sums are lower bounds.
    return sum(Fraction(1, j * 2**j) for j in range(1, k + 1))


def cluster_counts(l, qs):
    """Return {nu_c: number of b mod prod(qs)} where nu_c = #{r mod l : b_i != 2^r mod q_i for all i}.
    Inclusion over the set of r killed: state = number of distinct killed r in Z/l."""
    # vector indexed by killed count k
    v = [0] * (l + 1); v[0] = 1
    for q in qs:
        w = [0] * (l + 1)
        for k in range(l + 1):
            if v[k] == 0:
                continue
            w[k] += v[k] * (q - l)          # b_i not a power of 2 mod q (incl. 0)
            w[k] += v[k] * k                 # b_i = 2^r with r already killed
            if k < l:
                w[k + 1] += v[k] * (l - k)   # b_i = 2^r for a new r
        v = w
    out = {l - k: c for k, c in enumerate(v) if c}
    need(sum(out.values()) == prod(qs), "cluster count total")
    return out


def cluster_brute(l, qs):
    from itertools import product as iprod
    pw = [{pow(2, r, q): r for r in range(l)} for q in qs]
    out = {}
    for b in iprod(*[range(q) for q in qs]):
        killed = {pw[i][b[i]] for i in range(len(qs)) if b[i] in pw[i]}
        out[l - len(killed)] = out.get(l - len(killed), 0) + 1
    return out


def self_test():
    for l, qs in [(3, [7]), (5, [31]), (11, [23, 89]), (4, [5]), (3, [7, 7])]:
        need(cluster_counts(l, qs) == cluster_brute(l, qs), f"self-test cluster {l} {qs}")
    need(log2_lo() < Fraction(6931471805599453, 10**16) + Fraction(1, 10**16), "log2 lower sanity")
    need(abs(float(log2_lo()) - math.log(2)) < 1e-15, "log2 series")
    # direct tiny check of the CRT factorisation nu = nu0 * nu_c on base {3,5}, cluster l=11? (11 not
    # coprime-safe with T0=4)  -> base {7} (T0=3), cluster {31} (l=5)
    T0, M0, qs = 3, 7, [31]
    for a in range(7 * 31):
        nu = sum(1 for r in range(15) if gcd(a - pow(2, r, 7 * 31), 7 * 31) == 1)
        nu0 = sum(1 for r in range(3) if (a - pow(2, r, 7)) % 7)
        nuc = sum(1 for r in range(5) if (a - pow(2, r, 31)) % 31)
        need(nu == nu0 * nuc, "CRT factorisation self-test")



def killed_dist(l, qs):
    """{k: count of b mod prod(qs)}: k = number of distinct r mod l with b_i = 2^r mod q_i."""
    v = {0: 1}
    for q in qs:
        w = {}
        for k, c in v.items():
            w[k] = w.get(k, 0) + c * (q - l) + c * k
            if k < l:
                w[k + 1] = w.get(k + 1, 0) + c * (l - k)
        v = w
    return v


def super_counts(L, l1, q1, l2, q2, qc):
    """Super-cluster of modulus L = l1*l2: primes q1 (order l1), q2 (order l2), qc (order L).
    nu = #{r mod L : r mod l1 not killed by q1, r mod l2 not killed by q2, r not killed by qc}.
    Killed-by-q1/q2 points: cov = k1*l2 + k2*l1 - k1*k2.  qc primes kill points of Z/L; j = number
    of distinct killed points outside the covered set; nu = L - cov - j."""
    c1 = killed_dist(l1, q1); c2 = killed_dist(l2, q2); out = {}
    for k1, a in c1.items():
        for k2, b in c2.items():
            cov = k1 * l2 + k2 * l1 - k1 * k2
            v = {0: a * b}
            for q in qc:
                w = {}
                for j, c in v.items():
                    w[j] = w.get(j, 0) + c * (q - L) + c * (cov + j)
                    if L - cov - j > 0:
                        w[j + 1] = w.get(j + 1, 0) + c * (L - cov - j)
                v = w
            for j, c in v.items():
                out[L - cov - j] = out.get(L - cov - j, 0) + c
    need(sum(out.values()) == prod(q1 + q2 + qc), "super count total")
    return out


def super_brute(L, l1, q1, l2, q2, qc):
    from itertools import product as iprod
    qs = q1 + q2 + qc; ords = [l1] * len(q1) + [l2] * len(q2) + [L] * len(qc)
    pw = [{pow(2, r, q): r for r in range(o)} for q, o in zip(qs, ords)]
    out = {}
    for b in iprod(*[range(q) for q in qs]):
        nu = sum(1 for r in range(L) if all(not (b[i] in pw[i] and pw[i][b[i]] == r % ords[i])
                                            for i in range(len(qs))))
        out[nu] = out.get(nu, 0) + 1
    return out


def self_test_super():
    for args in [(15, 3, [7], 5, [31], [151]), (10, 2, [3], 5, [31], [11, 11]), (6, 2, [3], 3, [7, 7], []),
                 (10, 2, [], 5, [31], [11]), (15, 3, [7, 7], 5, [], [151])]:
        need(super_counts(*args) == super_brute(*args), f"self-test super {args}")
    # CRT: nu over modulus 7*31*151 with T=15 equals the direct definition (spot check)
    for a in range(0, 7 * 31 * 151, 97):
        nu = sum(1 for r in range(15) if gcd(a - pow(2, r, 7 * 31 * 151), 7 * 31 * 151) == 1)
        nu2 = sum(1 for r in range(15) if (a - pow(2, r % 3, 7)) % 7 and (a - pow(2, r % 5, 31)) % 31
                  and (a - pow(2, r, 151)) % 151)
        need(nu == nu2, "super CRT self-test")


_CC_MEMO = {}


def coupled_counts(l, pure, coup):
    """Memoized wrapper (pure function of its arguments; the memo only avoids recomputing identical
    exact tables when the negative controls re-evaluate the same clusters)."""
    key = (l, tuple(pure), tuple(tuple(x) for x in coup))
    if key not in _CC_MEMO:
        _CC_MEMO[key] = _coupled_counts(l, list(pure), [tuple(x) for x in coup])
    return dict(_CC_MEMO[key])


def _coupled_counts(l, pure, coup):
    """Exact table {nu~ (Fraction): count} for a cluster of modulus l with pure primes (order l) and
    coupled primes (q, d) of order d*l, Jensen-averaged over r mod d.  State: (#killed, sorted weights of
    partially hit points)."""
    st = {(0, ()): 1}
    for q in pure:
        new = {}
        for (k, par), c in st.items():
            un = l - k - len(par)
            for key, w in [((k, par), c * (q - l + k))] + ([((k + 1, par), c * un)] if un else []) + \
                    [((k + 1, par[:i] + par[i + 1:]), c) for i in range(len(par))]:
                new[key] = new.get(key, 0) + w
        st = new
    for q, d in coup:
        f = Fraction(d - 1, d); new = {}
        for (k, par), c in st.items():
            un = l - k - len(par)
            moves = [((k, par), c * (q - d * l + d * k))]
            if un:
                moves.append(((k, tuple(sorted(par + (f,)))), c * d * un))
            for i in range(len(par)):
                moves.append(((k, tuple(sorted(par[:i] + (par[i] * f,) + par[i + 1:]))), c * d))
            for key, w in moves:
                new[key] = new.get(key, 0) + w
        st = new
    out = {}
    for (k, par), c in st.items():
        nu = Fraction(l - k - len(par)) + sum(par, Fraction(0))
        out[nu] = out.get(nu, 0) + c
    allq = list(pure) + [q for q, _ in coup]
    need(sum(out.values()) == prod(allq), "coupled count total")
    need(sum(v * c for v, c in out.items()) == l * prod(q - 1 for q in allq), "coupled Jensen mean identity")
    return out


def coupled_brute(l, pure, coup):
    from itertools import product as iprod
    qs = list(pure) + [q for q, _ in coup]; ords = [l] * len(pure) + [d * l for _, d in coup]
    ds = [1] * len(pure) + [d for _, d in coup]
    pw = [{pow(2, r, q): r for r in range(o)} for q, o in zip(qs, ords)]
    out = {}
    for b in iprod(*[range(q) for q in qs]):
        w = [Fraction(1)] * l
        for i in range(len(qs)):
            if b[i] in pw[i]:
                j = pw[i][b[i]] % l
                w[j] = Fraction(0) if ds[i] == 1 else w[j] * Fraction(ds[i] - 1, ds[i])
        nu = sum(w, Fraction(0))
        out[nu] = out.get(nu, 0) + 1
    return out


def self_test_jensen():
    # DP == brute force (averaged weights)
    for args in [(5, [31], [(11, 2)]), (5, [], [(11, 2), (41, 4)]), (5, [31], [(151, 3), (11, 2)]),
                 (3, [7], [(19, 6), (73, 3)])]:
        need(coupled_counts(*args) == coupled_brute(*args), f"self-test coupled {args}")
    # Jensen inequality on a toy instance: base {7,5} (T0=12), cluster l=5 {31}, coupled 11 (ord 10),
    # fractional 13 (ord 12).  exact sum_a min(C, nu(a)) <= sum over model of min(C, nu~), exact rationals.
    base, l, pure, coup, fr = [7, 5], 5, [31], [(11, 2)], [(13, 12)]
    allq = base + pure + [q for q, _ in coup] + [q for q, _ in fr]
    T = 60; M = prod(allq)
    a = np.arange(M, dtype=np.int64); nu = np.zeros(M, np.int64)
    for r in range(T):
        ok = np.ones(M, bool)
        for q in allq:
            ok &= (a - pow(2, r, q)) % q != 0
        nu += ok
    exact = {}
    for v in nu.tolist():
        exact[v] = exact.get(v, 0) + 1
    nu0 = {}
    for x in range(35):
        v = sum(1 for r in range(12) if (x - pow(2, r, 7)) % 7 and (x - pow(2, r, 5)) % 5)
        nu0[v] = nu0.get(v, 0) + 1
    model = {Fraction(v * 1): c for v, c in nu0.items()}
    for tab in (coupled_counts(l, pure, coup), {Fraction(1): 13 - 12, Fraction(11, 12): 12}):
        nm = {}
        for v, c in model.items():
            for w, e in tab.items():
                nm[v * w] = nm.get(v * w, 0) + c * e
        model = nm
    need(sum(model.values()) == M == sum(exact.values()), "toy mass")
    for C in [Fraction(k, 7) for k in range(1, 7 * 61, 5)]:
        lhs = sum(min(C, v) * c for v, c in exact.items()); rhs = sum(min(C, v) * c for v, c in model.items())
        need(lhs <= rhs, f"toy Jensen inequality fails at C={C}")


def _ord_bf(q):
    n, x = 1, 2 % q
    while x != 1:
        x = x * 2 % q; n += 1
    return n


def toy_round4(base, cl, pure, coup, frac):
    """Exact brute force over all a mod M of nu(a)/T (T = lcm of all orders) versus the product model
    (nu0/T0) * (cluster factor/l) * prod fractional factors; checks equal mass and
    sum min(C, exact) <= sum min(C, model) for every C in the union of attained values."""
    from itertools import product as iprod
    P = base + pure + [q for q, _ in coup] + frac
    T = 1
    for q in P:
        T = T * _ord_bf(q) // gcd(T, _ord_bf(q))
    T0 = 1
    for q in base:
        T0 = T0 * _ord_bf(q) // gcd(T0, _ord_bf(q))
    for q, d in coup:
        need(_ord_bf(q) == d * cl and gcd(d, cl) == 1, "toy coupled order")
    pw = {q: {pow(2, r, q): r for r in range(_ord_bf(q))} for q in P}
    vals, model = [], []
    nb, npu, nco = len(base), len(pure), len(coup)
    for a in iprod(*[range(q) for q in P]):
        cnt = sum(1 for r in range(T) if all(a[i] != pow(2, r, P[i]) for i in range(len(P))))
        vals.append(Fraction(cnt, T))
        n0 = Fraction(sum(1 for r in range(T0) if all(a[i] != pow(2, r, base[i]) for i in range(nb))), T0)
        cf = Fraction(0)
        for j in range(cl):
            if any(a[nb + i] in pw[q] and pw[q][a[nb + i]] % cl == j for i, q in enumerate(pure)):
                continue
            w = Fraction(1)
            for i, (q, d) in enumerate(coup):
                h = a[nb + npu + i]
                if h in pw[q] and pw[q][h] % cl == j:
                    w *= Fraction(d - 1, d)
            cf += w
        ff = Fraction(1)
        for i, q in enumerate(frac):
            if a[nb + npu + nco + i] in pw[q]:
                o = _ord_bf(q); ff *= Fraction(o - 1, o)
        model.append(n0 * cf / cl * ff)
    need(sum(vals) == sum(model), "toy4 mass/mean identity")
    for C in sorted(set(vals) | set(model)):
        need(sum(min(C, v) for v in vals) <= sum(min(C, v) for v in model), f"toy4 Jensen fails at C={C}")
    return T, T0


def self_test_round4():
    # orders NOT dividing T0: frac 11 (ord 10) with T0=4; coupled 11 (d=2) with T0=3; frac 13 (ord 12) with T0=2;
    # dissolved super-cluster: cluster 3 {7}, prime 31 has order 5 = 'd'; 151 (ord 15) coupled on l=3 with d=5.
    for args in [([3, 5], 5, [31], [], [11]), ([7], 5, [31], [(11, 2)], []), ([3], 3, [7], [], [13]),
                 ([3], 5, [31], [(11, 2)], [13]), ([5], 3, [7], [(151, 5)], [])]:
        T, T0 = toy_round4(*args)
        need(T % T0 == 0, "toy4 T")


def load_hist(path, sha):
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
        nus.append(int(a)); dels.append(int(b))
    need(all(nus[i] < nus[i + 1] for i in range(len(nus) - 1)), "histogram not strictly sorted")
    return nus, dels, agg


def moments_expected(base):
    """Sum over a mod M0 of nu0(a) and nu0(a)^2, from the residue conditions directly."""
    T0 = 1
    for q in base:
        T0 = T0 * mult_order2(q) // gcd(T0, mult_order2(q))
    M0 = prod(base)
    m1 = T0 * prod(q - 1 for q in base)
    # sum nu0^2 = sum_{r,r'} #{a: a != 2^r,2^r' mod q all q} = T0 * sum_{t mod T0} prod_q (q - 1 - [ord_q !| t])
    # group t by g = gcd(t, T0): #t = phi(T0/g)
    f = factor_small(T0)
    divs = [1]
    for p, e in f.items():
        divs = [d * p**i for d in divs for i in range(e + 1)]

    def phi(n):
        r = n
        for p in factor_small(n):
            r = r // p * (p - 1)
        return r
    ords = [mult_order2(q) for q in base]
    m2 = 0
    for g in divs:
        m2 += phi(T0 // g) * prod(q - 1 - (0 if g % o == 0 else 1) for q, o in zip(base, ords))
    return T0, M0, m1, T0 * m2


# ---------------------------------------------------------------------------------------------
# Round 2 evaluation: merged cluster atoms.
#   Cluster classes (b_c)_c are partitioned into groups g.  For each group we keep
#   P_g = #g / Mc  and  U_g = sum_{b in g} prod_c nu_c(b) / (Lc * phic)   (Mc, Lc, phic = products).
#   Sound because for any fixed base class, sum_{b in g} min(x_b, y_b) <= min(sum x_b, sum y_b).
#   P_g, U_g are computed in float64 with all quantities normal (> 1e-280); every op is a
#   correctly rounded product/division or a sequential sum of nonnegative terms, so the exact value
#   is <= computed / (1-u)^E with E counted below (u = 2^-53).  Groups with P_g < 1e-30 or
#   U_g < 1e-280 are dropped and charged the trivial bound P/2 (<= 1.01e-30/2 each).
#   Final summation is exact (Fraction) on the float values.
U53 = Fraction(1, 2**53)
DROP_P = 1e-30


def evaluate(cert, quiet=False):
    t0 = time.time()
    base = cert['base']
    clusters = {int(k): v for k, v in cert['clusters'].items()}
    need(len(clusters) == len(cert['clusters']), "duplicate cluster key")
    allp = base + [q for v in clusters.values() for q in v]
    need(len(set(allp)) == len(allp), "duplicate prime")
    need(all(q > 2 and isprime(q) for q in allp), "non-(odd prime) in P")
    T0, M0, m1_exp, m2_exp = moments_expected(base)
    need(T0 == cert['T0'], f"T0 mismatch {T0}")
    ls = sorted(clusters)
    for l in ls:
        need(isprime(l), f"cluster order {l} not prime")
        need(gcd(l, T0) == 1, f"cluster order {l} not coprime to T0")
        need(len(clusters[l]) > 0, "empty cluster")
        for q in clusters[l]:
            need(mult_order2(q) == l, f"ord_{q}(2) != {l}")
    supers = cert.get('superclusters', [])
    moduli = list(ls)
    for sc in supers:
        L, l1, l2 = sc['L'], sc['l1'], sc['l2']
        need(isprime(l1) and isprime(l2) and l1 != l2 and L == l1 * l2, f"bad super modulus {L}")
        need(gcd(L, T0) == 1, f"super modulus {L} not coprime to T0")
        need(len(sc['qc']) > 0, "super without composite-order prime")
        for key, o in (('q1', l1), ('q2', l2), ('qc', L)):
            for q in sc[key]:
                need(mult_order2(q) == o, f"ord_{q}(2) != {o}")
        moduli.append(L)
        allp += sc['q1'] + sc['q2'] + sc['qc']
    coupled = {int(k): v for k, v in cert.get('coupled', {}).items()}
    need(len(coupled) == len(cert.get('coupled', {})), "duplicate coupled key")
    for l, lst in coupled.items():
        need(isprime(l) and gcd(l, T0) == 1, f"coupled modulus {l} not a prime coprime to T0")
        need(len(lst) > 0, "empty coupled list")
        for q, d in lst:
            need(d > 1 and gcd(d, l) == 1, f"coupled d={d} not coprime to modulus {l}")
            need(mult_order2(q) == d * l, f"ord_{q}(2) != {d}*{l}")
            allp.append(q)
        if l not in clusters:
            moduli.append(l)
    for q, d in cert.get('frac_units', []):
        need(d > 1, f"fractional unit d={d} must be > 1")
        need(mult_order2(q) == d, f"ord_{q}(2) != {d}")
        allp.append(q)
    for i in range(len(moduli)):
        for j in range(i):
            need(gcd(moduli[i], moduli[j]) == 1, f"cluster moduli {moduli[i]},{moduli[j]} not coprime")
    need(len(set(allp)) == len(allp), "duplicate prime (incl. super-clusters)")
    need(all(q > 2 and isprime(q) for q in allp), "non-(odd prime) in P")
    nus, dels, agg = load_hist(cert['hist'], cert['hist_sha256'])
    cut, acnt, asum, asq = agg
    need(sum(dels) + acnt == M0, "histogram mass != M0")
    need(nus[-1] <= cut, "bins above cut")
    need(sum(n * d for n, d in zip(nus, dels)) + asum == m1_exp, "first moment mismatch")
    need(sum(n * n * d for n, d in zip(nus, dels)) + asq == m2_exp, "second moment mismatch")
    need(asum > cut * acnt or acnt == 0, "aggregate not above cut")
    if not quiet:
        print(f"[{time.time()-t0:.1f}s] histogram sha/mass/moments OK: {len(nus)} bins, T0={T0};"
              f" {len(ls)} clusters, {len(allp)} primes")
    phi0 = prod(q - 1 for q in base)
    lam = log2_lo()
    delta = float(cert['merge_delta'])
    udelta = float(cert['unit_delta']) if cert.get('unit_delta') is not None else None
    P = np.array([1.0]); U = np.array([1.0])
    E = 0; ndrop = 0
    units = [(l, clusters[l] + [q for q, _ in coupled.get(l, [])],
              coupled_counts(l, clusters[l], [tuple(x) for x in coupled[l]]) if l in coupled
              else cluster_counts(l, clusters[l])) for l in ls]
    units += [(l, [q for q, _ in coupled[l]], coupled_counts(l, [], [tuple(x) for x in coupled[l]]))
              for l in sorted(coupled) if l not in clusters]
    units += [(1, [q], {Fraction(1): q - d, Fraction(d - 1, d): d}) for q, d in cert.get('frac_units', [])]
    units += [(sc['L'], sc['q1'] + sc['q2'] + sc['qc'],
               super_counts(sc['L'], sc['l1'], sc['q1'], sc['l2'], sc['q2'], sc['qc'])) for sc in supers]
    for l, qs, tab in units:
        Qc = prod(qs); Fc = prod(q - 1 for q in qs)
        items = [(v, c) for v, c in sorted(tab.items()) if v > 0]   # nu_c = 0 -> term exactly 0
        if udelta is not None and len(items) > 1:
            # ROUND 5: exact per-unit Jensen pre-merge.  Atoms of ONE unit whose values v lie in the same
            # log-bucket of width udelta are replaced by a single atom with the exact total count sum(c) and
            # the exact conditional mean sum(c v)/sum(c).  The unit's coordinate is independent of all other
            # coordinates and the summand is concave in v (others fixed), so this can only enlarge S.
            tot_c = sum(c for _, c in items); tot_vc = sum(v * c for v, c in items)
            grp = {}
            for v, c in items:
                kk = math.floor(math.log(float(v) / l) / udelta)
                g = grp.setdefault(kk, [0, Fraction(0)])
                g[0] += c; g[1] += c * v
            items = [(g[1] / g[0], g[0]) for _, g in sorted(grp.items())]
            need(sum(c for _, c in items) == tot_c and sum(v * c for v, c in items) == tot_vc,
                 "unit pre-merge mass/mean")
        hp = np.array([c / Qc for v, c in items])                # correctly rounded int/int
        hu = np.array([float(Fraction(c * v, l * Fc)) for v, c in items])   # correctly rounded rational
        need(np.all(hp > 0) and np.all(hu > 0), "cluster factor underflow")
        # chunked outer product (bounded memory); bins accumulate across chunks, and the per-bin
        # number of summands (mult) is accumulated too, so the rounding count E stays exact.
        csz = max(1, 2_000_000 // max(1, len(P)))
        if len(hp) <= csz:
            # single-chunk fast path (same bins, same rounding count): factor-major outer product, so the
            # keys form len(hp) already-sorted runs and a stable (timsort) argsort is near-linear.
            P2 = (hp[:, None] * P[None, :]).ravel(); U2 = (hu[:, None] * U[None, :]).ravel()
            keep = (P2 >= DROP_P) & (U2 >= 1e-280)
            ndrop += int((~keep).sum())
            P2 = P2[keep]; U2 = U2[keep]
            key = np.floor(np.log(U2 / P2) / delta).astype(np.int64)
            order = np.argsort(key, kind='stable'); ks = key[order]
            starts = np.flatnonzero(np.concatenate([[True], ks[1:] != ks[:-1]]))
            P = np.add.reduceat(P2[order], starts); U = np.add.reduceat(U2[order], starts)
            mult = int(np.diff(np.concatenate([starts, [len(ks)]])).max())
            need(len(P) <= 10**6, "state cap")
            E += 2 + mult
            continue
        AK = np.zeros(0, np.int64); AP = np.zeros(0); AU = np.zeros(0); AC = np.zeros(0, np.int64)
        for j0 in range(0, len(hp), csz):
            P2 = (P[:, None] * hp[None, j0:j0 + csz]).ravel(); U2 = (U[:, None] * hu[None, j0:j0 + csz]).ravel()
            keep = (P2 >= DROP_P) & (U2 >= 1e-280)
            ndrop += int((~keep).sum())
            P2 = P2[keep]; U2 = U2[keep]
            key = np.floor(np.log(U2 / P2) / delta).astype(np.int64)
            kk = np.concatenate([AK, key]); uk, inv = np.unique(kk, return_inverse=True)
            AC = np.bincount(inv, weights=np.concatenate([AC, np.ones(len(key), np.int64)])).astype(np.int64)
            AP = np.bincount(inv, weights=np.concatenate([AP, P2])); AU = np.bincount(inv, weights=np.concatenate([AU, U2]))
            AK = uk
        mult = int(AC.max())
        P = AP; U = AU
        need(len(P) <= 10**6, "state cap")
        E += 2 + mult          # factor rounding + product rounding + (mult-1) sum roundings
    need(np.all(P >= DROP_P * 0.5) and np.all(U > 0), "underflow in groups")
    if not quiet:
        print(f"[{time.time()-t0:.1f}s] merged groups: {len(P)}, dropped {ndrop}, E={E}")
    # base prefix sums (exact ints)
    HD = [0]; HDN = [0]
    for n, d in zip(nus, dels):
        HD.append(HD[-1] + d); HDN.append(HDN[-1] + d * n)
    nuf = np.array(nus, dtype=float)
    # small iff nu0 * U/(T0 phi0 lam) < P/(2 M0) ; floats only choose the branch
    C = float(Fraction(T0 * phi0, 2 * M0) * lam)
    idx = np.searchsorted(nuf, C * P / U, side='left')
    sm_num = Fraction(0); lg_num = Fraction(0)
    for p, uu, i in zip(P.tolist(), U.tolist(), idx.tolist()):
        if i:
            sm_num += Fraction(uu) * HDN[i]
        lg_num += Fraction(p) * (HD[-1] - HD[i])
    infl = 1 + 2 * E * U53
    need(E * U53 < Fraction(1, 2), "E too large")
    S = infl * (sm_num / (T0 * phi0 * lam) + lg_num / (2 * M0))
    S += Fraction(acnt, 2 * M0)                       # aggregate: trivial term, total P <= 1
    S += ndrop * Fraction(101, 100) * Fraction(DROP_P) / 2   # dropped groups: trivial bound
    if not quiet:
        print(f"[{time.time()-t0:.1f}s] rigorous evaluation done")
    return S, M0, T0


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    quiet = '--quiet' in sys.argv
    cert = json.load(open(args[0]))
    self_test(); self_test_super(); self_test_jensen(); self_test_round4()
    S, M, T = evaluate(cert, quiet)
    claimed = Fraction(cert['claimed_bound'])
    print(f"primes = {len(cert['base']) + sum(len(v) for v in cert['clusters'].values()) + sum(len(x['q1'] + x['q2'] + x['qc']) for x in cert.get('superclusters', [])) + sum(len(v) for v in cert.get('coupled', {}).values()) + len(cert.get('frac_units', []))}"
          f" (fractional units {len(cert.get('frac_units', []))}, coupled primes {sum(len(v) for v in cert.get('coupled', {}).values())})")
    print(f"rigorous upper sum S = {S.numerator * 10**30 // S.denominator + 1}e-30 (ceil, 30 digits)")
    need(S < claimed, f"claimed bound {claimed} not > S")
    need(claimed < SOTA, f"claimed bound {float(claimed)} does not beat SOTA {float(SOTA)}")
    print(f"PROVED: upper density < {cert['claimed_bound']} < SOTA 0.489439341500339 ;"
          f" margin vs SOTA = {float(SOTA - S):.6e}")
    return S


if __name__ == '__main__' and '--controls' not in sys.argv:
    t_start = time.time()
    try:
        main()
    except CertError as e:
        print("CERTIFICATE REJECTED:", e); sys.exit(1)
    print(f"total runtime {time.time() - t_start:.1f}s")


def controls(cert_path, S_main):
    """Adversarial negative controls: every one MUST be rejected."""
    import copy, os, tempfile
    base = json.load(open(cert_path))
    tmp = tempfile.mkdtemp()
    raw = gzip.open(base['hist'], 'rb').read().decode().splitlines()

    def tampered(fn, edit):
        lines = list(raw); edit(lines)
        data = ("\n".join(lines) + "\n").encode()
        p = os.path.join(tmp, fn)
        with gzip.open(p, 'wb', compresslevel=1) as f:
            f.write(data)
        return p, hashlib.sha256(data).hexdigest()

    def bump_delta(L):
        a, b = L[5].split(); L[5] = f"{a} {int(b) + 1}"

    def shift_nu(L):
        a, b = L[1000].split(); L[1000] = f"{int(a) + 1} {b}"

    def spread(L):   # move 1 class from bins i-1,i+1 into... keep mass & first moment, break 2nd
        i = 2000
        a0, b0 = L[i - 1].split(); a1, b1 = L[i].split(); a2, b2 = L[i + 1].split()
        need(int(a1) - int(a0) == int(a2) - int(a1), "spread control setup")
        L[i - 1] = f"{a0} {int(b0) - 1}"; L[i + 1] = f"{a2} {int(b2) - 1}"; L[i] = f"{a1} {int(b1) + 2}"
    p1, h1 = tampered('h1.gz', bump_delta)
    p2, h2 = tampered('h2.gz', shift_nu)
    p3, h3 = tampered('h3.gz', spread)
    cl = base['clusters']
    some_l = sorted(cl, key=int)[-1]
    C = []
    c = copy.deepcopy(base); c['hist'] = p1
    C.append(("tampered histogram, published sha kept", c))
    c = copy.deepcopy(base); c['hist'] = p1; c['hist_sha256'] = h1
    C.append(("class count +1, sha updated (mass check)", c))
    c = copy.deepcopy(base); c['hist'] = p2; c['hist_sha256'] = h2
    C.append(("bin nu0 shifted by +1, sha updated (moment check)", c))
    c = copy.deepcopy(base); c['hist'] = p3; c['hist_sha256'] = h3
    C.append(("counts spread, mass and first moment kept (2nd moment check)", c))
    c = copy.deepcopy(base); c['clusters']['359'] = c['clusters']['359'] + [727]
    C.append(("wrong prime 727 appended to order-359 cluster", c))
    c = copy.deepcopy(base); c['clusters']['17'] = [131071]
    C.append(("cluster order 17 divides T0", c))
    c = copy.deepcopy(base); c['base'] = c['base'] + [719]
    C.append(("duplicate prime 719 (base and cluster)", c))
    c = copy.deepcopy(base); c['clusters'][some_l] = c['clusters'][some_l] + [c['clusters'][some_l][0]]
    C.append((f"duplicate prime inside cluster {some_l}", c))
    c = copy.deepcopy(base); c['clusters']['439'] = [879]
    C.append(("composite 879 posing as prime", c))
    sc0 = base.get('superclusters', [])
    if sc0:
        c = copy.deepcopy(base); c['superclusters'][0]['qc'] = c['superclusters'][0]['qc'] + [1559]
        C.append(("super-cluster: prime 1559 (order 779) posing as order-%d prime" % sc0[0]['L'], c))
        c = copy.deepcopy(base); c['superclusters'][0]['L'] = sc0[0]['L'] * 7
        C.append(("super-cluster modulus not l1*l2", c))
        c = copy.deepcopy(base); c['clusters'][str(sc0[0]['l1'])] = [524287] if sc0[0]['l1'] == 19 else [2**31 - 1]
        C.append(("cluster order shares a factor with a super-cluster modulus", c))
        c = copy.deepcopy(base); c['superclusters'].append(copy.deepcopy(sc0[0]))
        C.append(("super-cluster duplicated", c))
    c = copy.deepcopy(base); c['T0'] = 12252240 * 19
    C.append(("wrong base period T0", c))
    c = copy.deepcopy(base); c['claimed_bound'] = str(Fraction(S_main.numerator * 10**12 // S_main.denominator, 10**12))
    C.append(("overclaimed bound (S floored at 12 digits)", c))
    c = copy.deepcopy(base)
    c['clusters'] = {k: v for k, v in json.load(open(cert_path))['clusters_s2026b'].items()}
    c['superclusters'] = []; c['coupled'] = {}; c['frac_units'] = []
    c['claimed_bound'] = "0.489439341500339"
    C.append(("sub-SOTA baseline: 60-prime S2026b set", c))
    c = copy.deepcopy(base); c['clusters'] = {k: v for k, v in c['clusters'].items() if int(k) <= 300}
    c['superclusters'] = []; c['claimed_bound'] = base['claimed_bound']
    C.append(("dropped terms: only clusters with order <= 300, same claimed bound", c))
    r2 = json.load(open('../round_2/cert_win875.json')); r2['claimed_bound'] = base['claimed_bound']; r2['unit_delta'] = base.get('unit_delta')
    c = copy.deepcopy(base); c['coupled'] = {}
    C.append(("coupled primes dropped, same claimed bound", c))
    c = copy.deepcopy(base); c['frac_units'] = [[q, d] for q, d in c['frac_units']]; c['frac_units'][0][1] = 5
    C.append(("fractional unit with wrong order d (%d claimed order 5)" % c['frac_units'][0][0], c))
    c = copy.deepcopy(base); c['frac_units'] = c['frac_units'] + [[59, 29]]
    C.append(("fractional unit 59 claimed order 29 (true order 58)", c))
    c = copy.deepcopy(base); c['coupled'].setdefault('19', []); c['coupled']['19'] = c['coupled']['19'] + [[229, 76]]
    C.append(("coupled prime 229 on l=19 with d=76 sharing the factor 19", c))
    r3 = json.load(open('../round_3/cert_r3.json')); r3['claimed_bound'] = base['claimed_bound']; r3['unit_delta'] = base.get('unit_delta')
    c = copy.deepcopy(base); c['frac_units'] = [x for x in c['frac_units'] if T0_GLOBAL % x[1] == 0]
    C.append(("round-4 fractional units with order not dividing T0 dropped, same claimed bound", c))
    c = copy.deepcopy(base); k0 = sorted(c['coupled'], key=int)[0]; q0, d0 = c['coupled'][k0][0]
    c['coupled'][k0] = [[q0, d0 * 2]]
    C.append(("coupled prime %d with wrong d (%d instead of %d)" % (q0, 2 * d0, d0), c))
    c = copy.deepcopy(base); c['clusters']['29'] = c['clusters'].get('29', []) + [59]
    C.append(("prime 59 (order 58) posing as pure order-29 cluster prime", c))
    r4 = json.load(open('../round_4/cert_r4b.json')); r4['claimed_bound'] = base['claimed_bound']; r4['unit_delta'] = base.get('unit_delta')
    C.append(("round-4 promoted certificate cert_r4b (coupling cap 4), round-5 claimed bound", r4))
    c = copy.deepcopy(base); c['frac_units'] = c['frac_units'] + [[3, 2]]
    C.append(("fractional unit duplicates base prime 3", c))
    c = copy.deepcopy(base); c['frac_units'] = c['frac_units'] + [list(c['frac_units'][0])]
    C.append(("fractional unit listed twice", c))
    ok = True
    for name, cc in C:
        try:
            if name.startswith("overclaimed"):
                S = S_main
            else:
                S, _, _ = evaluate(cc, quiet=True)
            need(S < Fraction(cc['claimed_bound']), f"claimed bound not > S (S~{float(S):.15f})")
            need(Fraction(cc['claimed_bound']) < SOTA, f"does not beat SOTA (S~{float(S):.15f})")
            print(f"NEGATIVE CONTROL NOT REJECTED (BAD): {name}"); ok = False
        except CertError as e:
            print(f"negative control rejected as expected: {name}: {e}")
    for f in os.listdir(tmp):
        os.remove(os.path.join(tmp, f))
    os.rmdir(tmp)
    return ok


if __name__ == '__main__' and '--controls' in sys.argv:
    t_start = time.time()
    try:
        S_main = main()
    except CertError as e:
        print("CERTIFICATE REJECTED:", e); sys.exit(1)
    ok = controls([a for a in sys.argv[1:] if not a.startswith('--')][0], S_main)
    print("ALL NEGATIVE CONTROLS REJECTED" if ok else "SOME NEGATIVE CONTROL PASSED -> FAIL")
    print(f"total runtime {time.time() - t_start:.1f}s")
    sys.exit(0 if ok else 2)
