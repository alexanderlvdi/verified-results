#!/usr/bin/env python3
"""Independent auditor verifier for tao_93a round 7 (written from scratch; no solver code).

Claim: F(x) = Q(2 pi x^2) e^{-pi x^2},  Q(t) = sum_n W_n L_n^{(-1/2)}(t),
W_{2k} = c_k (BCK witness) + g_k (correction, k<K).  W odd = 0  => F self-Fourier
(L_n^{(-1/2)}(2pi x^2)e^{-pi x^2} ~ H_{2n}(sqrt(2pi)x)e^{-pi x^2}, eigenvalue (-i)^{2n}=(-1)^n; n even => +1).
Need: Q(0) < 0 ; Q >= 0 on [t1, inf)  =>  A(F)^2 <= t1/(2 pi) <= U < BCK record.
Checks:
  S1 BCK file SHA-256 pinned; tc equals BCK Lean cutoff; tc <= T0 (so Lean P>=0 covers [T0,inf)).
  S2 only even Laguerre modes, dyadic g.
  S3 Q(0) exact rational < 0.
  S4 Q(t1) > 0, Arb three-term recurrence (independent of monomial path).
  S5 t1/(2pi) <= U (Arb pi), U < BCK record exact.
  S6 D = sum g_k L_2k > 0 on [T0, inf): exact rational shift D(T0+s), all coeffs > 0 (else Sturm count).
  S7 Q > 0 on [t1, T0]: monomial conversion by convolution, per-interval Taylor shift, rigorous tails,
     adaptive cells with mean-value / monotonicity tests.
Usage: audit_verify.py cert.json [--workers 4] [--zone lo hi] [--skip-zone]
"""
import sys, json, hashlib, time, math, argparse
from fractions import Fraction as Fr
from flint import arb, arb_poly, fmpq, fmpq_poly, fmpz, fmpz_poly, ctx

N = 16384
BCK_SHA = "ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8"
BCK_TC = Fr(1906884279970892581, 10**18)
BCK_RECORD = Fr(151745029530798611, 500000000000000000)

def P(*a):
    print(*a, flush=True)

def fq(s):
    f = Fr(s)
    return fmpq(f.numerator, f.denominator)

def load(certpath, bckpath=None, bck_override=None):
    cert = json.load(open(certpath))
    import os
    bp = bckpath or os.path.join(os.path.dirname(os.path.abspath(certpath)), cert["base_witness"])
    raw = open(bp, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    bck = json.loads(raw)
    c = [Fr(s) for s in bck["coefficients"]]
    if bck_override:
        bck_override(c)
    return cert, bck, sha, c

def lag_monomial_fr(n):
    """exact coefficients of L_n^{(-1/2)} in t: (-1)^m binom(n-1/2, n-m)/m!"""
    # binom(n-1/2, n-m) = gamma_n/gamma_m/(n-m)!, gamma_n = Gamma(n+1/2)/Gamma(1/2)
    gam = [Fr(1)]
    for j in range(1, n + 1):
        gam.append(gam[-1] * Fr(2 * j - 1, 2))
    out = []
    fact = [1]
    for j in range(1, n + 1):
        fact.append(fact[-1] * j)
    for m in range(n + 1):
        out.append((-1) ** m * gam[n] / gam[m] / fact[n - m] / fact[m])
    return out

def eval_rec(W, t, prec):
    """Arb three-term recurrence sum_n W_n L_n^{(-1/2)}(t)"""
    old = ctx.prec
    ctx.prec = prec
    a = -Fr(1, 2)
    tt = arb(fq(t)) if not isinstance(t, arb) else t
    L0 = arb(1); L1 = arb(1) + arb(fq(a)) - tt
    s = arb(fq(W[0])) * L0
    if len(W) > 1 and W[1]:
        s += arb(fq(W[1])) * L1
    for n in range(1, len(W) - 1):
        L2 = ((2 * n + 1 + arb(fq(a)) - tt) * L1 - (n + arb(fq(a))) * L0) / (n + 1)
        L0, L1 = L1, L2
        if W[n + 1]:
            s += arb(fq(W[n + 1])) * L1
    ctx.prec = old
    return s

# ---------------- zone check ----------------
G = {}

def _tshift1(p):
    """exact p(1+y) by divide and conquer"""
    L = p.length()
    if L <= 64:
        return p(fmpz_poly([1, 1]))
    h = L // 2
    cs = p.coeffs()
    return _tshift1(fmpz_poly(cs[:h])) + fmpz_poly([1, 1]) ** h * _tshift1(fmpz_poly(cs[h:]))

def build_monomials(W, prec):
    """EXACT monomial coefficients a_m of Q(t)=sum W_n L_n^{(-1/2)}(t):
    a_m = (-1)^m / gamma_m * sum_n v_n binom(n,m),  v_n = W_n binom(2n,n)/4^n, gamma_m=(2m)!/(4^m m!)
    computed exactly as integer Taylor shift V(1+y); then enclosed in arb."""
    n = len(W) - 1
    v = []
    b = Fr(1)
    for j in range(n + 1):
        if j > 0:
            b = b * Fr(2 * j - 1, 2 * j)
        v.append(W[j] * b)
    den = 1
    for x in v:
        den = den * x.denominator // math.gcd(den, x.denominator)
    V = fmpz_poly([int(x * den) for x in v])
    X = _tshift1(V).coeffs()
    X = X + [fmpz(0)] * (n + 1 - len(X))
    ctx.prec = prec
    a = []
    gam = Fr(1)
    for m in range(n + 1):
        if m > 0:
            gam = gam * Fr(2 * m - 1, 2)
        val = arb(fmpq(int(X[m]), 1)) / arb(fmpq(gam.numerator, gam.denominator)) / arb(fmpq(den, 1))
        a.append(-val if m % 2 else val)
    return a

def check_interval(args):
    lo, hi = args  # Fractions
    a = G["a"]; logabs = G["logabs"]
    T = float(hi)
    # choose truncation degree M: terms beyond negligible (float guide; rigor from the arb tail sum)
    lt = math.log(T)
    vals = [logabs[i] + i * lt for i in range(len(a))]
    vmax = max(vals)
    M = len(a) - 1
    while M > 10 and vals[M] < vmax - 900 * math.log(2) and vals[M] < -400:
        M -= 1
    M = min(len(a) - 1, M + 5)
    prec = int(2.885 * math.sqrt(N * T)) + 500
    ctx.prec = prec
    m = (lo + hi) / 2; r = (hi - lo) / 2
    marb = arb(fq(m)); rarb = arb(fq(r))
    Tarb = arb(fq(hi))
    # tail1 = sum_{i>M} |a_i| hi^i  (all t in [lo,hi] satisfy 0<=t<=hi)
    ctx.prec = 64
    tail1 = arb(0)
    pw = Tarb ** (M + 1)
    for i in range(M + 1, len(a)):
        tail1 += abs(a[i]) * pw
        pw = pw * Tarb
    if __import__('os').environ.get('AUDDBG'): print('stage tail1 done M',M,flush=True)
    ctx.prec = prec
    p = arb_poly(a[:M + 1])
    q = p(arb_poly([marb, 1])).coeffs()  # Taylor coeffs at m
    # scale to tau in [-1,1]
    qs = []
    rp = arb(1)
    for k in range(len(q)):
        qs.append(q[k] * rp)
        rp = rp * rarb
    if __import__('os').environ.get('AUDDBG'): print('stage compose done',flush=True)
    absq = [float(abs(x).upper()) for x in qs]
    mx = max(absq)
    J = len(qs) - 1
    suf = absq[J]
    while J > 4 and suf + absq[J - 1] < mx * 2.0 ** -200:
        J -= 1
        suf += absq[J]
    J = min(len(qs) - 1, J + 1)
    ctx.prec = 128
    tail2 = arb(0)
    for k in range(J + 1, len(qs)):
        tail2 += abs(qs[k])
    tail = tail1 + tail2
    if G.get("taylor_only"):
        return qs[:J + 1], tail, m, r
    ctx.prec = 320
    poly = arb_poly([arb(x) for x in qs[:J + 1]])  # rounding outward keeps enclosure
    # adaptive cells on tau in [-1,1] (dyadic endpoints); per cell re-expand p(c+u)=sum b_j u^j exactly
    # in ball arithmetic and bound with |u|<=h.
    stack = [(Fr(-1), Fr(1), 0)]
    minlb = None; ncell = 0; fail = None
    while stack:
        u0, u1, dep = stack.pop()
        ncell += 1
        c = (u0 + u1) / 2; h = (u1 - u0) / 2
        hb = arb(fq(h))
        b = poly(arb_poly([arb(fq(c)), 1])).coeffs()
        b = b + [arb(0)] * (2 - len(b)) if len(b) < 2 else b
        # R2 = sum_{j>=2} |b_j| h^j ; D2 = sum_{j>=2} j|b_j| h^{j-1}
        R2 = arb(0); D2 = arb(0); hp = hb
        for j in range(2, len(b)):
            D2 += j * abs(b[j]) * hp
            hp = hp * hb
            R2 += abs(b[j]) * hp
        b0 = b[0] - tail
        lb = b0 - abs(b[1]) * hb - R2
        ok = lb > 0
        if not ok:
            # monotone: p' = b1 + (..) with |..| <= D2
            if b[1] - D2 > 0:      # increasing: min at left end u=-h
                lb = b[0] - b[1] * hb - R2 - tail
                ok = lb > 0
            elif b[1] + D2 < 0:    # decreasing: min at right end
                lb = b[0] + b[1] * hb - R2 - tail
                ok = lb > 0
        if ok:
            l = float(lb.lower())
            if minlb is None or l < minlb:
                minlb = l
            continue
        if dep > 70 or b[0] + tail < 0:
            fail = float(m + r * c)
            break
        stack.append((u0, c, dep + 1)); stack.append((c, u1, dep + 1))
    return dict(lo=float(lo), hi=float(hi), M=M, J=J, prec=prec, cells=ncell,
                tail=float(tail.upper()), minlb_scaled=minlb, fail=fail,
                ok=fail is None)

def make_intervals(lo, hi):
    """contiguous cover of [lo,hi] with rational endpoints"""
    pts = [lo]
    t = lo
    while t < hi:
        w = Fr(round(1.2 * math.sqrt(float(t)) * 128) , 128) / 1  # width ~1.2 sqrt(t)
        w = max(w, Fr(1, 64))
        nt = t + w
        if nt > hi:
            nt = hi
        else:
            nt = Fr(math.floor(nt * 64), 64) if nt != hi else nt
            if nt <= t:
                nt = t + Fr(1, 64)
        pts.append(nt); t = nt
    return list(zip(pts[:-1], pts[1:]))

def zone_check(W, lo, hi, workers=4, gprec=None):
    import multiprocessing as mp
    t0 = time.time()
    gprec = gprec or int(2.885 * math.sqrt(N * float(hi))) + 700
    a = build_monomials(W, gprec)
    G["a"] = a
    ctx.prec = 64
    lg = []
    for x in a:
        ax = abs(x).upper()
        lg.append(float(arb(ax).log()) if ax > 0 else -1e18)
    ctx.prec = gprec
    G["logabs"] = lg
    P(f"    monomials built prec={gprec} ({time.time()-t0:.1f}s)")
    ivs = make_intervals(lo, hi)
    # largest-first scheduling
    order = sorted(ivs, key=lambda x: -float(x[1]))
    with mp.get_context("fork").Pool(workers) as pool:
        res = list(pool.imap_unordered(check_interval, order))
    res.sort(key=lambda d: d["lo"])
    bad = [d for d in res if not d["ok"]]
    # contiguity
    cont = all(ivs[i][1] == ivs[i + 1][0] for i in range(len(ivs) - 1)) and ivs[0][0] == lo and ivs[-1][1] == hi
    P(f"    intervals={len(ivs)} contiguous={cont} cells={sum(d['cells'] for d in res)} "
      f"maxM={max(d['M'] for d in res)} maxJ={max(d['J'] for d in res)} maxtail={max(d['tail'] for d in res):.2e} "
      f"fails={[d['fail'] for d in bad]} ({time.time()-t0:.1f}s)")
    return cont and not bad, res

def _biglog(v):
    # log of a huge/small arb upper bound via string exponent
    s = v.str(5, radius=False)
    if 'e' in s:
        mant, ex = s.split('e')
        return math.log(abs(float(mant.strip('[]+-') or 1))) + int(ex) * math.log(10)
    return math.log(abs(float(s)))

def verify(certpath, workers=4, skip_zone=False, bck_override=None, zone=None, cert_override=None, pin=True, bckpath=None):
    t00 = time.time()
    cert, bck, sha, c = load(certpath, bckpath=bckpath, bck_override=bck_override)
    if cert_override:
        cert = cert_override(dict(cert))
    ok = True
    def req(cond, msg):
        nonlocal ok
        P(("  PASS " if cond else "  FAIL ") + msg)
        ok = ok and bool(cond)
        return cond
    if pin:
        req(sha == BCK_SHA and cert["base_witness_sha256"] == BCK_SHA, f"S1 BCK sha256 pinned ({sha[:12]})")
    if bck_override and pin:
        pass
    tc = Fr(cert["base_cutoff_tc"]); T0 = Fr(cert["zone_end_T0"])
    t1 = Fr(cert["new_cutoff_t1"]); U = Fr(cert["claimed_U"])
    req(tc == BCK_TC, "S1 tc == BCK Lean cutoff")
    req(tc <= T0 and t1 < T0 and t1 > 0, f"S1 0<t1<T0, tc<=T0 (T0={float(T0)})")
    req(bck["schema"] == "even-laguerre-alpha-minus-half-v1" and len(c) == 8193, "S2 BCK schema even Laguerre, 8193 coeffs")
    g = [Fr(s) for s in cert["g_modes"]]
    req(all((x.denominator & (x.denominator - 1)) == 0 for x in g), f"S2 K={len(g)} dyadic corrections on L_2k")
    W = [Fr(0)] * (N + 1)
    for k, x in enumerate(c): W[2 * k] += x
    for k, x in enumerate(g): W[2 * k] += x
    req(all(W[n] == 0 for n in range(1, N + 1, 2)), "S2 no odd modes (self-Fourier)")
    # S3 Q(0) exact: L_n(0) = C(2n,n)/4^n
    q0 = Fr(0); b = Fr(1)
    for n in range(N + 1):
        if n > 0:
            b = b * Fr(2 * n - 1, 2 * n)
        if W[n]:
            q0 += W[n] * b
    req(q0 < 0, f"S3 Q(0) < 0 exact (Q(0)={float(q0):.6e})")
    # S4 Q(t1) > 0
    v = eval_rec(W, t1, 24000)
    req(v > 0, f"S4 Q(t1) > 0 Arb recurrence (Q(t1)={v.str(8)})")
    # S5
    ctx.prec = 300
    bound = arb(fq(t1)) / (2 * arb.pi())
    req(bound < arb(fq(U)), f"S5 t1/(2pi) < U (t1/2pi={bound.str(20)}, U={float(U):.18f})")
    req(U < BCK_RECORD, f"S5 U < BCK record (gap={float(BCK_RECORD-U):.6e})")
    # S6 D > 0 on [T0, inf)
    Dc = [Fr(0)] * (2 * len(g) - 1)
    for k, x in enumerate(g):
        for m_, cc in enumerate(lag_monomial_fr(2 * k)):
            Dc[m_] += x * cc
    Dp = fmpq_poly([fq(x) for x in Dc])
    Ds = Dp(fmpq_poly([fq(T0), 1]))
    sc = [Fr(int(x.p), int(x.q)) for x in Ds.coeffs()]
    allpos = all(x > 0 for x in sc)
    # conservative: require every coefficient of D(T0+s) > 0 (sufficient for D>0 on [T0,inf))
    req(allpos, f"S6 D(T0+s): {sum(1 for x in sc if x <= 0)} nonpositive of {len(sc)} coeffs; D(T0)={float(sc[0]):.3e} => D>0 on [T0,inf)")
    if skip_zone:
        P(f"  (zone check skipped) {time.time()-t00:.1f}s")
        return ok
    if ok or zone:
        lo, hi = zone if zone else (t1, T0)
        zok, res = zone_check(W, lo, hi, workers)
        req(zok, f"S7 Q > 0 on [{float(lo)}, {float(hi)}] (Arb, contiguous cover)")
    P(f"  total {time.time()-t00:.1f}s")
    return ok

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cert"); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--skip-zone", action="store_true")
    ap.add_argument("--zone", nargs=2)
    a = ap.parse_args()
    z = (Fr(a.zone[0]), Fr(a.zone[1])) if a.zone else None
    r = verify(a.cert, a.workers, a.skip_zone, zone=z)
    P("RESULT:", "VALID" if r else "INVALID")
