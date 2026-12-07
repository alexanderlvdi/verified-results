#!/usr/bin/env python3
"""Standalone verifier, tao_93a round 2 (upper bound on C_93a = A_+(1)^2).

Witness F(x) = (P(t) + D(t)) e^{-pi x^2}, t = 2 pi x^2, where
  P = sum_k c_k L_{2k}^{(-1/2)}(t)  : BCK degree-16384 witness (SHA-pinned JSON),
  D = sum_{k<K} g_k L_{2k}^{(-1/2)}(t) : low-degree correction (dyadic g_k).
Every L_{2k}^{(-1/2)}(2 pi x^2) e^{-pi x^2} is a +1 Fourier eigenfunction => F^ = F.
NEW vs round 1: D is allowed to be NEGATIVE on part of [tc, T0] (it eats BCK's own
positive slack in the near-zero ripple zone), so positivity of P+D there is proven
from scratch by rigorous Arb Taylor-model enclosures.
Checks:
 (1) F(0) < 0                                    [exact Fractions/integers]
 (2) F(t1) > 0                                   [exact]
 (3) F > 0 on [t1, T0]                           [Arb balls, order-J Taylor at cell left
      ends; Lagrange remainder |F^(J)(t)| <= e^{t/2} sum|W_n| binom(n-1/2,n-J)
      (A&S 22.14.13: |L_m^(b)(t)| <= binom(m+b,m) e^{t/2}, b>=0, t>=0)]
 (4) D >= 0 on [T0, inf)                         [exact integer poly, FLINT rigorous root isolation]
 (5) P >= 0 on [T0, inf) since T0 >= tc          [IMPORTED: BCK Lean theorem, cutoff tc]
 => F >= 0 on [t1, inf), F(0) < 0, F self-Fourier => C_93a <= t1/(2 pi) <= U.
 (6) U >= t1/(2 pi_lo), U < BCK SOTA.
"""
import json, sys, time, hashlib, os, math
from fractions import Fraction as Fr
from math import gcd

SOTA_U = Fr(151745029530798611, 500000000000000000)
PI_LO = Fr(314159265358979323846264338327950, 10**32)  # < pi
SHA = "ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8"
TC = Fr(1906884279970892581, 10**18)
HERE = os.path.dirname(os.path.abspath(__file__))

def load_coeffs(path, check_sha=True):
    raw = open(path, 'rb').read()
    if check_sha and hashlib.sha256(raw).hexdigest() != SHA:
        raise AssertionError("witness SHA-256 mismatch")
    d = json.loads(raw)
    assert d["schema"] == "even-laguerre-alpha-minus-half-v1"
    c = [Fr(s) for s in d["coefficients"]]
    assert len(c) == 8193
    return c

def full_weights(c, g):
    W = [Fr(0)] * (2*len(c) - 1)
    for k, x in enumerate(c): W[2*k] += x
    for k, x in enumerate(g): W[2*k] += x
    return W

_LCACHE = {}
def lag_eval_exact(W, t):
    """Memoised on the exact (W, t) values (pure function; identical inputs give identical outputs)."""
    key = (tuple(W), Fr(t))
    if key not in _LCACHE: _LCACHE[key] = _lag_eval_exact(W, t)
    return _LCACHE[key]

def _lag_eval_exact(W, t):
    """Exact sum_n W_n L_n^{(-1/2)}(t), t rational, via integer recurrence on
    S_n = (2q)^n n! L_n:  S_{n+1} = (q(4n+1) - 2p) S_n - q^2 n (4n-2) S_{n-1}."""
    t = Fr(t); p, q = t.numerator, t.denominator
    D = 1
    for x in W:
        if x: D = D // gcd(D, x.denominator) * x.denominator
    w = [x.numerator * (D // x.denominator) for x in W]
    N = len(W) - 1
    prev, cur = 0, 1
    tot = w[0]
    for n in range(N):
        prev, cur = cur, (q*(4*n + 1) - 2*p)*cur - q*q*n*(4*n - 2)*prev
        tot = tot * (2*q*(n + 1)) + w[n + 1] * cur
    f = 1
    for i in range(2, N + 1): f *= i
    return Fr(tot, D * (2*q)**N * f)

def lag_monomials_exact(n):
    co = []
    for j in range(n + 1):
        b = Fr(1)
        for i in range(1, n - j + 1): b *= Fr(2*j - 1 + 2*i, 2*i)
        f = 1
        for i in range(2, j + 1): f *= i
        co.append((-1)**j * b / f)
    return co

def D_nonneg_after(g, T0, log):
    """D >= 0 on [T0, inf): exact integer polynomial, rigorous root isolation by FLINT
    (fmpz_poly.complex_roots: disjoint balls each containing exactly one root). A ball whose
    imaginary part excludes 0 is non-real; every other isolated root is real and must lie
    strictly left of T0. Plus D(T0) > 0 exactly and positive leading coefficient."""
    import flint
    Q = [Fr(0)] * (2*len(g) - 1)
    for k, x in enumerate(g):
        if x:
            for j, cc in enumerate(lag_monomials_exact(2*k)): Q[j] += x*cc
    while Q and Q[-1] == 0: Q.pop()
    if len(Q) < 2 or Q[-1] <= 0: return False
    L = 1
    for q in Q: L = L // gcd(L, q.denominator) * q.denominator
    Z = flint.fmpz_poly([int(q * L) for q in Q])
    v = sum(q * T0**j for j, q in enumerate(Q))
    flint.ctx.prec = 256
    roots = Z.complex_roots()
    nreal_right = 0; nroots = 0
    T0a = flint.arb(T0.numerator) / T0.denominator
    for r, m in roots:
        nroots += m
        if r.imag.contains(0):           # isolated root symmetric under conjugation => real
            if not (r.real < T0a): nreal_right += m
    log(f"    root isolation: deg {len(Q)-1}, isolated roots {nroots}, real roots >= T0: {nreal_right}, D(T0) = {float(v):.4e}")
    return nroots == len(Q) - 1 and nreal_right == 0 and v > 0

# ---------------- Arb part (zone positivity) ----------------
PREC = 1200
LOWPREC = 320
_MONO = {}
def _A(x):
    from flint import arb
    x = Fr(x); return arb(x.numerator) / x.denominator

CHUNK = 4096
def _cmul(a, b, n):
    """First n coefficients of the product of coefficient lists a, b (arb balls), computed as a
    sum of block products a[i:i+CHUNK]*b (exact ball arithmetic, rigorous) to cap FLINT's
    peak memory for length-16k multiplications at high precision."""
    from flint import arb, arb_poly
    out = [arb(0)] * n; B = arb_poly(b[:n])
    for i in range(0, min(len(a), n), CHUNK):
        P = (arb_poly(a[i:i + CHUNK]) * B).coeffs()
        for k, v in enumerate(P[:n - i]): out[i + k] += v
    return out

def mono_arb(W):
    """Rigorous arb monomial coefficients of sum W_n L_n^{(-1/2)}(t):
    m_j = (-1)^j/(j! G_j) sum_{n>=j} W_n G_n/(n-j)!,  G_n = Gamma(n+1/2)/Gamma(1/2)."""
    import flint
    from flint import arb, arb_poly
    flint.ctx.prec = PREC
    N = len(W) - 1
    G = [arb(1)]
    for n in range(1, N + 1): G.append(G[-1] * arb(2*n - 1) / 2)
    fac = [arb(1)]
    for k in range(1, N + 1): fac.append(fac[-1] * k)
    rev = arb_poly([_A(W[n]) * G[n] for n in range(N, -1, -1)])
    C = _cmul(rev.coeffs(), [1 / f for f in fac], N + 1)
    return arb_poly([(-1)**j * C[N - j] / (G[j] * fac[j]) for j in range(N + 1)])

def _zone_worker(args):
    W, lo, hi, J, w0 = args
    import flint
    from flint import arb, arb_poly
    F = mono_arb(W); flint.ctx.prec = PREC
    Dp = [F]
    for i in range(1, J): Dp.append(Dp[-1].derivative())
    fac = [arb(1)]
    for i in range(1, J + 1): fac.append(fac[-1] * i)
    S = arb(0); b = arb(1)                      # sum |W_n| binom(n-1/2, n-J)
    for n in range(J, len(W)):
        if n > J: b = b * arb(2*n - 1) / (2*(n - J))
        if W[n]: S += abs(_A(W[n])) * b
    a = lo; ncell = 0; minlb = None
    while a < hi:
        w = min(w0, hi - a)
        while True:
            aa = _A(a)
            T = arb_poly([Dp[i](aa) / fac[i] for i in range(J)])
            R = (_A(a + w) / 2).exp() * S * _A(w)**J / fac[J]
            ok = True; stack = [(Fr(0), w)]; cnt = 0
            while stack:
                u0, r = stack.pop(); cnt += 1
                if cnt > 3000 or r < Fr(1, 10**9): ok = False; break
                e = T(arb_poly([_A(u0), 1])).coeffs() if u0 else T.coeffs()
                if e[0] + R < 0:     # |F - T| <= R  =>  F(a+u0) < 0 certified: fail fast
                    return (False, float(a + u0), ncell, None)
                ar = _A(r); tail = arb(0); p = arb(1)
                for i in range(2, len(e)):
                    p = p * ar; tail += abs(e[i]) * p
                lb = e[0] - R + ar * arb.min(arb(0), e[1] - tail)
                if lb > 0:
                    minlb = lb if minlb is None else arb.min(minlb, lb); continue
                stack.append((u0, r/2)); stack.append((u0 + r/2, r/2))
            if ok: break
            if w < Fr(1, 10**6): return (False, float(a), ncell, None)
            w = w / 2
        a += w; ncell += 1
    return (True, None, ncell, float(minlb.lower()) if minlb is not None else None)

def zone_positive(W, lo, hi, log, J=100, w0=Fr(1, 16), nproc=4):
    import multiprocessing as mp
    t0 = time.time()
    cuts = [lo + (hi - lo) * Fr(i, nproc) for i in range(nproc + 1)]
    jobs = [(W, cuts[i], cuts[i+1], J, w0) for i in range(nproc)]
    with mp.get_context('fork').Pool(nproc) as pool:
        res = pool.map(_zone_worker, jobs)
    ok = all(r[0] for r in res)
    log(f"    zone [{float(lo):.15f}, {float(hi)}]: cells={sum(r[2] for r in res)} J={J} "
        f"min certified lower bound={min((r[3] for r in res if r[3] is not None), default=float('nan')):.3e} "
        f"fail_at={[r[1] for r in res if not r[0]]} ({time.time()-t0:.1f}s)")
    return ok

def _shift_group_worker(args):
    """Rigorous check F > 0 on each interval [lo,hi] of a group.  Monomial form of F is computed
    once in arb (precision ~ log2 of the cancellation e^{2 sqrt(N hi)} + 400 bits).  Per interval:
    full Taylor shift to the centre c (ONE convolution over ALL N+1 coefficients), q_j for all j;
    truncation at degree J with tail bound sum_{j>J}|q_j| h^j summed explicitly over all j;
    level-1 cells of width w: local expansion e (compose), re-truncation at degree J2 with tail
    sum_{j>J2}|e_j| w^j; level-2 bisection with first-order bound
    F(x0+u) >= e0 - tails + r*min(0, e1 - sum_{j>=2}|e_j| r^{j-1}),  u in [0,r]."""
    W, ivs, J0, nsub, J2 = args
    import flint, math
    from flint import arb, arb_poly
    global PREC
    hmax = max(hi for lo, hi in ivs)
    prec = int(1.4427 * 2 * math.sqrt((len(W) - 1) * float(hmax))) + 150
    PREC = prec
    F = _MONO.get(id(W))
    if F is None: F = mono_arb(W)
    flint.ctx.prec = prec
    NF = F.degree(); mF = F.coeffs()
    fac = [arb(1)]
    for k in range(1, NF + 1): fac.append(fac[-1] * k)
    cnt = 0; minlb = None
    for lo, hi in ivs:
        flint.ctx.prec = prec
        c = (lo + hi) / 2; h = (hi - lo) / 2
        J = J0 if hi <= 310 else max(J0, 440)   # round 7: wider far intervals need a higher Taylor degree (tail is summed rigorously either way)
        # degree truncation: F = F_K + R_K with |R_K(t)| <= sum_{n>K} |m_n| hi^n for 0 <= t <= hi
        # (rigorous arb sum over ALL dropped coefficients); K = last index with |m_n| hi^n > 2^-700
        ahi = _A(hi); lim = arb(2) ** (-700); K = NF; RK = arb(0); pw_ = ahi ** NF
        while K > J + 1:
            v = abs(mF[K]) * pw_
            if not (v < lim): break
            RK += v; pw_ = pw_ / ahi; K -= 1
        N = K; m = mF[:N + 1]
        # q_j = sum_{n>=j} m_n binom(n,j) c^{n-j} = (1/j!) sum_n (m_n n! c^n)/(n-j)! / c^j  (one arb convolution)
        cc = _A(c); pw = [arb(1)]
        for k in range(1, N + 1): pw.append(pw[-1] * cc)
        rev = arb_poly([m[n] * fac[n] for n in range(N, -1, -1)])
        C = _cmul(rev.coeffs(), [pw[k] / fac[k] for k in range(N + 1)], N + 1)
        q = [C[N - j] / fac[j] for j in range(N + 1)]
        hh = _A(h); p = hh ** (J + 1); tail = RK + 0
        for j in range(J + 1, N + 1):
            tail += abs(q[j]) * p; p *= hh
        flint.ctx.prec = LOWPREC if hi <= 310 else 520  # balls stay rigorous at any working precision; the local
        q = [x + 0 for x in q[:J + 1]]   # coefficients q_j h^j carry no large cancellation
        T = arb_poly(q[:J + 1])
        w = 2 * h / nsub; aw = _A(w)
        for i in range(nsub):
            x0 = -h + w * i
            e = T(arb_poly([_A(x0), 1])).coeffs()
            if e[0] + tail < 0: return (False, float(c + x0), cnt, None, prec)  # certified F<0
            t2 = arb(0); p = aw ** (J2 + 1)
            for j in range(J2 + 1, len(e)):
                t2 += abs(e[j]) * p; p *= aw
            T2 = arb_poly(e[:J2 + 1]); tt = tail + t2
            stack = [(Fr(0), w)]
            while stack:
                u0, r = stack.pop(); cnt += 1
                if cnt > 200000 or r < Fr(1, 10**8): return (False, float(c + x0 + u0), cnt, None, prec)
                f = T2(arb_poly([_A(u0), 1])).coeffs() if u0 else T2.coeffs()
                if f[0] + tt < 0: return (False, float(c + x0 + u0), cnt, None, prec)
                ar = _A(r); s2 = arb(0); pp = arb(1)
                for k in range(2, len(f)):
                    pp = pp * ar; s2 += abs(f[k]) * pp
                lb = f[0] - tt + ar * arb.min(arb(0), f[1] - s2)
                if lb > 0:
                    v = lb / (_A(c + x0 + u0 + r) / 2).exp()   # lower bound of F e^{-t/2}
                    minlb = v if minlb is None else arb.min(minlb, v); continue
                stack.append((u0, r / 2)); stack.append((u0 + r / 2, r / 2))
    return (True, None, cnt, float(minlb.lower()), prec)

ZONE_BREAKS = [Fr(33, 10), Fr(5), Fr(73, 10), Fr(105, 10), Fr(145, 10), Fr(19), Fr(24), Fr(29),
               Fr(345, 10), Fr(405, 10), Fr(47), Fr(54), Fr(615, 10), Fr(70), Fr(79),
               Fr(88), Fr(98), Fr(109), Fr(121), Fr(134), Fr(148), Fr(163), Fr(179), Fr(196), Fr(214), Fr(235), Fr(258), Fr(283), Fr(310), Fr(345), Fr(382), Fr(420), Fr(440)]
def shift_zone_positive(W, lo, hi, log, J=300, nsub=48, J2=40, nproc=4):
    import multiprocessing as mp
    t0 = time.time()
    pts = [lo] + [b for b in ZONE_BREAKS if lo < b < hi] + [hi]
    ivs = list(zip(pts[:-1], pts[1:]))
    # schedule: intervals sorted by top end, greedy onto the least-loaded worker; a worker's
    # precision is set by its highest interval (cost model ~ prec^1.6 per shift)
    import math
    pr = lambda x: 1.4427 * 2 * math.sqrt((len(W) - 1) * float(x)) + 150
    if pr(hi) > 4200: nproc = min(nproc, 3)
    if pr(hi) > 7000: nproc = min(nproc, 2)     # round 7: >7000-bit workers, keep peak memory under the cap     # memory: cgroup cap ~4 GB; >4200-bit workers ~1 GB each

    groups = [[] for _ in range(nproc)]; load = [0.0] * nproc
    for iv in sorted(ivs, key=lambda v: -v[1]):
        k = min(range(nproc), key=lambda i: load[i] + (pr(groups[i][0][1]) if groups[i] else pr(iv[1])) ** 1.6)
        if not groups[k]: load[k] += pr(iv[1]) ** 1.6       # monomial conversion
        load[k] += pr(groups[k][0][1] if groups[k] else iv[1]) ** 1.6; groups[k].append(iv)
    for gr in groups: gr.sort(key=lambda v: v[0])        # cheap low-t intervals first (fail fast)
    jobs = [(W, gr, J, nsub, J2) for gr in groups if gr]
    global PREC
    PREC = int(pr(hi)) + 1                       # monomial form once, inherited by forked workers
    _MONO.clear(); _MONO[id(W)] = mono_arb(W)
    res = []
    # ProcessPoolExecutor: a worker that dies (e.g. OOM-killed) raises BrokenProcessPool -> the
    # check FAILS loudly instead of hanging (multiprocessing.Pool silently respawns and waits forever)
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import gc; gc.collect()
    ex = ProcessPoolExecutor(max_workers=len(jobs), mp_context=mp.get_context('fork'))
    try:
        futs = [ex.submit(_shift_group_worker, j) for j in jobs]
        for fu in as_completed(futs):
            try: r = fu.result()
            except Exception as e:
                log(f"    shift-zone worker crashed: {type(e).__name__} {e}"); r = (False, None, 0, None, 0)
            res.append(r)
            if not r[0]: break                        # stop early on a certified failure / crash
    finally:
        for p in list(getattr(ex, '_processes', {}).values()): p.terminate()
        ex.shutdown(wait=False, cancel_futures=True)
    ok = all(r[0] for r in res)
    log(f"    shift-zone [{float(lo):.15f}, {float(hi)}]: intervals={len(ivs)} J={J} J2={J2} subchecks={sum(r[2] for r in res)} "
        f"prec={[r[4] for r in res]} min certified lower bound of F e^(-t/2)="
        f"{min((r[3] for r in res if r[3] is not None), default=float('nan')):.3e} "
        f"fail_at={[r[1] for r in res if not r[0]]} ({time.time()-t0:.1f}s)")
    return ok

class _Stop(Exception): pass

def check(cert, coeffs=None, check_sha=True, log=print, stop_on_fail=True):
    t0 = time.time()
    c = coeffs if coeffs is not None else load_coeffs(os.path.join(HERE, cert["base_witness"]), check_sha)
    tc = Fr(cert["base_cutoff_tc"]); g = [Fr(x) for x in cert["g_modes"]]
    T0 = Fr(cert["zone_end_T0"]); t1 = Fr(cert["new_cutoff_t1"]); U = Fr(cert["claimed_U"])
    ok = True
    def req(cond, msg):
        nonlocal ok
        log(("  PASS " if cond else "  FAIL ") + msg); ok = ok and cond
        if stop_on_fail and not cond: raise _Stop(msg)
    req(tc == TC, "base cutoff equals BCK Lean cutoff tc")
    req(all(x.denominator & (x.denominator - 1) == 0 for x in g) and 0 < len(g) <= 64,
        f"correction: K={len(g)} dyadic even-Laguerre modes (self-Fourier)")
    req(tc <= T0 <= 440, f"tc <= T0 <= 440 (T0={float(T0)})")
    req(D_nonneg_after(g, T0, log), "D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)")
    W = full_weights(c, g)
    P0 = lag_eval_exact(full_weights(c, []), 0); F0 = lag_eval_exact(W, 0)
    req(F0 < 0, f"F(0) < 0  (P(0)~{float(P0):.10e}, F(0)~{float(F0):.6e})")
    req(0 < t1 < T0, "0 < t1 < T0")
    Ft1 = lag_eval_exact(W, t1)
    req(Ft1 > 0, f"F(t1) > 0 exact (F(t1)~{float(Ft1):.6e})")
    req(U >= t1 / (2*PI_LO), f"U >= t1/(2*pi_lo)  (U={float(U):.18f})")
    req(U < SOTA_U, f"U < BCK SOTA 0.303490059061597222  (diff = {float(SOTA_U-U):.6e})")
    req(shift_zone_positive(W, t1, T0, log), "F > 0 on [t1, T0] (Arb full Taylor shifts + 2-level sub-cells)")
    log(f"  time {time.time()-t0:.1f}s")
    return ok

def run(cert, **kw):
    try: return check(cert, **kw)
    except _Stop: print("  stopped at first failed requirement"); return False
    except Exception as e: print("  EXCEPTION (rejected):", type(e).__name__, e); return False

def run_controls(cert):
    import copy, tempfile
    T = time.time()
    coeffs = load_coeffs(os.path.join(HERE, cert["base_witness"]))
    def mk(**kw):
        c2 = copy.deepcopy(cert); c2.update(kw); return c2
    t1 = Fr(cert["new_cutoff_t1"]); U = Fr(cert["claimed_U"]); g = [Fr(x) for x in cert["g_modes"]]
    g_big = [str(x * Fr(17, 16)) for x in g]                       # F(0) > 0
    g_dip = list(g); g_dip[3] = g_dip[3] - Fr(1, 2**14)               # eats too much slack in zone
    allrej = True
    def ctl(name, c2, **kw):
        nonlocal allrej
        print("==", name); r = run(c2, **kw)
        print("  ->", "ACCEPTED (control NOT rejected!)" if r else "REJECTED as expected")
        allrej = allrej and not r
    ctl("NC1 correction scaled x17/16 (dyadic; F(0)>0 must be caught)", mk(g_modes=g_big), coeffs=coeffs)
    ctl("NC2 cutoff t1 lowered by 1e-10 below true root (F(t1)<0)",
        mk(new_cutoff_t1=str(t1 - Fr(1, 10**10)), claimed_U=str(U - Fr(1, 10**10))), coeffs=coeffs)
    d = json.load(open(os.path.join(HERE, cert["base_witness"])))
    d["coefficients"][100] = str(-Fr(d["coefficients"][100]))
    fd, p = tempfile.mkstemp(suffix=".json"); os.write(fd, json.dumps(d).encode()); os.close(fd)
    ctl("NC3 tampered BCK coefficient c_100 (SHA check)", mk(base_witness=p)); os.remove(p)
    ctl("NC4 zone end T0 lowered to 3 (D negative on [3,T0]; root isolation must fail)", mk(zone_end_T0="3"), coeffs=coeffs)
    ctl("NC5 correction with extra mode-dip (D tail negative; root isolation must fail)",
        mk(g_modes=[str(x) for x in g_dip]), coeffs=coeffs)
    g_zone = json.load(open(os.path.join(HERE, "nc5_gmodes.json")))
    ctl("NC10 planted dip in ripple zone near t=4 (F(0)<0, F(t1)>0, tail OK; only Arb zone check can catch)",
        mk(g_modes=g_zone), coeffs=coeffs)
    g_ext = json.load(open(os.path.join(HERE, "nc11_gmodes.json")))
    ctl("NC11 planted dip in the EXTENDED zone near t=9 (beyond round-3 zone end 7.3; F(0)<0, F(t1)>0, tail OK; only shift-zone check can catch)",
        mk(g_modes=g_ext), coeffs=coeffs)
    # NC12: genuine dip planted strictly inside [3, T0] that ONLY the shift-zone checker can see:
    # F_bad = F - eps (eps on the constant mode L_0 = 1), eps just above min F on a float grid of [3, 40];
    # exact rational evaluation confirms F_bad(t*) < 0 while F_bad(3) > 0 and F_bad(T0) > 0.
    import numpy as np
    T0 = Fr(cert["zone_end_T0"]); W = full_weights(coeffs, g)
    tt = np.linspace(3.0, min(40.0, float(T0)), 7400); wf = np.array([float(x) for x in W])
    prev = np.zeros_like(tt); cur = np.ones_like(tt); acc = wf[0] * cur
    for n in range(len(wf) - 1):
        prev, cur = cur, ((2*n + 0.5 - tt) * cur - (n - 0.5) * prev) / (n + 1); acc = acc + wf[n + 1] * cur
    i = int(np.argmin(acc)); ts = Fr(float(tt[i])).limit_denominator(10**6)
    Fts = lag_eval_exact(W, ts); eps = Fr(float(Fts) * 1.001)   # dyadic, > F(t*)
    assert eps > Fts
    Wb = list(W); Wb[0] -= eps
    gen = lag_eval_exact(Wb, ts) < 0 and lag_eval_exact(Wb, Fr(3)) > 0 and lag_eval_exact(Wb, T0) > 0
    print("== NC12 planted dip F - eps (eps=%.4e) at t*=%.5f inside [3, T0]: exact F_bad(t*)<0, F_bad(3)>0, F_bad(T0)>0: %s"
          % (float(eps), float(ts), gen))
    hi12 = min(T0, Fr(math.ceil(float(ts))) + 3)   # window around the planted dip (keeps precision/memory low)
    r12 = gen and shift_zone_positive(Wb, Fr(3), hi12, print)
    print("  ->", "ACCEPTED (control NOT rejected!)" if r12 else ("REJECTED as expected" if gen else "CONTROL MALFORMED"))
    allrej = allrej and gen and not r12
    ctl("NC6 claimed U under-rounded by 2e-18", mk(claimed_U=str(U - Fr(2, 10**18))), coeffs=coeffs)
    ctl("NC7 sub-SOTA baseline: t1=tc, U=BCK SOTA", mk(new_cutoff_t1=cert["base_cutoff_tc"],
        claimed_U="151745029530798611/500000000000000000"), coeffs=coeffs)
    ctl("NC8 base cutoff tc shrunk", mk(base_cutoff_tc="1906884000000000000/1000000000000000000"), coeffs=coeffs)
    t2 = list(coeffs); t2[0] = t2[0] + Fr(1, 2**13)
    ctl("NC9 tampered BCK c_0 (+2^-13), SHA bypassed: math must fail", cert, coeffs=t2)
    print(f"controls time {time.time()-T:.1f}s")
    return allrej

if __name__ == "__main__":
    T0 = time.time()
    cert = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "cert.json")))
    r = run(cert)
    print("MAIN CERTIFICATE:", "VALID" if r else "INVALID")
    nc = run_controls(cert) if "--no-controls" not in sys.argv else True
    print("NEGATIVE CONTROLS:", "ALL REJECTED" if nc else "SOME CONTROL ACCEPTED")
    print(f"TOTAL TIME {time.time()-T0:.1f}s")
    print("OVERALL:", "PASS" if (r and nc) else "FAIL")
    sys.exit(0 if (r and nc) else 1)
