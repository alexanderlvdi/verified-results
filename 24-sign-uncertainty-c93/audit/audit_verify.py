#!/usr/bin/env python3
"""Independent auditor verifier for the 93a upper-bound claim (no code shared with solver).

Math: f(x) = Q(2 pi x^2) e^{-pi x^2}, Q = sum_n W_n L_n^{(-1/2)}(t), W supported on even n.
L_{2k}^{(-1/2)}(2pi x^2) e^{-pi x^2} ∝ H_{4k}(sqrt(2pi) x) e^{-pi x^2}: Fourier eigenvalue (-i)^{4k} = 1.
So f^ = f.  If Q(0) < 0 and Q >= 0 on [t1, inf) then C_93a <= t1/(2 pi) <= U.
[t1,300]: Q > 0 via Arb (monomial conversion by convolution, Taylor shift by convolution, adaptive cells).
[300,inf): P >= 0 (BCK Lean theorem, needs tc <= 300) and D > 0 (exact rational shift t=300+s / Sturm).
Usage: audit_verify.py CERT [--ctl NAME]
"""
import sys, json, hashlib, math, time, os
from fractions import Fraction as Fr
from math import comb
import multiprocessing as mp
from flint import arb, arb_poly, fmpq, ctx

BASE = os.path.dirname(os.path.abspath(__file__)) + "/.."
N = 16384
BCK_U = Fr(151745029530798611, 500000000000000000)
BCK_TC = Fr(1906884279970892581, 10**18)
# pi truncated (a rigorous LOWER bound) and +1ulp (rigorous UPPER bound)
PI_LO = Fr(314159265358979323846264338327950288419716939937510, 10**50)
PI_HI = PI_LO + Fr(1, 10**50)

def log(*a):
    print(*a, flush=True)

def F(s):
    return Fr(s)

def to_fmpq(x):
    return fmpq(x.numerator, x.denominator)

def load(cert, tamper=False):
    bp = os.path.join(BASE, cert["base_witness"])
    raw = open(bp, "rb").read()
    if tamper:  # change one digit of coefficient c_100 in the raw bytes
        d0 = json.loads(raw); s = d0["coefficients"][100]; p, q = s.split("/")
        d0["coefficients"][100] = str(int(p) + 1) + "/" + q
        raw = json.dumps(d0).encode()
    d = json.loads(raw)
    c = [F(x) for x in d["coefficients"]]
    g = [F(x) for x in cert["g_modes"]]
    return hashlib.sha256(raw).hexdigest(), c, g

def weights(c, g):
    W = [Fr(0)] * (N + 1)
    for k, x in enumerate(c): W[2 * k] += x
    for k, x in enumerate(g): W[2 * k] += x
    return W

# ---------- exact pieces ----------
def Q0_exact(W):
    # L_n^{(-1/2)}(0) = binom(n-1/2, n) = C(2n,n)/4^n
    s = Fr(0); cb = 1
    for n in range(0, N + 1):
        if n > 0: cb = cb * (2 * n) * (2 * n - 1) // (n * n)
        if W[n]: s += W[n] * Fr(cb, 4 ** n)
    return s

def lag_mono_exact(n):
    # coefficient of t^i in L_n^{(-1/2)}: (-1)^i Gm(n)/(Gm(i) (n-i)! i!) with Gm(k)=prod_{j<k}(j+1/2)
    G = [Fr(1)]
    for k in range(n): G.append(G[-1] * Fr(2 * k + 1, 2))
    return [(-1) ** i * G[n] / (G[i] * math.factorial(n - i) * math.factorial(i)) for i in range(n + 1)]

def D_tail_ok(g, T0):
    deg = 2 * (len(g) - 1)
    q = [Fr(0)] * (deg + 1)
    for k, x in enumerate(g):
        for i, cc in enumerate(lag_mono_exact(2 * k)): q[i] += x * cc
    while q and q[-1] == 0: q.pop()
    # Taylor shift t = T0 + s (exact)
    a = q[:]
    n = len(a) - 1
    for i in range(n):
        for j in range(n - 1, i - 1, -1):
            a[j] += T0 * a[j + 1]
    if all(x > 0 for x in a):
        return True, "all %d shifted coeffs > 0 (D(T0)=%.4e)" % (len(a), float(a[0]))
    # fallback: exact Descartes-bisection (Vincent/Collins-Akritas) on [T0, inf)
    ok, info = no_roots_from(q, T0)
    return ok and a[0] > 0 and q[-1] > 0, "shifted coeffs not all positive; Descartes bisection: %s; D(T0)=%.4e lead>0=%s" % (info, float(a[0]), q[-1] > 0)

def tshift(p, c):
    a = p[:]; n = len(a) - 1
    for i in range(n):
        for j in range(n - 1, i - 1, -1):
            a[j] += c * a[j + 1]
    return a

def var(a):
    s = [x for x in a if x != 0]
    return sum(1 for k in range(len(s) - 1) if (s[k] > 0) != (s[k + 1] > 0))

def no_roots_from(q, T0):
    # find B with shift(q,B) having 0 sign variations => no roots in [B,inf) (all coeffs same sign)
    B = Fr(T0)
    while var(tshift(q, B)) > 0:
        B *= 2
        if B > 10**12: return False, "no tail bound"
    # interval [T0,B]: roots in (a,b) counted by Descartes on (1+x)^n p((a+b x)/(1+x)); need var==0; check endpoints nonzero
    n = len(q) - 1
    def ev(x):
        v = Fr(0)
        for c in reversed(q): v = v * x + c
        return v
    stack = [(Fr(T0), B)]; cnt = 0
    while stack:
        a, b = stack.pop(); cnt += 1
        if cnt > 5000: return False, "too many cells"
        if ev(a) <= 0 or ev(b) <= 0: return False, "nonpositive at %s" % float(a)
        # p(a + (b-a) y), y in (0,1) -> reverse & shift by 1 => coefficients of (1+x)^n p(a+(b-a)/(1+x))
        pa = tshift(q, a)
        h = b - a
        pa = [c * h ** k for k, c in enumerate(pa)]
        r = tshift(pa[::-1], Fr(1))
        if var(r) == 0: continue
        m = (a + b) / 2
        stack += [(a, m), (m, b)]
    return True, "no root in [%s, inf) (%d cells, tail bound B=%s)" % (T0, cnt, B)

# ---------- point evaluation by recurrence (cross-check, different algorithm) ----------
def Q_point(W, t, prec=21500):
    ctx.prec = prec
    tt = arb(to_fmpq(t)) if isinstance(t, Fr) else arb(t)
    al = arb(-1) / 2
    Lm, L = arb(0), arb(1)
    s = arb(to_fmpq(W[0])) * L
    for n in range(0, N):
        Ln = ((2 * n + 1 + al - tt) * L - (n + al) * Lm) / (n + 1)
        Lm, L = L, Ln
        if W[n + 1]: s += arb(to_fmpq(W[n + 1])) * L
    return s

# ---------- Arb zone check ----------
HIPREC = None
A_MONO = None  # list of arb monomial coeffs a_i of Q

def mono_convert(W, prec):
    ctx.prec = prec
    G = [arb(1)]
    for k in range(N): G.append(G[-1] * (arb(2 * k + 1) / 2))
    fac = [arb(1)]
    for k in range(1, N + 1): fac.append(fac[-1] * k)
    invfac = [1 / f for f in fac]
    A = [arb(0)] * (N + 1)
    for n in range(N + 1):
        if W[n]: A[N - n] = arb(to_fmpq(W[n])) * G[n]
    C = arb_poly(A) * arb_poly(invfac)
    cc = C.coeffs()
    a = []
    for i in range(N + 1):
        S = cc[N - i] if N - i < len(cc) else arb(0)
        v = S / (fac[i] * G[i])
        a.append(-v if i % 2 else v)
    return a, fac

def shift_coeffs(a, fac, m, r, prec):
    """d_j = Q^{(j)}(m) r^j / j!, m, r dyadic Fractions."""
    ctx.prec = prec
    am, ar = arb(to_fmpq(m)), arb(to_fmpq(r))
    E = [a[i] * fac[i] for i in range(N + 1)][::-1]
    B = [arb(1)]
    for k in range(1, N + 1): B.append(B[-1] * am / k)
    C = (arb_poly(E) * arb_poly(B)).coeffs()
    d = []
    rp = arb(1)
    for j in range(N + 1):
        S = C[N - j] if N - j < len(C) else arb(0)
        d.append(S / fac[j] * rp)
        rp *= ar
    return d

def cell_lb_pos(p, p1, p2, p3, x, y, depth, stats):
    """prove p>0 on [x,y] (fmpq) via 3rd-order Taylor model at midpoint."""
    stats[0] += 1
    X, Y = arb(x), arb(y)
    cell = X.union(Y)
    mid = (x + y) / 2
    hw = arb((y - x) / 2)
    M = arb(mid)
    m3 = abs(p3(cell))
    v0, v1, v2 = p(M), p1(M), p2(M)
    # derivative enclosure on cell: p1(M) +- (|p2(M)| hw + |p3| hw^2/2)
    dr = abs(v2) * hw + m3 * hw * hw / 2
    if v1 - dr > 0:
        if p(X) > 0: return True
    elif v1 + dr < 0:
        if p(Y) > 0: return True
    else:
        lb = v0 - abs(v1) * hw - abs(v2) * hw * hw / 2 - m3 * hw * hw * hw / 6
        if lb > 0: return True
    if depth > 45: return False
    return cell_lb_pos(p, p1, p2, p3, x, mid, depth + 1, stats) and cell_lb_pos(p, p1, p2, p3, mid, y, depth + 1, stats)

def shift_trunc(a, m, r, prec):
    """Return (d, RD): d_j coefficients of Q_D(m + r u) where Q_D = truncation of Q to degree D,
    and RD >= sup_{|t|<=m+r} |Q - Q_D| (rigorous, sum of |a_i| (m+r)^i, i>D)."""
    ctx.prec = prec
    X = arb(to_fmpq(m + r))
    s = arb(0); tails = [None] * (N + 2); tails[N + 1] = arb(0)
    xp = [arb(1)]
    for i in range(N): xp.append(xp[-1] * X)
    for i in range(N, -1, -1):
        s = s + abs(a[i]) * xp[i]; tails[i] = s
    lim = arb(2) ** -200
    D = N
    for k in range(N + 1):
        if tails[k + 1].upper() < lim:
            D = k; break
    RD = tails[D + 1].upper()
    S = arb_poly(a[:D + 1])(arb_poly([arb(to_fmpq(m)), arb(to_fmpq(r))]))
    return S.coeffs(), RD, D

def interval_job(job):
    a_lo, b_hi, m, r, prec = job
    t0 = time.time()
    d, RD, Dtr = shift_trunc(A_MONO, m, r, prec)
    NN = len(d) - 1
    absd = [abs(x) for x in d]
    mx = max(x.upper() for x in absd)  # arb
    # choose J: tail sum of |d_j| (j>J) <= 2^-120 * max
    tails = [None] * (NN + 2)
    tails[NN + 1] = arb(0)
    for j in range(NN, -1, -1):
        tails[j] = tails[j + 1] + absd[j]
    thr = mx * arb(2) ** -150
    J = NN
    for j in range(min(30, NN), NN + 1):
        if tails[j + 1].upper() < thr:
            J = j; break
    T = tails[J + 1].upper() + RD
    ctx.prec = 400
    p = arb_poly([x + 0 for x in d[:J + 1]])
    p1 = p.derivative(); p2 = p1.derivative(); p3 = p2.derivative()
    # shrink p by the tail: p_true >= p_J - T on |u|<=1
    p = p - T
    ulo = to_fmpq((a_lo - m) / r); uhi = to_fmpq((b_hi - m) / r)
    assert -1 <= (a_lo - m) / r and (b_hi - m) / r <= 1
    K0 = 64
    pts = [ulo + (uhi - ulo) * fmpq(k, K0) for k in range(K0 + 1)]
    stats = [0]
    ok = all(cell_lb_pos(p, p1, p2, p3, pts[k], pts[k + 1], 0, stats) for k in range(K0))
    return (float(a_lo), float(b_hi), ok, J, stats[0], prec, Dtr, time.time() - t0)

def zone_jobs(t1, T0, wscale=40):
    jobs = []
    a = t1
    first = True
    while a < T0:
        r0 = wscale * math.sqrt(float(a)) / 128.0
        q = Fr(2) ** -12
        b = Fr(math.floor((float(a) + 2 * r0) / float(q))) * q
        if b > T0: b = T0
        if b <= a: b = a + q
        if T0 - b < q * 8: b = T0
        m = Fr(round((a + b) / 2 / Fr(2) ** -30)) * Fr(2) ** -30
        rr = max(m - a, b - m)
        r = Fr(math.ceil(rr / Fr(2) ** -30)) * Fr(2) ** -30
        prec = int(1.4427 * 2 * math.sqrt(N * float(b)) + 1.4427 * float(b) / 2) + 300
        jobs.append((a, b, m, r, prec))
        a = b
    return jobs

def zone_check(jobs, nproc=3):
    with mp.get_context("fork").Pool(nproc) as pool:
        res = []
        for out in pool.imap_unordered(interval_job, jobs):
            log("    interval [%.6f, %.6f] ok=%s J=%d cells=%d prec=%d Dtrunc=%d %.1fs" % out)
            res.append(out)
    return all(o[2] for o in res), res

FAC = None

def main():
    global A_MONO, FAC
    tstart = time.time()
    cert = json.load(open(sys.argv[1]))
    ctl = sys.argv[sys.argv.index("--ctl") + 1] if "--ctl" in sys.argv else None
    sha, c, g = load(cert, tamper=(ctl == "bck_tamper"))
    t1 = F(cert["new_cutoff_t1"]); U = F(cert["claimed_U"]); T0 = F(cert["zone_end_T0"])
    tc = F(cert["base_cutoff_tc"])
    zone_only = None
    # ----- planted negative controls (applied to inputs) -----
    if ctl == "g0_up":        # F(0) must become > 0
        g[0] += Fr(1, 2 ** 10)
    elif ctl == "t1_low":     # cutoff below root
        t1 = t1 - Fr(1, 10 ** 9)
    elif ctl == "U_low":      # U under-rounded
        U = (t1 / (2 * PI_HI)) - Fr(1, 10 ** 18)
    elif ctl == "g_lead_neg": # D negative at infinity
        g[-1] = -g[-1]
    elif ctl and ctl.startswith("dip"):  # dip:<lo>:<hi>:<eps>  subtract eps*L_0, check only [lo,hi]
        _, lo, hi, eps = ctl.split(":")
        g[0] -= F(eps)
        zone_only = (F(lo), F(hi))
    ok_all = True
    def req(cond, msg):
        nonlocal ok_all
        log(("PASS " if cond else "FAIL ") + msg)
        ok_all = ok_all and cond
        return cond
    # expected SHA from VERDICT/cert, cross-checked against upstream download separately
    W = weights(c, g)
    req(sha == "ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8", "BCK file SHA-256 matches upstream-pinned hash")
    req(tc == BCK_TC, "base cutoff equals BCK published cutoff")
    req(len(c) == 8193 and len(g) <= 8193, "coefficient counts (8193 BCK, %d correction)" % len(g))
    req(all(x.denominator & (x.denominator - 1) == 0 for x in g), "correction coeffs dyadic")
    if zone_only is None and "--zone-only" not in sys.argv:
        q0 = Q0_exact(W)
        req(q0 < 0, "F(0)=Q(0) < 0 exact (Q(0)=%.6e)" % float(q0))
        req(0 < t1 < T0 and tc <= T0, "0 < t1 < T0 and tc <= T0")
        req(t1 <= 2 * PI_LO * U, "U >= t1/(2 pi) using pi lower bound (t1/(2pi_lo)=%.18f, U=%.18f)" % (float(t1 / (2 * PI_LO)), float(U)))
        req(U < BCK_U, "U < BCK 0.303490059061597222 (gap %.6e)" % float(BCK_U - U))
        okD, msg = D_tail_ok(g, T0)
        req(okD, "D > 0 on [T0, inf): " + msg)
        qt1 = Q_point(W, t1)
        req(qt1 > 0, "Q(t1) > 0 by independent recurrence eval (Q(t1)=%s)" % qt1.str(5))
        log("  exact-stage time %.1fs" % (time.time() - tstart))
        if not ok_all and ctl:
            log("RESULT: REJECTED (early)"); return
    t2 = time.time()
    A_MONO, FAC = mono_convert(W, 7000)
    log("  monomial conversion %.1fs" % (time.time() - t2))
    if zone_only:
        lo, hi = zone_only
        m = (lo + hi) / 2; r = (hi - lo) / 2
        prec = int(1.4427 * 2 * math.sqrt(N * float(hi)) + 1.4427 * float(hi) / 2) + 300
        for tt in (lo, hi):
            log("  Q_bad(%s) = %s" % (float(tt), Q_point(W, tt).str(5)))
        out = interval_job((lo, hi, m, r, prec))
        log("    interval [%.6f, %.6f] ok=%s J=%d cells=%d prec=%d Dtrunc=%d %.1fs" % out)
        req(out[2], "Q > 0 on planted-dip interval")
    else:
        alljobs = zone_jobs(t1, T0)
        part = sys.argv[sys.argv.index("--part") + 1] if "--part" in sys.argv else "0/1"
        pk, pK = map(int, part.split("/"))
        jobs = [jb for i, jb in enumerate(alljobs) if i % pK == pk]
        log("  zone [t1, T0] split into %d intervals; this run checks part %s: %d intervals" % (len(alljobs), part, len(jobs)))
        log("  partition breakpoints: " + " ".join("%.6f" % float(jb[0]) for jb in alljobs) + " %.6f" % float(alljobs[-1][1]))
        okz, res = zone_check(jobs)
        jobs = alljobs
        # coverage check
        cov = sorted((j[0], j[1]) for j in jobs)
        contiguous = cov[0][0] == t1 and cov[-1][1] == T0 and all(cov[i][1] == cov[i + 1][0] for i in range(len(cov) - 1))
        req(contiguous, "zone intervals cover [t1, T0] contiguously")
        req(okz, "Q > 0 on all %s-part intervals of [t1, T0] (Arb Taylor shift + adaptive cells)" % part)
    log("TOTAL %.1fs" % (time.time() - tstart))
    log("RESULT: " + ("VALID" if ok_all else "REJECTED"))

if __name__ == "__main__":
    main()
