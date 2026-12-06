#!/usr/bin/env python3
"""Independent auditor verifier for tao 93a upper bound.
Witness f(x) = sum_k w_k L_{2k}^{(-1/2)}(2 pi x^2) e^{-pi x^2}, w = BCK c + g (g padded).
Each term is a +1 Hermite eigenfunction => f = f^.  With t = 2 pi x^2:
  need F(0) < 0, F(t) >= 0 for t >= t1  =>  A(f)^2 = A(f)A(f^) <= t1/(2 pi) <= U.
F >= 0 on [t1,T0]: own Taylor-model certification in Arb.
F >= 0 on [T0,inf): BCK Lean theorem P >= 0 on [tc,inf) (T0>=tc) plus D>0 there (exact Descartes/Sturm).
"""
import sys, json, hashlib, time, math
from fractions import Fraction as Q
import flint
from flint import arb, arb_poly, fmpq, fmpq_poly, fmpz

ROOT = "/home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_4/"
BCK_U = Q(151745029530798611, 500000000000000000)
BCK_TC = Q(1906884279970892581, 10**18)
BCK_SHA = "ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8"

def A(x):
    x = Q(x); return arb(fmpz(x.numerator)) / fmpz(x.denominator)

def load(cert_path, bck_path=ROOT + "BCK-degree-16384.json", check_sha=True):
    raw = open(bck_path, 'rb').read()
    if check_sha and hashlib.sha256(raw).hexdigest() != BCK_SHA:
        raise ValueError("BCK SHA mismatch")
    bck = json.loads(raw)
    c = [Q(s) for s in bck["coefficients"]]
    cert = json.load(open(cert_path)) if isinstance(cert_path, str) else cert_path
    g = [Q(s) for s in cert["g_modes"]]
    return c, g, cert

def lag_weights(c, g):
    """weights W_n on L_n^{(-1/2)}, n = 0..2K (odd n zero)."""
    K = len(c)
    W = [Q(0)] * (2 * K - 1)
    for k in range(K):
        W[2 * k] = c[k] + (g[k] if k < len(g) else 0)
    return W

def F0_exact(W):
    # L_n^{(-1/2)}(0) = binom(n-1/2, n) = prod_{i=1..n} (i-1/2)/i
    s = Q(0); b = Q(1)
    for n in range(len(W)):
        if n > 0: b = b * Q(2 * n - 1, 2 * n)
        s += W[n] * b
    return s

def eval_rec(W, t, prec=400):
    """Arb ball of sum W_n L_n^{(-1/2)}(t) by three-term recurrence."""
    old = flint.ctx.prec; flint.ctx.prec = prec
    t = A(t); al = arb(-1) / 2
    Lm, L = arb(0), arb(1); s = A(W[0])
    for n in range(0, len(W) - 1):
        Ln = ((2 * n + 1 + al - t) * L - (n + al) * Lm) / (n + 1)
        Lm, L = L, Ln
        if W[n + 1]: s += A(W[n + 1]) * L
    flint.ctx.prec = old
    return s

def exact_D_poly(g):
    """exact fmpq_poly of D(t) = sum g_k L_{2k}^{(-1/2)}(t), via explicit coefficients."""
    D = fmpq_poly([0])
    for k, gk in enumerate(g):
        n = 2 * k
        # L_n^a(t) = sum_m (-1)^m binom(n+a, n-m) t^m / m!
        co = []
        for m in range(n + 1):
            # binom(n-1/2, n-m) = prod_{i=1}^{n-m} (m - 1/2 + i)/i
            b = Q(1)
            for i in range(1, n - m + 1): b *= Q(2 * m - 1 + 2 * i, 2 * i)
            co.append(fmpq(((-1) ** m * b / math.factorial(m)).numerator, ((-1) ** m * b / math.factorial(m)).denominator))
        D += fmpq_poly(co) * fmpq(gk.numerator, gk.denominator)
    return D

def sturm_count(p, a):
    """number of distinct real roots of fmpq_poly p in (a, inf), exact Sturm."""
    a = fmpq(Q(a).numerator, Q(a).denominator)
    seq = [p, p.derivative()]
    while seq[-1].degree() > 0:
        r = seq[-2] % seq[-1]
        if r == 0: break
        seq.append(-r)
    def sgn(x): return (x > 0) - (x < 0)
    def V(vals):
        s = [v for v in vals if v != 0]
        return sum(1 for i in range(len(s) - 1) if s[i] != s[i + 1])
    va = V([sgn(q(a)) for q in seq])
    vinf = V([sgn(q.coeffs()[-1]) for q in seq])
    return va - vinf, (seq[-1].degree() > 0)

def var(co):
    s = [x for x in co if x != 0]
    return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))

def no_root_interval(p, a, b, depth=0):
    """Descartes/VCA: True if p has no root in [a,b] (certified). p(a+(b-a)/(1+x))(1+x)^n."""
    n = p.degree()
    if p(a) == 0 or p(b) == 0: return False
    q = p(fmpq_poly([a, b - a]))            # p(a + (b-a) y), y in [0,1]
    co = q.coeffs() + [fmpq(0)] * (n + 1 - len(q.coeffs()))
    r = fmpq_poly(co[::-1])                  # y^n q(1/y)
    r = r(fmpq_poly([1, 1]))                 # x = 1/y - 1 >= 0
    v = var(r.coeffs())
    if v == 0: return True
    if depth > 30: return False
    m = (a + b) / 2
    return no_root_interval(p, a, m, depth + 1) and no_root_interval(p, m, b, depth + 1)

def D_pos_after(D, T0):
    """D > 0 on [T0, inf): D(T0)>0, no roots in [T0,B], D(B+s) has positive coeffs."""
    T0 = fmpq(Q(T0).numerator, Q(T0).denominator)
    if not D(T0) > 0: return False
    B = T0
    for _ in range(40):
        if var(D(fmpq_poly([B, 1])).coeffs()) == 0 and all(x >= 0 for x in D(fmpq_poly([B, 1])).coeffs()): break
        B = 2 * B
    else:
        return False
    return no_root_interval(D, T0, B) and D(B) > 0

# ---------- monomial / Taylor machinery (Arb) ----------
def mono_A(W, prec):
    """A_m = m! a_m (a_m monomial coeffs of F):
    A_m = (-1)^m / Gamma(m+1/2) * sum_n W_n Gamma(n+1/2)/(n-m)!  (Gamma ratios w.r.t. Gamma(1/2))."""
    flint.ctx.prec = prec
    N = len(W) - 1
    G = [arb(1)]
    for n in range(1, N + 1): G.append(G[-1] * (arb(2 * n - 1) / 2))
    invf = [arb(1)]
    for k in range(1, N + 1): invf.append(invf[-1] / k)
    U = arb_poly([A(W[N - i]) * G[N - i] for i in range(N + 1)])
    R = (U * arb_poly(invf)).coeffs()          # R[N-m] = sum_n W_n G_n /(n-m)!
    return [(-1) ** m * R[N - m] / G[m] for m in range(N + 1)]

def taylor_from_A(Am, cen, prec):
    """q_j = (1/j!) sum_m A_m cen^{m-j}/(m-j)!  (all Taylor coefficients of F at cen)."""
    flint.ctx.prec = prec
    N = len(Am) - 1
    invf = [arb(1)]
    for k in range(1, N + 1): invf.append(invf[-1] / k)
    c = A(cen); pw = [arb(1)]
    for k in range(1, N + 1): pw.append(pw[-1] * c / k)   # c^k/k!
    Ar = arb_poly([Am[N - i] for i in range(N + 1)])
    S = (Ar * arb_poly(pw)).coeffs()           # S[N-j] = sum_m A_m c^{m-j}/(m-j)!
    return [S[N - j] * invf[j] for j in range(N + 1)]

def shift(e, d):
    """coefficients of e(d+u) in u."""
    p = arb_poly(e)
    return p(arb_poly([d, arb(1)])).coeffs()

def cert_cell(e, r, tail, depth, stats):
    """e: Taylor coeffs around cell center valid for |u|<=r with extra additive error 'tail'.
    returns True if certified F>0 on the cell."""
    stats[0] += 1
    s = arb(0); p = arb(1)
    for j in range(1, len(e)):
        p = p * r; s += abs(e[j]) * p
    lb = e[0] - s - tail
    if lb > 0:
        stats[1] = lb if stats[1] is None else arb.min(stats[1], lb)
        return True
    if e[0] + tail < 0 or depth > 40 or stats[0] > 300000:
        stats[2] = False; return False
    for sgn in (-1, 1):
        d = sgn * r / 2
        e2 = shift(e, d)
        dd = min(len(e2) - 1, 24)
        t2 = arb(0); p = (r / 2) ** (dd + 1)
        for j in range(dd + 1, len(e2)):
            t2 += abs(e2[j]) * p; p *= r / 2
        if not cert_cell(e2[:dd + 1], r / 2, tail + t2, depth + 1, stats): return False
    return True

def zone_interval(args):
    lo, hi, J = args
    W = _G['W']; Am = _G['Am']
    t0 = time.time()
    lo, hi = Q(lo), Q(hi); cen = (lo + hi) / 2; H = (hi - lo) / 2
    N = len(W) - 1
    prec = int(2 * math.sqrt(N * float(hi)) / math.log(2)) + 260
    q = taylor_from_A(Am, cen, prec)
    flint.ctx.prec = prec
    Ha = A(H); p = Ha ** (J + 1); tail = arb(0)
    for j in range(J + 1, N + 1):
        tail += abs(q[j]) * p; p *= Ha
    e = q[:J + 1]
    omega = math.sqrt(N / float(lo))
    ncell = max(1, math.ceil(float(2 * H) * omega / 2))
    w = 2 * H / ncell
    stats = [0, None, True]
    for i in range(ncell):
        x0 = -H + w * i + w / 2           # cell centre offset
        e1 = shift(e, A(x0))
        dd = 60
        t1 = arb(0); pp = A(w / 2) ** (dd + 1)
        for j in range(dd + 1, len(e1)):
            t1 += abs(e1[j]) * pp; pp *= A(w / 2)
        if not cert_cell(e1[:dd + 1], A(w / 2), tail + t1, 0, stats):
            return (False, float(lo), float(hi), float(cen + x0), stats[0], None, prec, time.time() - t0, float(tail.upper()))
    m = stats[1]
    return (True, float(lo), float(hi), None, stats[0], float(m.lower()), prec, time.time() - t0, float(tail.upper()))

_G = {}
def zone_check(W, pts, J=320, nproc=4):
    import multiprocessing as mp
    N = len(W) - 1
    pmax = int(2 * math.sqrt(N * float(max(pts))) / math.log(2)) + 300
    t0 = time.time()
    _G['W'] = W; _G['Am'] = mono_A(W, pmax)
    print(f"    monomial conversion at {pmax} bits: {time.time()-t0:.1f}s", flush=True)
    jobs = [(pts[i], pts[i + 1], J) for i in range(len(pts) - 1)]
    jobs.sort(key=lambda j: -float(j[2]))
    with mp.get_context('fork').Pool(nproc) as pool:
        res = list(pool.imap_unordered(zone_interval, jobs))
    return res

def log(msg, f=None):
    print(msg, flush=True)
    if f:
        with open(f, 'a') as fh: fh.write(msg + "\n")

ZONE_PTS_INNER = [Q(26, 10), Q(35, 10), Q(5), Q(7), Q(95, 10), Q(125, 10), Q(16), Q(20), Q(25), Q(31)]

def main_check(cert, c, g, out=None, do_zone=True, check_sha_ok=True):
    """returns (ok, list of (name, pass))"""
    res = []
    def req(cond, msg):
        res.append((msg, bool(cond))); log(("  PASS " if cond else "  FAIL ") + msg, out)
        return bool(cond)
    tc = Q(cert["base_cutoff_tc"]); T0 = Q(cert["zone_end_T0"]); t1 = Q(cert["new_cutoff_t1"]); U = Q(cert["claimed_U"])
    ok = req(tc == BCK_TC, f"tc equals BCK Lean cutoff {BCK_TC}")
    ok &= req(len(g) <= len(c), f"g has {len(g)} modes on L_{{2k}} (each self-Fourier, +1 eigenvalue)")
    ok &= req(T0 >= tc and 0 < t1 < T0, f"ordering 0 < t1 < T0, T0 >= tc (t1={float(t1):.15f}, T0={float(T0)})")
    W = lag_weights(c, g)
    f0 = F0_exact(W)
    ok &= req(f0 < 0, f"F(0) < 0 exact rational (F(0) = {float(f0):.6e})")
    v = eval_rec(W, t1, 24000)
    ok &= req(v > 0, f"F(t1) > 0 (Arb recurrence 24000 bits: {v.str(6)})")
    pi_lo = arb.pi()  # ball
    flint.ctx.prec = 300
    bound = A(t1) / (2 * arb.pi())
    ok &= req(bound < A(U), f"t1/(2pi) = {bound.str(25)} < U = {float(U):.18f} (rigorous)")
    ok &= req(U < BCK_U, f"U < BCK {float(BCK_U):.18f} (gap {float(BCK_U-U):.4e})")
    # D > 0 on [T0, inf)
    t0 = time.time()
    D = exact_D_poly(g)
    dp = D_pos_after(D, T0)
    DT0 = D(fmpq(T0.numerator, T0.denominator))
    ok &= req(dp, f"D > 0 on [T0, inf): exact Descartes/VCA subdivision, D(T0) = {float(Q(int(DT0.p), int(DT0.q))):.4e} ({time.time()-t0:.1f}s)")
    if do_zone and ok:
        t0 = time.time()
        pts = [t1] + [p for p in ZONE_PTS_INNER if t1 < p < T0] + [T0]
        rs = zone_check(W, pts)
        for r in sorted(rs, key=lambda r: r[1]):
            log(f"    [{r[1]:.6f},{r[2]:.4f}] ok={r[0]} cells={r[4]} minLB(F)={r[5]} prec={r[6]} tail={r[8]:.2e} fail_at={r[3]} {r[7]:.1f}s", out)
        ok &= req(all(r[0] for r in rs), f"F > 0 on [t1, T0] (own Arb Taylor models, {time.time()-t0:.1f}s)")
    return ok, res

if __name__ == "__main__":
    out = sys.argv[2] if len(sys.argv) > 2 else None
    T = time.time()
    c, g, cert = load(sys.argv[1])
    log(f"== main check of {sys.argv[1]}", out)
    ok, _ = main_check(cert, c, g, out)
    log(f"MAIN: {'VALID' if ok else 'INVALID'}  ({time.time()-T:.1f}s)", out)
