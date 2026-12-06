"""Independent auditor verifier for the 81a (Brun constant) upper-bound claim.
No code shared with ../src or ../verify_win.py.

B <= B(x0) + T,  T = 2 int_0^inf N(y)/(x0+y)^2 dy,  N(y) = pi2(x0+y)-pi2(x0)
N(y) <= min(y+1, U(ceil y) + 2 ceil(y)^(1/2)),  U(n) = n*K(log n),  K(u) = 8C/(u(u+F(u))),
F = max(0, A6 + A7/u - A8 e^{-alpha u/2}/u - A9 e^{-u/2}/u)  (PT2018 (10), published constants).

Quadrature method (different from solver): Chebyshev's integral inequality.  On a u-cell [a,b],
K is decreasing and w(u)=e^{2u}/(x0+e^u)^2 increasing, so int K w <= (1/h) int K * int w.
int K du <= int 8C/(u(u+Fa)) du = (8C/Fa) log(b(a+Fa)/(a(b+Fa)))  with Fa = F_lower(a) (F nondecreasing).
"""
import sys, gzip, re, math, json, time, hashlib
from fractions import Fraction
from flint import arb, ctx
ctx.prec = 200

def log(*a):
    print(*a, flush=True)

# ---------------- constants (from PT2018 published + PT text) -----------------
PT = dict(C='1.320324', A6='8.72606', A7='-8.13199', A8='14580.01753', A9='27.63359')
X0 = 4 * 10**18
PI2_X0 = 3023463123235320  # PT Lemma 5
# OEIS A007508 pi2(10^n) (independent memory reference)
OEIS = {10**7: 58980, 10**8: 440312, 10**9: 3424506, 10**10: 27412679, 10**11: 224376048,
        10**12: 1870585220, 10**13: 15834664872, 10**14: 135780321665, 10**15: 1177209242304,
        10**16: 10304195697298, 10**17: 90948839353159, 10**18: 808675888577436}

# ---------------- T: sieve tail -----------------
def tail_bound(consts=PT, h_small=1e-3, rel=1e-4, UEND=20000):
    C = arb(consts['C']); A6 = arb(consts['A6']); A7 = arb(consts['A7'])
    A8 = arb(consts['A8']); A9 = arb(consts['A9']); al = arb(2) / 5
    assert arb(consts['A7']) < 0  # F_lower monotone nondecreasing requires A7<0
    x0 = arb(X0)
    def Flo(u):
        v = A6 + A7 / u - A8 * (-(al / 2) * u).exp() / u - A9 * (-u / 2).exp() / u
        return arb(0) if not (v.lower() > 0) else v.lower()
    def W(u):  # antiderivative in u of w(u) = int y/(x0+y)^2 dy, y=e^u
        y = u.exp(); return (x0 + y).log() + x0 / (x0 + y)
    def Kint(a, b):  # upper bound of int_a^b K du
        Fa = Flo(a)
        if Fa == 0 or not (Fa > 0):
            return 8 * C * (1 / a - 1 / b)
        return 8 * C / Fa * ((b * (a + Fa)) / (a * (b + Fa))).log()
    main = arb(0); a = arb(16); Wa = W(a); n = 0
    while True:
        af = float(a.mid())
        h = max(h_small, rel * af) if af > 120 else h_small
        b = a + arb(h)
        last = float(b.mid()) >= UEND
        if last: b = arb(UEND)
        Wb = W(b)
        main += Kint(a, b) * (Wb - Wa) / (b - a)
        n += 1; a, Wa = b, Wb
        if last: break
    main = 2 * main
    Fe = Flo(arb(UEND)); assert Fe > 0
    tail = 2 * 8 * C / Fe * ((arb(UEND) + Fe) / arb(UEND)).log()  # w<=1 beyond
    K16 = 8 * C / (arb(16) * (arb(16) + Flo(arb(16))))
    e16 = arb(16).exp()
    small = 2 * (e16 * e16 / 2 + e16) / (x0 * x0)          # y<=e^16 : N(y)<=y+1
    rnd = 2 * (K16 + 2) / x0                               # U(ceil y)<=yK(u)+K(16); sqrt(ceil y)<=sqrt y+1
    sq = 2 * arb.pi() / x0.sqrt()                          # 2 int 2 sqrt(y)/(x0+y)^2
    T = main + tail + small + rnd + sq
    return dict(T_upper=float(T.upper()) , T_arb=T, cells=n, main=main.str(15), tail=tail.str(10))

# ---------------- tables -----------------
LINE = re.compile(r'^\s*(\d+)d(\d+)\s+(\d+)\s')
def load_tables(d):
    pts = {}
    for n in range(16):
        with gzip.open(f'{d}/2d{n:02d}.txt.gz', 'rt') as f:
            for line in f:
                m = LINE.match(line)
                if not m: continue
                x = int(m.group(1)) * 10**int(m.group(2)); c = int(m.group(3))
                if x in pts and pts[x] != c: raise ValueError(f'conflict at {x}')
                pts[x] = c
    return pts

def check_tables(pts):
    xs = sorted(pts)
    for a, b in zip(xs, xs[1:]):
        if pts[b] < pts[a]: raise ValueError(f'non-monotone pi2 between {a} and {b}')
        if pts[b] - pts[a] > (b - a) // 6 + 2: raise ValueError(f'impossible density in ({a},{b}]')
    for x, c in OEIS.items():
        if pts.get(x) != c: raise ValueError(f'pi2({x}) mismatch with OEIS A007508')
    if pts.get(X0) != PI2_X0: raise ValueError('pi2(x0) mismatch with PT Lemma 5')
    # Hardy-Littlewood plausibility: |pi2(x) - 2C2 li2(x)| <= sqrt(x) log x  (observed max ~1e-3 of this)
    from mpmath import mp, li, mpf, log as mlog, sqrt as msqrt
    mp.dps = 30; C2x2 = mpf('1.32032363169373914785562422')
    worst = 0
    for x in xs:
        if x < 10**6: continue
        X = mpf(x); L = mlog(X)
        dev = abs(pts[x] - C2x2 * (li(X) - X / L)) / (msqrt(X) * L)
        worst = max(worst, float(dev))
        if dev > 0.03: raise ValueError(f'pi2({x}) implausible vs 2C2 li2 (dev ratio {float(dev):.3g})')
    print('  HL check worst |pi2-2C2li2|/(sqrt(x)log x) =', f'{worst:.3g}', flush=True)

def bin_sum(pts, lo_x, hi_x):
    """rigorous [lower, upper] for sum over twin p in (lo_x, hi_x] of 1/p+1/(p+2) (pi2 counts smaller prime <= x)."""
    xs = sorted(x for x in pts if lo_x <= x <= hi_x)
    assert xs[0] == lo_x and xs[-1] == hi_x
    S = 10**40; up = 0; dn = 0
    for a, b in zip(xs, xs[1:]):
        d = pts[b] - pts[a]
        up += -((-d * S) // (a + 1)) - ((-d * S) // (a + 3))   # ceil
        dn += (d * S) // b + (d * S) // (b + 2)                # floor
    dn = Fraction(dn, S); up = Fraction(up, S)
    return dn, up, len(xs) - 1

def sieve_B(N):
    import numpy as np
    s = np.ones(N + 3, dtype=bool); s[:2] = False
    for p in range(2, int(math.isqrt(N + 2)) + 1):
        if s[p]: s[p * p::p] = False
    p = np.nonzero(s[:N + 1] & s[2:N + 3])[0]
    terms = (1.0 / p).tolist() + (1.0 / (p + 2)).tolist()
    S = math.fsum(terms); err = 4e-15
    return len(p), Fraction(S) - Fraction(err), Fraction(S) + Fraction(err)

def main():
    root = sys.argv[1] if len(sys.argv) > 1 else '..'
    t0 = time.time()
    res = {}
    # T
    tb = tail_bound(); res['T'] = {k: v for k, v in tb.items() if k != 'T_arb'}
    log('T:', json.dumps(res['T']), f'{time.time()-t0:.1f}s')
    # tables
    pts = load_tables(f'{root}/data'); check_tables(pts)
    log('tables ok:', len(pts), 'checkpoints')
    # own sieve to 1e8 and consistency with Nicely B(1e12)
    c8, b8lo, b8hi = sieve_B(10**8)
    if c8 != pts[10**8]: raise ValueError('own sieve pi2(1e8) mismatch')
    lo, up, _ = bin_sum(pts, 10**8, 10**12)
    br = (b8lo + lo, b8hi + up)
    log('own bracket B(1e12):', float(br[0]), float(br[1]), f'{time.time()-t0:.1f}s')
    nic = (Fraction('1.8065924'), Fraction('1.8065925'))
    if not (nic[0] <= br[1] and br[0] <= nic[1]): raise ValueError('Nicely B(1e12) inconsistent')
    # Route A
    lo, up, nb = bin_sum(pts, 10**12, X0)
    BA = (nic[0] + lo, nic[1] + up)
    nicB = (Fraction('1.83180806343237901198'), Fraction('1.83180806343237901199'))
    lo2, up2, _ = bin_sum(pts, 2 * 10**16, X0)
    BB = (nicB[0] + lo2, nicB[1] + up2)
    lo3, up3, _ = bin_sum(pts, 10**12, 2 * 10**16)
    if not (nic[0] + lo3 <= nicB[0] <= nic[1] + up3): raise ValueError('Nicely B(2e16) inconsistent with tables')
    T = Fraction(tb['T_arb'].upper().str(30, radius=False))  # decimal upper endpoint
    T = T + Fraction(1, 10**25)
    res['routeA'] = dict(B_x0=[float(BA[0]), float(BA[1])], total=float(BA[1] + T), bins=nb)
    res['routeB'] = dict(B_x0=[float(BB[0]), float(BB[1])], total=float(BB[1] + T))
    res['ok_A_2.28103'] = BA[1] + T < Fraction('2.28103')
    res['ok_B_2.281025'] = BB[1] + T < Fraction('2.281025')
    res['ok_below_rex_certified'] = BA[1] + T < Fraction('2.2810409776')
    log(json.dumps(res, default=str), f'{time.time()-t0:.1f}s')
    return res, BA, BB, T, pts

if __name__ == '__main__':
    main()
