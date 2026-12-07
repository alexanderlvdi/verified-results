#!/usr/bin/env python3
"""Independent auditor verifier for the 81a claim B < CLAIM (route A).
Written from the mathematical definitions; no code shared with the solver.

B = sum_{p, p+2 prime} f(p),  f(t) = 1/t + 1/(t+2)  (decreasing).
(1) B(x0) <= B(N1)_hi + sum over table bins (a,b] of a rearrangement bound:
    n(a+s) := #{a<p<=a+s} <= c(s) := min(d, floor(G(s)))  for integer s >= S_LEMMA,
    G(s) = U(s) + 2 sqrt(s), U(s) = 8Cs/(log s (log s + F(s))), F = max(0, ...)  (PT Lemma 2, shifted as Rex2026).
    The k-th pair p_k > a + s whenever c(s) < k, so f(p_k) <= f(a+s+1).  Exact greedy-placement bound.
(2) T = sum_{p > x0} f(p) <= 2 int_0^inf n(x0+y)/(x0+y)^2 dy, n(x0+y) <= y+1 (trivial) or
    <= (y+1) K(log y) + 2 sqrt(y+1), K(u) = 8C/(u(u+F(e^u))) decreasing; first-order cells in u, exact y-weights.
Usage: audit_verify.py ROOT [mode]   modes: main | nc_*   (negative controls)
"""
import sys, gzip, math, time, json
import numpy as np
from flint import arb, ctx
ctx.prec = 200
t_start = time.time()
def log(*a):
    print(f"[{time.time()-t_start:6.1f}s]", *a, flush=True)

ROOT = sys.argv[1]; MODE = sys.argv[2] if len(sys.argv) > 2 else 'main'
X0 = 4 * 10**18
PI2_X0 = 3023463123235320
N1 = 10**12
BN1_HI = 1.8065925          # Nicely B(1e12) upper, as cited in PT2018 Lemma 6
CLAIM = 2.2810294
CONST = dict(C='1.320324', A6='8.72606', A7='-8.13199', A8='14580.01753', A9='27.63359')
S_LEMMA = 8886111           # > e^16: lemma used only for interval lengths >= e^16 (Rex's threshold)
GRID_R = 2e-3               # geometric grid ratio for s in bins
TAIL_C = 2e-8               # cell ratio in u for tail
UEND = 100.0   # numeric cells on [log Y0, 100]; closed form beyond

if MODE == 'nc_A8v1': CONST['A8'] = '22267.54'   # arXiv-v1 (weaker) constant substituted
if MODE == 'nc_bn1': BN1_HI = 1.8065935       # Nicely B(1e12) upper overstated by 1e-6
Cc, A6, A7, A8, A9 = (arb(CONST[k]) for k in ('C', 'A6', 'A7', 'A8', 'A9'))

def F_arb(u):  # u = log x, returns lower bound of F (F = max(0, v)); F nondecreasing in x
    v = A6 + A7/u - A8/((u/5).exp()*u) - A9/((u/2).exp()*u)
    lo = v.lower()
    return arb(0) if lo < 0 else lo

def G_up(s):   # rigorous upper bound for U(s)+2sqrt(s), integer s
    x = arb(s); u = x.log()
    return (8*Cc*x/(u*(u + F_arb(u))) + 2*x.sqrt()).upper()

# ---------------- tables ----------------
def load_tables():
    tab = {}
    for n in range(16):
        with gzip.open(f"{ROOT}/data/2d{n:02d}.txt.gz", 'rt') as fh:
            for line in fh:
                w = line.split()
                if len(w) < 2 or not w[0][0].isdigit(): continue
                m, e = w[0].split('d'); x = int(m) * 10**int(e); c = int(w[1])
                if x in tab and tab[x] != c: raise SystemExit(f"REJECT: inconsistent duplicate at {x}")
                tab[x] = c
    return tab

def sieve_pi2_checks(tab):
    L = 10**8 + 3
    s = np.ones(L, dtype=bool); s[:2] = False
    for p in range(2, int(L**0.5) + 1):
        if s[p]: s[p*p::p] = False
    tw = np.nonzero(s[:-2] & s[2:])[0]
    for X in (10**6, 10**7, 10**8, 2*10**7, 5*10**7):
        if X in tab:
            mine = int(np.searchsorted(tw, X, side='right'))
            if mine != tab[X]: raise SystemExit(f"REJECT: table pi2({X})={tab[X]} != own sieve {mine}")
    return tw

def bx0_upper(tab, pack=True, n1=N1, bn1=BN1_HI):
    xs = sorted(x for x in tab if n1 <= x <= X0)
    assert xs[0] == n1 and xs[-1] == X0
    if tab[X0] != PI2_X0: raise SystemExit("REJECT: pi2(x0) mismatch with PT2018 Lemma 5")
    # global integer grid of interval lengths
    Sint = [S_LEMMA]
    while Sint[-1] < X0: Sint.append(-(-Sint[-1] * (10**6 + int(GRID_R*1e6)) // 10**6))
    Sint = Sint[:len(Sint)]
    Gv = np.array([math.floor(float(G_up(s)) * (1 + 1e-15)) + 1 for s in Sint], dtype=np.float64)  # >= floor(G)
    # n monotone in s => c_j = min_{k>=j} G_k still valid; enforce nondecreasing
    Gv = np.minimum.accumulate(Gv[::-1])[::-1]
    Sarr = np.array(Sint, dtype=np.float64)
    total = 0.0; plain = 0.0; nb = 0
    for a, b in zip(xs, xs[1:]):
        d = tab[b] - tab[a]
        if d < 0: raise SystemExit(f"REJECT: pi2 decreasing at {b}")
        if d > (b - a) // 6 + 1: raise SystemExit(f"REJECT: impossible count in ({a},{b}]")
        fa = 1.0/(a+1) + 1.0/(a+3)
        plain += d * fa
        if d == 0: continue
        nb += 1
        if not pack:
            total += d * fa; continue
        w = b - a
        J = int(np.searchsorted(Sarr, w, side='right'))   # indices 0..J-1 have s_j <= w
        J = min(J, int(np.searchsorted(Gv, d, side='left')) + 1)  # beyond first j with c_j=d nothing changes
        c = np.minimum(Gv[:J], d)
        # first c_0 pairs: p >= a+1; pairs (c_{j-1}, c_j]: p > a+s_{j-1}; rest (d - c_{J-1}): p > a+s_{J-1}
        pos = a + 1.0 + Sarr[:J]            # f evaluated at a+s+1 (lower position bound)
        fpos = 1.0/pos + 1.0/(pos + 2.0)
        inc = np.diff(c)
        val = c[0]*fa + float(np.dot(inc, fpos[:-1])) + (d - c[-1]) * fpos[-1] if J > 0 else d*fa
        total += val
    slack = 1e-11
    return bn1 + total*(1+slack), bn1 + plain*(1+slack), nb

def tail_upper():
    x0 = float(X0)
    # [0, Y0]: n <= y+1:  2 int_0^Y0 (y+1)/(x0+y)^2 <= 2 (Y0^2/2 + Y0)/x0^2
    Y0 = float(S_LEMMA)
    small = 2*(Y0*Y0/2 + Y0)/x0**2
    # sqrt part: 4 int_0^inf sqrt(y+1)/(x0+y)^2 <= 4 int (sqrt y + 1)/(x0+y)^2 = 4(pi/(2 sqrt x0) + 1/x0)
    sq = 4*(math.pi/(2*math.sqrt(x0)) + 1/x0)
    u0 = math.log(Y0)
    # K decreasing (u(u+F) increasing, F nondecreasing); K(u) for u>=log(y) since N>=y
    # cells u_{i+1} = u_i (1+c) on [u0, UEND]
    ncell = int(math.ceil(math.log(UEND/u0)/math.log1p(TAIL_C)))
    main = 0.0
    CH = 4_000_000
    Cf = float(Cc.upper()); a6, a7, a8, a9 = (float(v.mid()) for v in (A6, A7, A8, A9))
    # float F lower bound: subtract a small margin
    for st in range(0, ncell, CH):
        i = np.arange(st, min(st+CH, ncell), dtype=np.float64)
        ul = u0 * np.exp(i*math.log1p(TAIL_C))
        ur = np.minimum(ul*(1+TAIL_C), UEND)
        v = a6 + a7/ul - a8/(np.exp(ul/5)*ul) - a9/(np.exp(ul/2)*ul) - 1e-9
        Fl = np.maximum(v, 0.0)
        K = 8*Cf/(ul*(ul+Fl)) * (1 + 1e-13)
        yl = np.exp(ul); d = yl*np.expm1(ur-ul)
        A = x0 + yl; t = d/A
        # g(t) = log1p(t) - t/(1+t), series for small t
        g = np.where(t < 1e-4, t*t*(0.5 - t*(2/3) + t*t*0.75), np.log1p(t) - t/(1+t))
        g = np.maximum(g, 0) * (1 + 1e-12) + 1e-300
        wgt = g + (yl + 1)/A * t/(1+t)
        main += math.fsum(2*K*wgt)
    main *= (1 + 1e-10)
    # u >= UEND=100: F(e^u) >= A6 + A7/u - delta, delta = A8 e^{-20}/100 + A9 e^{-50}/100 < 4e-7.
    # weight (y+1) y/(x0+y)^2 <= 1 + e^{-u} <= 1 + e^{-100}.  K <= 8C/(u^2 + p u + q), p = A6-delta, q = A7.
    # 2 int_U^inf 8C/((u-r1)(u-r2)) du = 16C/(r1-r2) * log((U-r2)/(U-r1)).
    dl = arb('4e-7'); p = A6 - dl; q = A7
    disc = (p*p - 4*q).sqrt(); r1 = (-p + disc)/2; r2 = (-p - disc)/2
    U = arb(UEND)
    tail_arb = 16*Cc/(r1 - r2) * ((U - r2)/(U - r1)).log() * (1 + arb(-100).exp())
    tail = float(tail_arb.upper()) * (1 + 1e-15)
    return main + small + sq + tail, ncell, main

if __name__ == '__main__':
    tab = load_tables()
    log("tables loaded:", len(tab), "points")
    if MODE == 'nc_tab':      # tamper a single table count (inside a bin)
        tab[3001 * 10**15] -= 10**9
    if MODE == 'nc_pi2x0':
        tab[X0] += 1
    if MODE == 'nc_tab_small':   # off-by-one in a checkable table entry
        tab[10**7] += 1
    if MODE == 'nc_tab_big':     # corrupt one large-x checkpoint
        tab[2*10**18] += 10**14
    sieve_pi2_checks(tab); log("own sieve to 1e8 matches table pi2 at 1e6,1e7,2e7,5e7,1e8")
    pack = MODE != 'nc_nopack'
    bx, bplain, nb = bx0_upper(tab, pack=pack)
    log(f"B(x0) upper: packed {bx:.13f}  plain {bplain:.13f}  bins {nb}")
    import os
    if os.environ.get('T_CACHED') and MODE not in ('main', 'nc_A8v1'):
        T, ncell, main = float(os.environ['T_CACHED']), 0, 0.0   # tail independent of this mutation
    else:
        T, ncell, main = tail_upper()
    log(f"T upper: {T:.13f} (cells {ncell}, main {main:.13f})")
    tot = bx + T
    if MODE == 'nc_overclaim': CLAIM = 2.2810293
    ok = tot < CLAIM
    log(f"TOTAL {tot:.12f}  claim {CLAIM}  -> {'CERTIFIED' if ok else 'REJECT'}")
    print(json.dumps({"mode": MODE, "Bx0": bx, "Bx0_plain": bplain, "T": T, "total": tot, "claim": CLAIM, "ok": bool(ok)}), flush=True)
    sys.exit(0 if ok else 1)
