#!/usr/bin/env python3
"""Standalone verifier (shares no code with src/).  Arb (python-flint) at 320 bits + exact integers.
Checks:  B <= B(x0) + T  with  B(x0) bounded from pi2 tables and  T the shifted sieve tail."""
import sys, json, gzip, hashlib, math, time
import numpy as np
from fractions import Fraction as Q
from flint import arb, ctx
ctx.prec = 320
T0 = time.time()
ROOT = sys.argv[1] if len(sys.argv) > 1 else '.'
LIVE_PRINTED = Q('2.28105'); LIVE_CERT = Q('2.2810409776')   # 81a page, [Rex2026]
X0 = 4 * 10**18

class Reject(Exception): pass
def need(cond, msg):
    if not cond: raise Reject(msg)

# ---------- pi2 checkpoint tables ----------
def load_tables(root, mutate=None):
    sums = dict(l.split()[::-1] for l in open(f'{root}/data/SHA256SUMS'))
    tab = {}
    for n in range(16):
        fn = f'data/2d{n:02d}.txt.gz'; raw = open(f'{root}/{fn}', 'rb').read()
        need(hashlib.sha256(raw).hexdigest() == sums[fn], f'sha mismatch {fn}')
        for ln in gzip.decompress(raw).decode().splitlines():
            f = ln.split()
            if len(f) >= 2 and f[0][:1].isdigit() and 'd' in f[0]:
                a, b = f[0].split('d'); x = int(a) * 10**int(b); v = int(f[1])
                need(tab.get(x, v) == v, f'inconsistent table at {x}'); tab[x] = v
    if mutate: mutate(tab)
    return tab

def Bx_interval(tab, N1, lo1, hi1, X, pack=True, Mscale=1):
    """exact-rational lower bound and rigorous upper bound for B(X) given B(N1) in [lo1,hi1].
    Upper bound (pack=True): inside each bin (a,b] with d pairs, n(t)=#{a<p<=t} <= min(d, M(s)),
    M(s)=8Cs/(log s(log s+F(s)))+2s^(1/2) (PT Lemma 2 on the interval (a,a+s], a>z; s>=e^16),
    M(s)=s for s<e^16 (trivial).  Grid s_j=j*w/500; Abel summation, all terms nonnegative:
    sum f(p) <= m_1 f(a) + sum_{j<J} (m_{j+1}-m_j) f(a+s_j),  f(t)=1/t+1/(t+2),  m_J=d."""
    grid = [x for x in sorted(tab) if N1 <= x <= X]
    need(grid[0] == N1 and grid[-1] == X, 'grid endpoints')
    SC = 10**50; UP = 0; DN = 0; PK = 0.0; Mtab = {}
    C, A6, A7, A8, A9 = PT
    def Mup(s):
        if s < 8886111: return float(s)
        x = arb(s); u = x.log(); v = (A6 + A7/u - A8/((u/5).exp()*u) - A9/((u/2).exp()*u)).lower()
        F = arb(0) if v < 0 else v
        return math.nextafter(float((8*C*x/(u*(u+F)) + 2*x.sqrt()).upper()*Mscale), math.inf)
    for a, b in zip(grid, grid[1:]):
        d = tab[b] - tab[a]; need(d >= 0, f'non-monotone pi2 at {b}')
        need(d <= (b - a) // 6 + 2, f'impossible count in ({a},{b}]')   # twins p>3 have p=5 mod 6
        UP += -((-2 * d * SC) // a); DN += (2 * d * SC) // (b + 2)
        if not pack or d == 0: PK += 2*d/a*(1+1e-15); continue
        w = b - a
        if w not in Mtab:
            need(w % 500 == 0, 'grid width'); S = np.array([j*(w//500) for j in range(1, 501)], dtype=object)
            Mv = np.array([Mup(int(s)) for s in S])
            Mv = np.minimum.accumulate(Mv[::-1])[::-1]   # count(a,a+s_i] <= count(a,a+s_k] for k>=i
            need(np.all(np.diff(Mv) >= 0), 'M not monotone')
            Mtab[w] = (S, Mv)
        S, Mv = Mtab[w]
        J = int(np.searchsorted(Mv, d))          # first j (0-based) with M>=d
        if J >= len(Mv): PK += 2*d/a*(1+1e-15); continue
        m = np.minimum(Mv[:J+1], float(d)); m[J] = float(d)
        t = np.array([float(a + int(s)) for s in S[:J]])
        fa = 1.0/a + 1.0/(a+2)
        val = m[0]*fa + float(np.sum(np.diff(m) * (1.0/t + 1.0/(t+2))))
        PK += val*(1+1e-12)
    hi_plain = hi1 + Q(UP, SC)
    hi_pack = hi1 + Q(PK) + Q(1, 10**12)    # float slack (>> accumulated rounding of ~1e6 positive terms)
    return lo1 + Q(DN, SC), (min(hi_plain, hi_pack) if pack else hi_plain)

def exact_B_small(N):
    """exact sieve: pi2(N) and an enclosure of B(N)"""
    s = bytearray([1]) * (N + 3); s[0] = s[1] = 0
    for i in range(2, math.isqrt(N + 2) + 1):
        if s[i]: s[i*i::i] = bytearray(len(range(i*i, N + 3, i)))
    c = 0; tot = Q(0); fl = []
    for p in range(3, N + 1):
        if s[p] and s[p + 2]: c += 1; fl.append(1.0/p); fl.append(1.0/(p+2))
    v = math.fsum(fl); e = Q(len(fl)) * Q(2.0**-52) * Q(1, 3)
    return c, Q(v) - e, Q(v) + e

# ---------- sieve tail T (Arb) ----------
def tail_upper(C, A6, A7, A8, A9, h0=arb('0.0005'), ustart=16, uend=20000, second=True, dropTail=False):
    x0 = arb(X0); k = 8 * C
    def Fv(u): return A6 + A7/u - A8/((u/5).exp()*u) - A9/((u/2).exp()*u)
    def Flo(u): v = Fv(arb(u)).lower(); return arb(0) if v < 0 else v
    def Fhi(u): v = Fv(arb(u)).upper(); return arb(0) if v < 0 else v
    def mu(u):   # antiderivative in u of y^2/(x0+y)^2, y=e^u  (= log(x0+y)+x0/(x0+y))
        y = arb(u).exp(); return (x0 + y).log() + x0/(x0 + y)
    S = arb(0); u1 = arb(ustart); m1 = mu(u1); ue = arb(uend); ncell = 0
    while u1 < ue:
        h = h0 * (u1/50 if u1 > 50 else 1)
        u2 = u1 + h
        if not (u2 < ue): u2 = ue
        m2 = mu(u2); dm = m2 - m1
        need(dm.lower() >= 0, 'negative cell mass')
        Kl = k/(u1*(u1 + Flo(u1)))                       # K(u)<=K(u1) on cell (K nonincreasing)
        if second:                                       # minus |K'|_min*(mean offset >= (u2-u1)/2)
            D = k*(2*u1 + Flo(u1))/(u2*(u2 + Fhi(u2)))**2
            Kc = (Kl.upper() - (D.lower()*(u2 - u1)/2)).upper()
        else:
            Kc = Kl.upper()
        S += 2*arb(Kc)*dm; u1, m1 = u2, m2; ncell += 1
    Fe = Flo(ue)
    tail = arb(0) if dropTail else ((16*C/Fe)*(1 + Fe/ue).log() if Fe > 0 else 16*C/ue)
    e16 = arb(16).exp()
    small = 2*(e16*e16/2 + e16)/x0**2            # y<=e^16: count <= y+1
    sq = 4*(arb.pi()/(2*x0.sqrt()) + 1/x0)       # 2*int 2(sqrt(y)+1)/(x0+y)^2
    rnd = 2*(k/(16*(16 + Flo(16))))/x0           # U(ceil y)-K(log y)y <= K(16)
    T = S + tail + small + sq + rnd
    return T, ncell

def tail_lower(C, A6, A7, A8, A9, h0=arb('0.002')):
    """rigorous LOWER bound of 2*int_{e^16}^{e^20000} K(u) dmu (right-endpoint sum) -- sanity floor"""
    x0 = arb(X0); k = 8*C
    def F(u): v = (A6 + A7/u - A8/((u/5).exp()*u) - A9/((u/2).exp()*u)); return v
    def mu(u): y = arb(u).exp(); return (x0 + y).log() + x0/(x0 + y)
    S = arb(0); u1 = arb(16); m1 = mu(u1); ue = arb(20000)
    while u1 < ue:
        h = h0*(u1/50 if u1 > 50 else 1); u2 = u1 + h
        if not (u2 < ue): u2 = ue
        m2 = mu(u2); Fu = F(u2).upper(); Fu = arb(0) if Fu < 0 else Fu
        S += 2*(k/(u2*(u2 + Fu))).lower()*(m2 - m1).lower(); u1, m1 = u2, m2
    return S

_TC = {}
def run(cert, tab, consts, h0=arb('0.0005'), second=True, dropTail=False, route='route_A', claim_key='claim_upper_bound_routeA'):
    C, A6, A7, A8, A9 = consts
    need(tab[X0] == int(cert['pi2_x0']) == 3023463123235320, 'pi2(x0) mismatch')
    r = cert[route]; N1 = int(r['N1']); lo1, hi1 = (Q(s) for s in r['B_N1_interval'])
    blo, bhi = Bx_interval(tab, N1, lo1, hi1, X0)
    need(bhi <= Q(r['B_x0_upper']), f'B(x0) claimed {r["B_x0_upper"]} < recomputed upper {float(bhi):.13f}')
    key = (tuple(x.str(30) for x in consts), h0.str(20), second, dropTail)
    if key not in _TC: _TC[key] = tail_upper(*consts, h0=h0, second=second, dropTail=dropTail)
    T, nc = _TC[key]
    Tq = Q(T.upper().mid().str(40, radius=False)) + Q(1, 10**38)
    need(Tq <= Q(cert['T_upper']), f'T claimed {cert["T_upper"]} < recomputed upper {float(Tq):.13f}')
    total = Q(r['B_x0_upper']) + Q(cert['T_upper'])
    claim = Q(cert[claim_key])
    need(total < claim, f'bound {float(total):.12f} does not certify claim {cert[claim_key]}')
    need(claim < LIVE_CERT and claim < LIVE_PRINTED, f'claim {cert[claim_key]} does not beat live SOTA 2.2810409776/2.28105')
    return dict(B_x0=[float(blo), float(bhi)], T_upper=float(Tq), cells=nc, total=float(total), claim=cert[claim_key])

PT = (arb('1.320324'), arb('8.72606'), arb('-8.13199'), arb('14580.01753'), arb('27.63359'))
cert = json.load(open(f'{ROOT}/cert.json'))
need(tuple(cert['PT_constants'][k] for k in ('C','A6','A7','A8','A9')) == ('1.320324','8.72606','-8.13199','14580.01753','27.63359'), 'constants != PT2018 published')
tab = load_tables(ROOT)

print('== sanity / consistency checks')
c7, l7, h7 = exact_B_small(10**7)
need(c7 == tab[10**7] == 58980, 'own sieve pi2(1e7) != table'); print(f'  own sieve pi2(1e7)={c7} matches table; B(1e7) in [{float(l7):.15f},{float(h7):.15f}]')
lA, hA = Bx_interval(tab, 10**7, l7, h7, 10**12, pack=False)
need(lA <= Q('1.8065925') and Q('1.8065924') <= hA, 'Nicely B(1e12) inconsistent with tables')
print(f'  B(1e12) from own sieve+tables in [{float(lA):.10f},{float(hA):.10f}] contains Nicely [1.8065924,1.8065925]')
lB, hB = Bx_interval(tab, 10**12, Q('1.8065924'), Q('1.8065925'), 2*10**16, pack=False)
need(lB <= Q('1.83180806343237901198') <= hB, 'Nicely B(2e16) inconsistent')
print(f'  B(2e16) from B(1e12)+tables in [{float(lB):.10f},{float(hB):.10f}] contains Nicely 1.83180806343...')
TL = tail_lower(*PT)
print(f'  rigorous LOWER bound of the main sieve integral: {TL.lower().str(12, radius=False)}')

print('== main certificate')
resA = run(cert, tab, PT); print('  route A (PT dependencies):', json.dumps(resA))
resB = run(cert, tab, PT, route='route_B', claim_key='claim_upper_bound_routeB'); print('  route B (Nicely B(2e16)):', json.dumps(resB))
print(f'  main checks passed at {time.time()-T0:.1f}s')

print('== negative controls (each must be REJECTED)')
import copy
def nc(name, fn):
    try:
        fn(); print(f'  NC FAILED-TO-REJECT: {name}'); return False
    except Reject as e:
        print(f'  REJECTED [{name}]: {e}'); return True
ok = []
def c_over(): c = copy.deepcopy(cert); c['claim_upper_bound_routeA'] = '2.2810293'; run(c, tab, PT)
ok.append(nc('overclaim 2.2810293', c_over))
def c_bx0(): c = copy.deepcopy(cert); c['route_A']['B_x0_upper'] = '1.840503'; run(c, tab, PT)
ok.append(nc('B(x0) upper replaced by PT lower bound 1.840503', c_bx0))
def c_T(): c = copy.deepcopy(cert); c['T_upper'] = TL.lower().str(12, radius=False); run(c, tab, PT)
ok.append(nc('T_upper set to the rigorous LOWER bound (drops tail/rounding terms)', c_T))
def c_tab():
    def m(t): t[3*10**18] += 10**13
    run(cert, load_tables(ROOT, m), PT)
ok.append(nc('perturbed table count pi2(3e18)+1e13', c_tab))
def c_sha():
    import shutil, tempfile, os
    d = tempfile.mkdtemp(); os.makedirs(d + '/data'); [shutil.copy(f'{ROOT}/data/{f}', d + '/data/') for f in os.listdir(f'{ROOT}/data')]
    raw = bytearray(open(d + '/data/2d14.txt.gz', 'rb').read()); raw[-20] ^= 1; open(d + '/data/2d14.txt.gz', 'wb').write(bytes(raw))
    try: load_tables(d)
    finally: shutil.rmtree(d)
ok.append(nc('tampered table file 2d14.txt.gz (one bit flipped)', c_sha))
def c_tabx0():
    def m(t): t[X0] += 1
    run(cert, load_tables(ROOT, m), PT)
ok.append(nc('perturbed pi2(x0)+1', c_tabx0))
def c_first(): run(cert, tab, PT, h0=arb('0.05'), second=False)
ok.append(nc('coarse first-order quadrature (no slope credit) cannot certify T', c_first))
def c_conj(): run(cert, tab, (PT[0], arb('9.27436'), PT[2], PT[3], PT[4]))   # stronger A6 => smaller T; must be refused by constants pin
def c_conj2():
    c = copy.deepcopy(cert); c['PT_constants']['A6'] = '9.27436'
    need(tuple(c['PT_constants'][k] for k in ('C','A6','A7','A8','A9')) == ('1.320324','8.72606','-8.13199','14580.01753','27.63359'), 'constants != PT2018 published (conjectural rho=1 A6)')
ok.append(nc('conjectural A6=9.27436 (Selberg rho=1) substituted', c_conj2))
def c_rex():
    c = copy.deepcopy(cert); c['route_A']['B_x0_upper'] = '1.840518'; c['T_upper'] = '0.4405229776'; c['claim_upper_bound_routeA'] = '2.2810409776'; run(c, tab, PT)
ok.append(nc('sub-SOTA baseline: Rex2026 numbers, claim = live certified value', c_rex))
def c_routeB_wrong(): c = copy.deepcopy(cert); c['route_B']['B_N1_interval'] = ['1.8318', '1.8318']; c['route_B']['B_x0_upper'] = '1.8405'; run(c, tab, PT, route='route_B', claim_key='claim_upper_bound_routeB')
ok.append(nc('route B with understated B(2e16)/B(x0)', c_routeB_wrong))
def c_justbelow(): c = copy.deepcopy(cert); c['route_A']['B_x0_upper'] = '1.8405171030'; run(c, tab, PT)
ok.append(nc('B(x0) upper 1.8405171030, just below the recomputed packed bound', c_justbelow))
def c_nopack():
    blo, bhi = Bx_interval(tab, 10**12, Q('1.8065924'), Q('1.8065925'), X0, pack=False)
    need(bhi + Q(cert['T_upper']) < Q(cert['claim_upper_bound_routeA']), f'without in-bin sieve packing B(x0)<={float(bhi):.12f}, total {float(bhi+Q(cert["T_upper"])):.10f} does not certify claim')
ok.append(nc('drop the in-bin shifted-sieve packing (round-1 plain bins)', c_nopack))
print(f'== {sum(ok)}/{len(ok)} negative controls rejected; total {time.time()-T0:.1f}s')
need(all(ok), 'some negative control was not rejected')
print(f'VERIFIED: B < {resA["claim"]} (route A, PT2018 data dependencies); B < {resB["claim"]} (route B, + Nicely B(2e16)).')
