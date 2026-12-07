#!/usr/bin/env python3
"""Independent auditor verifier for C86 >= T certificates (SSSH1 + json extras).
Own implementation: exact Fraction static checks, mpmath roots with exact sign brackets,
binary128 energy, own hierarchical Taylor cover of [0,8] with rigorous remainders + rounding slack,
analytic tail for x>=8.  Criterion: F(x)=x+I(g)/s-2U_g(x)-sum w log|Q(x)| >= T on (0,inf)."""
import sys, json, time
from fractions import Fraction as Fr
import numpy as np, mpmath
from multiprocessing import Pool

Ld = np.longdouble
assert np.finfo(Ld).nmant == 112, "need binary128"
SOTA = Fr(90111233353, 50000000000)
P = 30          # Taylor order
KFAR = 6.0      # far if |d| > KFAR*h
HMIN = Ld(2.0) ** -44
NEARLIM = 80
SLACK_REL = Ld(1e-30)


def q128(x):
    x = Fr(x); r = Ld(0)
    for _ in range(4):
        f = float(x); r += Ld(f); x -= Fr(f)
        if x == 0: break
    return r


def fail(msg):
    print("RESULT: REJECT --", msg, flush=True); sys.exit(1)


def parse(cp, jp):
    tok = open(cp).read().split(); i = [0]
    def nx():
        i[0] += 1; return tok[i[0] - 1]
    if nx() != "SSSH1": fail("format")
    Fr(nx()); Fr(nx()); Fr(nx())
    base = []
    for _ in range(int(nx())):
        w = Fr(nx()); d = int(nx()); co = [int(nx()) for _ in range(d + 1)]
        for _ in range(2 * d): nx()      # solver's root brackets: ignored, recomputed below
        base.append((co, w))
    n = int(nx()); declared = Fr(nx())
    nodes = [Fr(nx()) for _ in range(n)]; masses = [Fr(nx()) for _ in range(n - 2)]
    if i[0] != len(tok): fail("trailing tokens")
    spec = json.load(open(jp))
    T = Fr(spec["target"])
    extras = [(list(q["coefficients"]), Fr(q["weight"])) for q in spec["added"]]
    return base, extras, nodes, masses, declared, T


def real_roots(co):
    """all roots, verified real & simple by exact rational sign changes on disjoint brackets"""
    mpmath.mp.dps = 80
    rs = mpmath.polyroots(co, maxsteps=500, extraprec=800)
    out = []
    ev = lambda q: sum(c * q ** (len(co) - 1 - k) for k, c in enumerate(co))
    for r in rs:
        if abs(mpmath.im(r)) > mpmath.mpf(10) ** -40: return None
        x = Fr(str(mpmath.nstr(mpmath.re(r), 70)))
        lo, hi = x - Fr(1, 10 ** 45), x + Fr(1, 10 ** 45)
        if not (ev(lo) * ev(hi) < 0): return None
        out.append((lo, hi, x))
    out.sort()
    for a, b in zip(out, out[1:]):
        if not a[1] < b[0]: return None
    if len(out) != len(co) - 1: return None
    return out


def G(t):  # G'' = log|t|
    t = np.asarray(t, dtype=Ld); r = np.zeros_like(t); nz = t != 0
    tt = t[nz]; r[nz] = tt * tt * (np.log(np.abs(tt)) / 2 - Ld(0.75)); return r


def G1(t):
    t = np.asarray(t, dtype=Ld); r = np.zeros_like(t); nz = t != 0
    tt = t[nz]; r[nz] = tt * np.log(np.abs(tt)) - tt; return r


def mats():
    from math import comb
    M = {}
    for s in (-1, 1):
        A = np.zeros((P + 1, P + 1), dtype=Ld)
        for j in range(P + 1):
            for i in range(j + 1):
                A[i, j] = Ld(comb(j, i)) * Ld(s) ** (j - i) / Ld(2) ** j
        M[s] = A
    return M


KK = np.arange(P + 1, dtype=Ld)
KK3 = np.array([0, 0, 0] + [k * (k - 1) * (k - 2) for k in range(3, P + 1)], dtype=Ld)
SGN = np.array([(-1) ** (k - 1) for k in range(P + 1)], dtype=Ld)
G_ = {}


def init_worker(state):
    G_.update(state); G_["M"] = mats()


def run_subtree(task):
    zL, wL, eK, cK, T = G_["zL"], G_["wL"], G_["eK"], G_["cK"], G_["T"]
    M = G_["M"]
    stack = [task]; leaves = 0; minmarg = None; minx = None; minpt = None
    while stack:
        m, h, a, E, A, aL, aK, lvl = stack.pop()
        a = a.copy()
        # ---- expand newly-far sources
        dL = m - zL[aL]; far = np.abs(dL) > KFAR * h
        if far.any():
            d = dL[far]; w = wL[aL][far]; u = h / d
            U = np.cumprod(np.concatenate([np.ones((len(u), 1), Ld), np.repeat((-u)[:, None], P, 1)], 1), 1)
            contrib = np.zeros((len(u), P + 1), Ld)
            contrib[:, 0] = -w * np.log(np.abs(d))
            contrib[:, 1:] = w[:, None] * U[:, 1:] / KK[1:]
            a += contrib.sum(0); A += np.abs(contrib).sum()
            au = np.abs(u); E += np.sum(np.abs(w) * au ** (P + 1) / ((P + 1) * (1 - au)))
            aL = aL[~far]
        dK = m - eK[aK]; far = np.abs(dK) > KFAR * h
        if far.any():
            d = dK[far]; c = cK[aK][far]; u = h / d
            U = np.cumprod(np.concatenate([np.ones((len(u), 1), Ld), np.repeat(u[:, None], P, 1)], 1), 1)
            contrib = np.zeros((len(u), P + 1), Ld)
            contrib[:, 0] = G(d); contrib[:, 1] = G1(d) * h; contrib[:, 2] = np.log(np.abs(d)) * h * h / 2
            contrib[:, 3:] = (SGN[3:] * (d * d)[:, None]) * U[:, 3:] / KK3[3:]
            contrib *= (-2 * c)[:, None]
            a += contrib.sum(0); A += np.abs(contrib).sum()
            au = np.abs(u)
            E += np.sum(2 * np.abs(c) * d * d * au ** (P + 1) / ((P + 1) * P * (P - 1) * (1 - au)))
            aK = aK[~far]
        # ---- leaf test
        if len(aL) + len(aK) < NEARLIM and h <= 1:
            b = a.copy(); low = Ld(0); err = E; An = A
            if len(aL):
                d = m - zL[aL]; w = wL[aL]
                t = -w * np.log(np.abs(d) + h + Ld(1e-30)); low += t.sum(); An += np.abs(t).sum()
            if len(aK):
                d = m - eK[aK]; c = cK[aK]; ad = np.abs(d)
                g0 = -2 * c * G(d); g1 = -2 * c * G1(d) * h
                b[0] += g0.sum(); b[1] += g1.sum(); An += np.abs(g0).sum() + np.abs(g1).sum()
                big = ad > h
                if big.any():
                    g2 = -2 * c[big] * np.log(ad[big]) * h * h / 2
                    b[2] += g2.sum(); An += np.abs(g2).sum()
                    err += np.sum(2 * np.abs(c[big]) * h ** 3 / (6 * (ad[big] - h)))
                sm = ~big
                if sm.any():
                    cs = c[sm]; Rhi = h * h / 2 * np.maximum(Ld(0), np.log(ad[sm] + h))
                    Rlo = h * h * min(Ld(0), np.log(h / 2) - 1)
                    t = np.where(cs > 0, -2 * cs * Rhi, -2 * cs * Rlo); low += t.sum(); An += np.abs(t).sum()
            b0, b1, b2 = b[0], b[1], b[2]
            cand = [b0 - abs(b1) + b2] if True else []
            cand = [b0 + b1 + b2, b0 - b1 + b2]
            if b2 > 0 and abs(b1) <= 2 * b2: cand.append(b0 - b1 * b1 / (4 * b2))
            qmin = min(cand) - np.sum(np.abs(b[3:]))
            slack = SLACK_REL * (An + np.sum(np.abs(b)) + 10)
            marg = qmin + low - err - slack - T
            if marg > 0:
                leaves += 1
                if minmarg is None or marg < minmarg: minmarg, minx = marg, m
                continue
            if h < HMIN:
                return dict(ok=False, x=float(m), h=float(h), marg=float(marg), pointlow=float(b0 + low - T))
        if h < HMIN:
            return dict(ok=False, x=float(m), h=float(h), marg=None, pointlow=None)
        for s in (-1, 1):
            stack.append((m + s * h / 2, h / 2, M[s] @ a, E, A, aL, aK, lvl + 1))
    return dict(ok=True, leaves=leaves, minmarg=float(minmarg) if minmarg is not None else None, minx=float(minx) if minx is not None else None)


def main(cp, jp, nworkers=4, lo=None, hi=None):
    t0 = time.time()
    base, extras, nodes, masses, declared, T = parse(cp, jp)
    # ---- static exact checks
    for co, w in base:
        if not (all(type(x) is int for x in co) and co[0] == 1 and w > 0): fail("base poly not monic integer / weight<=0: %s" % co)
    for co, w in extras:
        if not (all(type(x) is int for x in co) and len(co) >= 2 and co[0] != 0 and w > 0): fail("extra poly invalid / weight<=0: %s" % co)
    if not all(b > a for a, b in zip(nodes, nodes[1:])) or nodes[0] < 0 or nodes[-1] > 8: fail("nodes")
    if min(masses) < 0: fail("negative mass")
    s = sum(masses)
    if s != declared: fail("declared mass sum mismatch")
    if not T > SOTA: fail("target %s does not beat SOTA" % T)
    n = len(nodes)
    H = [Fr(0)] + [2 * masses[j - 1] / (nodes[j + 1] - nodes[j - 1]) for j in range(1, n - 1)] + [Fr(0)]
    sl = [Fr(0)] + [(H[j + 1] - H[j]) / (nodes[j + 1] - nodes[j]) for j in range(n - 1)] + [Fr(0)]
    jumps = [(nodes[j], sl[j + 1] - sl[j]) for j in range(n) if sl[j + 1] != sl[j]]
    S0 = sum(c for e, c in jumps); S1 = sum(c * e for e, c in jumps); S2 = sum(c * e * e for e, c in jumps)
    if not (S0 == 0 and S1 == 0 and S2 == 2 * s): fail("moment identities")
    print(f"static OK: {len(base)} base, {len(extras)} extras, {n} nodes, s={float(s):.15f}, T={T}={float(T):.12f}, T-SOTA={float(T-SOTA):.4e}", flush=True)
    # ---- roots
    zl, wl = [], []; const = Fr(0); beta = 2 * s
    for co, w in base + extras:
        rr = real_roots(co)
        if rr is None: fail("roots not all real/simple: %s" % co)
        rr = [(Fr(0), Fr(0), Fr(0)) if (r[0] < 0 <= r[1] and co[-1] == 0) else r for r in rr]
        if not all(r[0] >= 0 and r[1] < 8 for r in rr): fail("root outside [0,8): %s" % co)
        for lo_, hi_, x in rr: zl.append(x); wl.append(w)
        beta += w * (len(co) - 1)
    for co, w in extras:
        const += w * Fr(0)  # placeholder; log|lead| added in float below
    print(f"roots OK: {len(zl)} roots all real, simple, in [0,8)", flush=True)
    # ---- energy in binary128
    eK = np.array([q128(e) for e, c in jumps], dtype=Ld); cK = np.array([q128(c) for e, c in jumps], dtype=Ld)
    import hashlib, os, pickle
    key = hashlib.sha256(repr(jumps).encode()).hexdigest()[:16]; cf = f"energy_cache_{key}.pkl"
    if os.path.exists(cf):
        I, Sabs = pickle.load(open(cf, "rb")); I = Ld(I); Sabs = Ld(Sabs); rng = []
        print("energy: loaded cache for identical knot data", key, flush=True)
    else:
        I = Ld(0); Sabs = Ld(0); rng = range(1, len(eK))
    for i in rng:
        d = eK[i] - eK[:i]
        Hd = d ** 4 * (np.log(d) - Ld(25) / 12) / 24
        t = cK[:i] * Hd
        I += cK[i] * t.sum(); Sabs += abs(cK[i]) * np.abs(t).sum()
    if rng:
        I *= 2; Sabs *= 2; pickle.dump((I, Sabs), open(cf, "wb"))
    C = I / q128(s); Cerr = Ld(1e-30) * Sabs / q128(s) + abs(C) * Ld(1e-32)
    print(f"I(g)/s = {C!r}  (rounding err <= {float(Cerr):.2e}, sum|terms|={float(Sabs):.3e}); {len(jumps)} knots", flush=True)
    lead = Ld(0)
    for co, w in extras: lead += q128(w) * np.log(Ld(abs(co[0])))
    # ---- tail x >= 8
    if not beta < 8: fail("beta>=8")
    tail = 8 - q128(beta) * np.log(Ld(8)) + C - Cerr - lead - q128(T)
    if not tail > 0: fail("tail")
    print(f"tail x>=8: beta={float(beta):.6f}, margin {float(tail):.6f}", flush=True)
    # ---- cover
    state = dict(zL=np.array([q128(z) for z in zl], Ld), wL=np.array([q128(w) for w in wl], Ld), eK=eK, cK=cK, T=q128(T))
    init_worker(state)
    a0 = np.zeros(P + 1, Ld); a0[0] = 4 + C - lead; a0[1] = 4
    root = (Ld(4), Ld(4), a0, Cerr, abs(C) + abs(lead) + 8, np.arange(len(zl)), np.arange(len(eK)), 0)
    # descend 6 levels -> 64 tasks (no leaf tests needed at h>=1/16 but harmless)
    tasks = [root]
    for _ in range(6):
        nt = []
        for (m, h, a, E, A, aL, aK, lvl) in tasks:
            for sgn in (-1, 1): nt.append((m + sgn * h / 2, h / 2, G_["M"][sgn] @ a, E, A, aL, aK, lvl + 1))
        tasks = nt
    if lo is not None:
        tasks = [t for t in tasks if t[0] + t[1] > lo and t[0] - t[1] < hi]
    # Order: middle-first not needed; imap_unordered with early abort
    leaves = 0; mm = None; mx = None
    with Pool(nworkers, initializer=init_worker, initargs=(state,)) as pool:
        for r in pool.imap_unordered(run_subtree, tasks):
            if not r["ok"]:
                pool.terminate()
                fail(f"cover could not certify panel at x~{r['x']:.12f} (h={r['h']:.2e}); bound-T={r['marg']}, quadratic-model point value F(x)-T ~ {r['pointlow']}")
            leaves += r["leaves"]
            if r["minmarg"] is not None and (mm is None or r["minmarg"] < mm): mm, mx = r["minmarg"], r["minx"]
    scope = "[0,8]" if lo is None else f"subrange [{lo},{hi}] ONLY"
    print(f"COVER PASS on {scope}: {leaves} leaves, min certified margin {mm:.4e} at x~{mx:.9f}; {time.time()-t0:.1f}s", flush=True)
    if lo is None:
        print(f"RESULT: PASS  F >= {T} on (0,inf)", flush=True)


if __name__ == "__main__":
    a = sys.argv
    lo = float(a[3]) if len(a) > 4 else None; hi = float(a[4]) if len(a) > 4 else None
    import os; main(a[1], a[2], int(os.environ.get("NW", "4")), lo, hi)
