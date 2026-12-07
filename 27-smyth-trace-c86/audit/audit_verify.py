#!/usr/bin/env python3
"""Independent auditor verifier for the C86 (Schur-Siegel-Smyth trace) lower-bound certificate.

Written from the mathematical definition only; shares no code with the solver's verify_win.py /
fs_engine.py / run_engine.py. Criterion (derived in AUDIT.md):
   F(x) = x + I(g)/s - 2 U_g(x) - sum_Q w_Q log|Q(x)| >= target  for all x >= 0
with g the piecewise-linear density defined by hat masses, s = int g, U_g(x) = int log|x-t| g(t) dt,
I(g) = int int log|x-y| g g.  Since g'' = sum_k c_k delta_{e_k}:  U_g(x) = sum_k c_k G(x-e_k),
G(t) = t^2(log|t|/2 - 3/4), and I(g) = sum_{k,l} c_k c_l H(e_k-e_l), H(t) = t^4(log|t| - 25/12)/24.

Arithmetic: numpy float128 (IEEE binary128 on this aarch64 host, eps ~1.9e-34), with an explicit
additive slack (SLACK) subtracted from every lower bound that dwarfs worst-case rounding.
Roots of every polynomial are computed independently with python-flint (acb, 300 bits).
"""
import sys, json, time, argparse
from fractions import Fraction as Fr
from math import gcd
import numpy as np
from multiprocessing import Pool

Q = np.longdouble
assert np.finfo(Q).eps < 1e-32, "need binary128 long double"
SLACK = Q("1e-16")          # rounding slack per panel lower bound (covers I/s error <1e-18 and F sums)
SOTA = Fr(90111233353, 50000000000)

def q(fr):  # exact-ish Fraction -> binary128 (rel err <= eps)
    return Q(fr.numerator) / Q(fr.denominator) if abs(fr.numerator) < 2**112 else Q(str(float(fr)))

def qfr(fr):
    # high-accuracy conversion for big numerators/denominators
    num, den = fr.numerator, fr.denominator
    sh = max(0, max(num.bit_length(), den.bit_length()) - 110)
    return Q(num >> sh) / Q(den >> sh) if sh else Q(num) / Q(den)

def parse(cert_path, json_path):
    t = open(cert_path).read().split()
    assert t[0] == "SSSH1"
    polys = []
    p = 5
    for _ in range(int(t[4])):
        w = Fr(t[p]); d = int(t[p + 1]); co = [int(x) for x in t[p + 2:p + 3 + d]]
        p += 3 + d + 2 * d       # skip the solver's root brackets entirely (we compute our own)
        polys.append((co, w, "base"))
    n = int(t[p]); decl = Fr(t[p + 1]); p += 2
    nodes = [Fr(x) for x in t[p:p + n]]; p += n
    masses = [Fr(x) for x in t[p:p + n - 2]]; p += n - 2
    assert p == len(t), "trailing tokens"
    spec = json.load(open(json_path))
    for a in spec["added"]:
        polys.append(([int(x) for x in a["coefficients"]], Fr(a["weight"]), "extra"))
    return polys, nodes, masses, decl, Fr(spec["target"])

def static_checks(polys, nodes, masses, decl, target, log):
    import flint
    ok = True
    def fail(msg):
        nonlocal ok; ok = False; log("STATIC FAIL: " + msg)
    if not all(w > 0 for _, w, _ in polys): fail("nonpositive weight")
    seen = set()
    for co, w, kind in polys:
        if co[0] <= 0 and kind == "base": fail("base lead")
        if gcd(*co) != 1: fail(f"non-primitive {co}")
        f = flint.fmpz_poly(list(reversed(co)))
        fac = f.factor()
        if not (len(fac[1]) == 1 and fac[1][0][1] == 1 and abs(fac[0]) == 1): fail(f"reducible {co}")
        if tuple(co) in seen: fail(f"repeated {co}")
        seen.add(tuple(co))
    if any(m < 0 for m in masses): fail("negative mass")
    if sum(masses) != decl: fail("declared mass sum mismatch")
    if not all(b > a for a, b in zip(nodes, nodes[1:])): fail("nodes not increasing")
    if not (nodes[0] >= 0 and nodes[-1] <= 8): fail("hat support outside [0,8]")
    if not target > SOTA: fail(f"target {target} does not beat SOTA {SOTA}")
    return ok

def roots_of(co):
    import flint
    flint.ctx.prec = 300
    f = flint.fmpz_poly(list(reversed(co)))
    rs = f.complex_roots()
    out = []
    for r, mult in rs:
        assert mult == 1
        x = flint.acb(r)
        im = Fr(0) if x.imag.contains(0) and _realroot(f, x) else _arb_to_fr(x.imag)
        out.append((qfr(_arb_to_fr(x.real)), qfr(im), float(x.real.rad()) + float(x.imag.rad())))
    return out

def _realroot(f, x):
    # a root ball touching the real axis is real iff the number of real roots (Sturm via flint) says so;
    # we confirm with a sign change of f on [re - rad - 1e-60, re + rad + 1e-60]
    lo = _arb_to_fr(x.real) - Fr(1, 10**60); hi = _arb_to_fr(x.real) + Fr(1, 10**60)
    ev = lambda v: sum(int(cf) * v**i for i, cf in enumerate(f.coeffs()))
    return ev(lo) * ev(hi) < 0

def _arb_to_fr(a):
    m, e = a.mid().man_exp()
    m, e = int(m), int(e)
    return Fr(m * 2**e) if e >= 0 else Fr(m, 2**(-e))

def build(polys, nodes, masses):
    """Return model: list of (re,im,w) roots; constant from leading coefs; knots e, coeffs a=-2c."""
    roots = []; const = Q(0); maxrad = 0.0
    for co, w, kind in polys:
        rs = roots_of(co)
        assert len(rs) == len(co) - 1
        for re, im, rad in rs:
            roots.append((re, im, q(w))); maxrad = max(maxrad, rad)
        const -= q(w) * Q(np.log(Q(abs(co[0])))) if abs(co[0]) != 1 else Q(0)
    n = len(nodes)
    H = [Fr(0)] + [2 * m / (b - a) for m, a, b in zip(masses, nodes, nodes[2:])] + [Fr(0)]
    S = [(H[i + 1] - H[i]) / (nodes[i + 1] - nodes[i]) for i in range(n - 1)]
    c = [S[0]] + [S[i] - S[i - 1] for i in range(1, n - 1)] + [-S[-1]]
    assert sum(c) == 0
    s = sum(masses)
    # sanity: total mass of the piecewise linear g equals s (trapezoid rule, exact)
    assert sum((H[i] + H[i + 1]) * (nodes[i + 1] - nodes[i]) / 2 for i in range(n - 1)) == s
    keep = [k for k in range(n) if c[k] != 0]
    e = np.array([q(nodes[k]) for k in keep], dtype=Q)
    cq = np.array([qfr(c[k]) for k in keep], dtype=Q)
    rr = np.array([r[0] for r in roots], dtype=Q); ri = np.array([r[1] for r in roots], dtype=Q)
    rw = np.array([r[2] for r in roots], dtype=Q)
    return dict(e=e, c=cq, rr=rr, ri=ri, rw=rw, const=const, s=s, H=H, maxrad=maxrad,
                beta=2 * s + sum(w * (len(co) - 1) for co, w, _ in polys))

def Hk(t):
    at = np.abs(t)
    out = np.zeros_like(t)
    nz = at > 0
    tt = at[nz]
    out[nz] = tt**4 * (np.log(tt) - Q(25) / 12) / 24
    return out

def _energy_rows(args):
    # strict upper triangle: knots sorted increasing, so d = e[l]-e[k] > 0 for l > k
    e, c, lo, hi = args
    tot = Q(0); absum = Q(0)
    for k in range(lo, hi):
        d = e[k + 1:] - e[k]
        d2 = d * d
        v = (c[k + 1:] * (d2 * d2 * (np.log(d) - Q(25) / 12))) * c[k]
        tot += np.sum(v); absum += np.sum(np.abs(v))
    return tot, absum

def energy(M, pool):
    # I(g) = sum_{k,l} c_k c_l H(e_k - e_l), H even with H(0)=0  ->  2 * sum_{k<l}; H(t)=t^4(log|t|-25/12)/24
    e, c = M["e"], M["c"]; n = len(e)
    assert np.all(np.diff(e) > 0)
    cuts = [0]
    # balance work: rows near the start have more pairs
    tot = n * (n - 1) // 2; acc = 0
    for k in range(n):
        acc += n - 1 - k
        if acc >= tot / 48 * len(cuts): cuts.append(k + 1)
    cuts.append(n); cuts = sorted(set(cuts))
    res = pool.map(_energy_rows, [(e, c, a, b) for a, b in zip(cuts, cuts[1:])])
    return 2 * sum(r[0] for r in res) / 24, 2 * sum(r[1] for r in res) / 24

def G(t):
    at = np.abs(t)
    out = np.zeros_like(t)
    nz = at > 0
    out[nz] = t[nz] ** 2 * (np.log(at[nz]) / 2 - Q(3) / 4)
    return out

def Fpoint(M, x):
    x = Q(x)
    d = x - M["e"]
    val = x + M["C"] - 2 * np.sum(M["c"] * G(d))
    val -= np.sum(M["rw"] * np.log(np.hypot(x - M["rr"], M["ri"])))
    return val + M["const"]

DEG = 40
_ks = np.arange(DEG + 1)
_KK = np.array([Q(1)] * 3 + [Q(k * (k - 1) * (k - 2)) for k in range(3, DEG + 1)], dtype=Q)
def _child_mats():
    from math import comb
    mats = {}
    for sg in (-1, 1):
        T = np.zeros((DEG + 1, DEG + 1), dtype=Q)
        for j in range(DEG + 1):
            for k in range(j, DEG + 1):
                T[j, k] = Q(comb(k, j)) * Q(sg) ** (k - j) / Q(2) ** k
        mats[sg] = T
    return mats
CHILD = _child_mats()

def _powers(u):
    P = np.empty((len(u), DEG + 1), dtype=Q)
    P[:, 0] = 1
    for k in range(1, DEG + 1):
        P[:, k] = P[:, k - 1] * u
    return P

def absorb(poly, m, h, e, a, z, w):
    """Add the degree-DEG Taylor expansion in y=(x-m)/h of sum a G(x-e) - sum w log|x-z| (all |m-site|>4h)
    to poly; return a rigorous bound on the omitted tails for |y|<=1."""
    err = Q(0)
    if len(e):
        d = m - e; ld = np.log(np.abs(d)); u = h / d
        P = _powers(u)
        poly[0] += np.sum(a * d * d * (ld / 2 - Q(3) / 4))
        poly[1] += np.sum(a * (d * ld - d)) * h
        poly[2] += np.sum(a * ld) * h * h / 2
        sgn = np.array([Q((-1) ** (k - 1)) for k in range(DEG + 1)], dtype=Q)
        poly[3:] += (sgn[3:] / _KK[3:]) * np.sum((a * d * d)[:, None] * P[:, 3:], axis=0)
        au = np.abs(u)
        err += np.sum(np.abs(a) * d * d * au ** (DEG + 1) / ((DEG + 1) * DEG * (DEG - 1) * (1 - au)))
    if len(z):
        d = m - z; u = h / d
        P = _powers(-u)
        poly[0] -= np.sum(w * np.log(np.abs(d)))
        poly[1:] += np.sum(w[:, None] * P[:, 1:], axis=0) / _ks[1:].astype(Q)
        au = np.abs(u)
        err += np.sum(w * au ** (DEG + 1) / ((DEG + 1) * (1 - au)))
    return err

def leaf_lower(poly, err, m, h, e, a, z, w):
    """Lower bound of F on [m-h,m+h], plus an estimate of F(m) with its error radius (for counterexamples)."""
    c0, c1, c2 = poly[0], poly[1], poly[2]
    const_debit = Q(0)
    if len(e):
        d = m - e; ad = np.abs(d)
        nz = ad > 0
        ld = np.zeros_like(d); ld[nz] = np.log(ad[nz])
        c0 = c0 + np.sum(np.where(nz, a * d * d * (ld / 2 - Q(3) / 4), Q(0)))
        c1 = c1 + np.sum(np.where(nz, a * (d * ld - d), Q(0))) * h
        if 5 * h >= 1:
            return None, None
        neg = a < 0
        c2 = c2 + np.sum(a[neg]) * np.log(5 * h) * h * h / 2          # >= 0 contribution
        c2 = c2 + np.sum(a[~neg]) * np.log(h) * h * h / 2             # <= 0 contribution
        const_debit += 2 * np.sum(a[~neg]) * h * h
    fm_est = c0
    if len(z):
        d = np.abs(m - z)
        const_debit += np.sum(w * np.log(d + h))                        # -w log|x-z| >= -w log(|d|+h)
        fm_est = fm_est - np.sum(w * np.log(d)) if np.all(d > 0) else Q("inf")
    if c2 > 0 and abs(c1) <= 2 * c2:
        qmin = -c1 * c1 / (4 * c2)
    else:
        qmin = min(-c1 + c2, c1 + c2)
    hi = np.sum(np.abs(poly[3:]))
    return c0 + qmin - hi - err - const_debit - SLACK, (fm_est, err)

def _cover(args):
    M, a0, b0, target, minh = args
    target = Q(target)
    E, A = M["e"], -2 * M["c"]
    Z, W = M["rr"], M["rw"]
    assert np.all(M["ri"] == 0), "nonreal roots: not supported by this cover"
    m0 = (a0 + b0) / 2; h0 = (b0 - a0) / 2
    poly = np.zeros(DEG + 1, dtype=Q)
    poly[0] = m0 + M["C"] + M["const"]; poly[1] = h0
    ne = np.abs(m0 - E) <= 4 * h0; nz = np.abs(m0 - Z) <= 4 * h0
    err = absorb(poly, m0, h0, E[~ne], A[~ne], Z[~nz], W[~nz])
    stack = [(m0, h0, poly, err, E[ne], A[ne], Z[nz], W[nz])]
    leaves = 0; minmargin = None; minpt = None; maxerr = Q(0)
    while stack:
        m, h, poly, err, e, a, z, w = stack.pop()
        lb, est = leaf_lower(poly, err, m, h, e, a, z, w)
        if lb is not None and lb > target:
            leaves += 1; maxerr = max(maxerr, err)
            mg = lb - target
            if minmargin is None or mg < minmargin:
                minmargin, minpt = mg, m
            continue
        if est is not None and est[0] + est[1] + SLACK < target:
            return ("FAIL_POINT", float(m), float(est[0] - target), leaves)
        if h < minh:
            return ("FAIL_UNRESOLVED", float(m), float(h), leaves)
        for sg in (-1, 1):
            mc, hc = m + sg * h / 2, h / 2
            pc = CHILD[sg] @ poly
            ke = np.abs(mc - e) <= 4 * hc; kz = np.abs(mc - z) <= 4 * hc
            ec = err + absorb(pc, mc, hc, e[~ke], a[~ke], z[~kz], w[~kz])
            stack.append((mc, hc, pc, ec, e[ke], a[ke], z[kz], w[kz]))
    return ("OK", leaves, minmargin, minpt, maxerr)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cert"); ap.add_argument("spec")
    ap.add_argument("--target", default=None)
    ap.add_argument("--window", default=None, help="a,b : cover only [a,b] (local control)")
    ap.add_argument("--points", default=None, help="comma list of x: point evaluations only")
    ap.add_argument("--pieces", type=int, default=32)
    args = ap.parse_args()
    t0 = time.time()
    log = lambda s: print(f"[{time.time()-t0:6.1f}s] {s}", flush=True)
    polys, nodes, masses, decl, target = parse(args.cert, args.spec)
    if args.target: target = Fr(args.target)
    log(f"target {target} = {float(target):.12f}; SOTA {float(SOTA):.12f}; diff {float(target-SOTA):.3e}")
    ok = static_checks(polys, nodes, masses, decl, target, log)
    if not ok:
        print("RESULT: REJECT (static)"); return 1
    log(f"static OK: {len(polys)} polys, {len(nodes)} nodes, s={float(sum(masses)):.12f}")
    M = build(polys, nodes, masses)
    log(f"roots computed: {len(M['rr'])} (max acb radius {M['maxrad']:.2e}); nonreal: {int(np.sum(M['ri']!=0))}; knots {len(M['e'])}")
    with Pool(4) as pool:
        I, Iabs = energy(M, pool)
        s = qfr(M["s"])
        M["C"] = I / s
        log(f"I(g) = {I:.25e}; I/s = {M['C']:.25e}; sum|terms| = {float(Iabs):.3e} (binary128 rounding bound ~ 1e3*eps*sum|terms| < 1e-18)")
        # tail x >= 8: |x - z| <= x for real roots z in [0,8]; general roots: |x-z| <= x (1 + |z|/8)
        beta = M["beta"]
        assert beta < 8, "beta >= 8"
        off = Q(0)
        for re, im, w in zip(M["rr"], M["ri"], M["rw"]):
            if not (im == 0 and Q(0) <= re <= Q(8)):
                off += w * np.log(1 + np.hypot(re, im) / 8)
        # U_g(x) <= s log x for x >= 8 >= supp (g >= 0, supp g subset [0,8])
        tail = Q(8) - qfr(beta) * np.log(Q(8)) + M["C"] + M["const"] - off - q(target)
        log(f"tail: beta={float(beta):.6f} < 8, F(x)-target >= {float(tail):.6f} for x>=8 (x - beta log x increasing)")
        if not tail > 0:
            print("RESULT: REJECT (tail)"); return 1
        if args.points:
            pts = [Q(p) for p in args.points.split(",")]
            bad = 0
            for p in pts:
                v = Fpoint(M, p) - q(target)
                log(f"F({p}) - target = {float(v):.6e}")
                bad += v < 0
            print("RESULT:", "REJECT (point below target)" if bad else "points OK (not a proof)"); return 1 if bad else 0
        a, b = (Q(0), Q(8)) if not args.window else tuple(Q(v) for v in args.window.split(","))
        P = args.pieces
        jobs = [(M, a + (b - a) * i / P, a + (b - a) * (i + 1) / P, target, Q(2) ** -60) for i in range(P)]
        tot = 0; mm = None; mp = None; failed = None
        for r in pool.imap_unordered(_cover, jobs):
            if r[0] != "OK":
                failed = r; pool.terminate(); break
            tot += r[1]
            if mm is None or r[2] < mm: mm, mp = r[2], r[3]
            log(f"piece done: {r[1]} panels, min margin {float(r[2]):.3e} at {float(r[3]):.9f}, max tail err {float(r[4]):.1e}")
    if failed:
        log(f"FAILED: {failed}")
        print("RESULT: REJECT"); return 1
    log(f"covered [{float(a)},{float(b)}] with {tot} panels; min certified margin {float(mm):.4e} near x={float(mp):.9f}")
    print("RESULT: PASS" if not args.window else "RESULT: WINDOW PASS"); return 0

if __name__ == "__main__":
    sys.exit(main())
