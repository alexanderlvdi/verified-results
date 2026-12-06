#!/usr/bin/env python3
"""From-scratch checker for a 98a (no-three-in-line) step-density certificate.

Written for round 2. It shares no code with the solver (../nt3l/) or with the D2026 supplement.

EXACT part (fractions.Fraction only). This is what decides PASS/FAIL:
  E1  shape, nonnegative integer numerators, transpose symmetry
  E2  mass c0 = sum v / (M^2 den)                       must equal --claim-mass and exceed --sota
  E3  max primitive line load mu = max_l int_{l cap Q} rho d(dominant coord)/height  < 2
      For a fixed primitive direction (a,b), 0 <= b <= a, the load is piecewise affine in the line offset.
      Its breakpoints are the offsets of lines through grid vertices, so the max is at a vertex offset.
      Every vertex offset is enumerated for heights a <= H. For heights > H, mu <= max rho / height.
      Lines are taken in the x-dominant chart (both slope signs); the y-dominant chart follows by symmetry.
      Axis lines are row and column sums.
NUMERICAL part (floating point, NOT a proof; it is a consistency check against the exact D2026 cover):
  N1  K(p) = 3/pi^2 int_{-1}^{1} (A_x(m;p)^2 + A_y(m;p)^2) dm on a pivot grid, by the midpoint rule in m.
      A_x(m;p) is the rho-mass on the line y = y0 + m (x - x0) restricted to points with clock
      t = -(1-x)^2-(1-y)^2 strictly less than t(p), measured in dx.
Usage: verify_win.py cert.json --claim-mass P/Q|any --sota P/Q [--pivots n] [--slopes n]
"""
import sys, json, hashlib, argparse
from fractions import Fraction
from math import gcd

def die(msg):
    print("FAIL:", msg, flush=True)
    sys.exit(1)

def chord_load(R, M, a, b, s, c):
    """Exact x-integral of rho along the line a*Y = s*b*X + c, divided by a.
    Coordinates are scaled to [0,M]^2, with a >= 1, 0 <= b <= a, s = +-1."""
    tot = Fraction(0)
    for i in range(M):                         # column [i, i+1]
        y0 = Fraction(s * b * i + c, a); y1 = Fraction(s * b * (i + 1) + c, a)
        lo, hi = min(y0, y1), max(y0, y1)
        if hi <= 0 or lo >= M:
            if not (lo == hi and 0 <= lo <= M):
                continue
        if b == 0:                             # horizontal: handled by axis sums
            continue
        for j in range(max(0, int(lo) - 1), min(M, int(hi) + 1)):
            # x-range inside column i where Y in [j, j+1]
            xa = Fraction(a * j - c, s * b); xb = Fraction(a * (j + 1) - c, s * b)
            u = max(Fraction(i), min(xa, xb)); w = min(Fraction(i + 1), max(xa, xb))
            if w > u:
                tot += (w - u) * R[i][j]
    return tot / (M * a)

def exact_part(cert, claim, sota):
    M, den, v = cert.get("M"), cert.get("denominator"), cert.get("numerators")
    if not (type(M) is int and M > 0 and type(den) is int and den > 0 and isinstance(v, list)
            and len(v) == M and all(isinstance(r, list) and len(r) == M for r in v)):
        die("E1 malformed table")
    if not all(type(x) is int and x >= 0 for r in v for x in r):
        die("E1 numerators must be nonnegative integers")
    bad = [(i, j) for i in range(M) for j in range(i) if v[i][j] != v[j][i]]
    if bad:
        die(f"E1 not transpose-symmetric at {bad[:5]}")
    print(f"E1 ok: M={M}, den={den}, nonnegative integer symmetric table")
    mass = Fraction(sum(sum(r) for r in v), M * M * den)
    print(f"E2 mass = {mass} = {float(mass):.12f}")
    if claim is not None and mass != claim:
        die(f"E2 mass {mass} != claimed {claim}")
    if not mass > sota:
        die(f"E2 mass {mass} does not beat SOTA {sota}")
    print(f"E2 ok: mass - SOTA = {mass - sota} = {float(mass - sota):.3e} > 0")
    R = [[Fraction(x, den) for x in r] for r in v]
    rmax = Fraction(max(max(r) for r in v), den)
    axis = max(Fraction(sum(v[i][j] for i in range(M)), M * den) for j in range(M))
    axis = max(axis, max(Fraction(sum(v[i]), M * den) for i in range(M)))
    best = {1: axis}
    H = 1
    while rmax / (H + 1) >= Fraction(19, 10):
        H += 1
    H = max(H, 4)
    for a in range(1, H + 1):
        for b in range(1, a + 1):
            if gcd(a, b) != 1:
                continue
            for s in (1, -1):
                offs = {a * J - s * b * I for I in range(M + 1) for J in range(M + 1)}
                for c in offs:
                    mu = chord_load(R, M, a, b, s, c)
                    if mu > best.get(a, 0):
                        best[a] = mu
    tail = rmax / (H + 1)
    mu = max(max(best.values()), tail)
    for h in sorted(best):
        print(f"E3 height {h}: max load {best[h]} = {float(best[h]):.9f}")
    print(f"E3 heights > {H}: load <= max rho/{H + 1} = {tail} = {float(tail):.9f}")
    if not mu < 2:
        die(f"E3 primitive load {mu} >= 2")
    print(f"E3 ok: max primitive load = {mu} = {float(mu):.9f} < 2 (xi = {float(2 - mu):.6g})")
    return M, den, v, mass, mu

def numeric_kernel(M, den, v, npiv, nsl):
    import numpy as np
    rho = np.array(v, dtype=float) / den                    # rho[i][j], i = x index
    ms = -1 + (np.arange(nsl) + 0.5) * 2.0 / nsl
    edges = np.arange(M + 1) / M

    def A_chart(r, x0, y0):
        # mass in dx along y = y0 + m (x - x0) where the clock is earlier than at p
        tp = -(1 - x0) ** 2 - (1 - y0) ** 2
        out = np.zeros(nsl)
        for k, m in enumerate(ms):
            # breakpoints: column edges, row-edge crossings, and the two clock roots x0 and x*
            xs = [0.0, 1.0] + list(edges)
            if m != 0:
                xs += list(x0 + (edges - y0) / m)
            xstar = 1 + ((1 - m * m) * (1 - x0) + 2 * m * (1 - y0)) / (1 + m * m)
            xs += [x0, xstar]
            xs = np.unique(np.clip(np.array(xs), 0, 1))
            mid = 0.5 * (xs[1:] + xs[:-1]); w = np.diff(xs)
            y = y0 + m * (mid - x0)
            ok = (y >= 0) & (y <= 1) & (-(1 - mid) ** 2 - (1 - y) ** 2 < tp)
            ii = np.minimum((mid * M).astype(int), M - 1); jj = np.minimum((np.clip(y, 0, 1) * M).astype(int), M - 1)
            out[k] = np.sum(np.where(ok, r[ii, jj] * w, 0.0))
        return out

    best = (0.0, None)
    for a in range(npiv + 1):
        for b in range(a + 1):                    # pivots (x0, y0) with y0 <= x0 (K is transpose symmetric)
            x0, y0 = a / npiv, b / npiv
            ax = A_chart(rho, x0, y0); ay = A_chart(rho.T, y0, x0)
            K = 3 / np.pi ** 2 * np.sum(ax ** 2 + ay ** 2) * (2.0 / nsl)
            if K > best[0]:
                best = (K, (x0, y0))
    return best

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cert"); ap.add_argument("--claim-mass", required=True); ap.add_argument("--sota", required=True)
    ap.add_argument("--pivots", type=int, default=0); ap.add_argument("--slopes", type=int, default=2048)
    g = ap.parse_args()
    raw = open(g.cert, "rb").read()
    print(f"certificate {g.cert} sha256 {hashlib.sha256(raw).hexdigest()}")
    M, den, v, mass, mu = exact_part(json.loads(raw), None if g.claim_mass == "any" else Fraction(g.claim_mass),
                                 Fraction(g.sota))
    print(f"EXACT PASS: c0 = {mass} = {float(mass):.12f} > SOTA {g.sota}; max primitive load {float(mu):.9f} < 2")
    if g.pivots:
        K, p = numeric_kernel(M, den, v, g.pivots, g.slopes)
        print(f"N1 (numerical, not a proof): max K over {g.pivots}-grid pivots, {g.slopes} slopes = {K:.9f} at {p}")
        if not K < 1:
            die("N1 numerical kernel >= 1")

if __name__ == "__main__":
    main()
