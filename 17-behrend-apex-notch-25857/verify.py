#!/usr/bin/env python3
"""Standalone pure-stdlib exact rational verifier for behrend_push_2588 (`C <= 2.5857265253`).

Checks in exact integer / Fraction arithmetic (Python 3.8+ stdlib only, no mpmath, no floats
on the certified decision path):
  1. Format and side conditions:
     - n positive multiple of 3; B length-n list of positive ints; F1 positive int;
     - lambda rational in (0, 1); 3 affine cuts (c, s) with s > 0, U(0) >= 0, U(1/4) <= 1/2;
     - if notch == "apex", cut_2 satisfies (N0): 0 <= beta' <= 1/4 (plus U(1/4) <= 1/2, kappa > 0).
  2. (M) Main-tower cellwise inequality: step(B, F1; cut_0) >= lambda * B on every cell j.
  3. (S) Side-tower free-set inequality:
       int_0^{3/4} step(step(B, F1; cut_1), lambda * F1; cut_2) + V_N >= lambda^3 * F1,
     with exact rational cellwise notch lower bound V_N (including max(0, ...) clamping).
  4. (C) Rigorous upper bound on C(lambda) = 2 * sqrt(2 * log2(1 / lambda)) < target
     via exact rational atanh series with geometric remainder bound.
"""

from fractions import Fraction as Fr
import json
from math import isqrt, lcm
import sys
import time

sys.dont_write_bytecode = True


def step(b, f, cut, n):
    """Return (out, K) where out[j] / K is an exact lower bound on slice measure on cell j."""
    c, s = cut
    D = 4 * n * 4 * lcm(c.denominator, s.denominator)
    q = n // 3
    P = [0] * (n + 1)
    for i, v in enumerate(b):
        P[i + 1] = P[i] + v
    D4 = D // 4
    cD = int(c * D)
    sD = s * D
    st = int(sD * 3 / (4 * n))
    assert sD.denominator == 1 and st * 4 * n == sD * 3

    def I4(X):
        k = (4 * n * X) // (3 * D)
        if k >= n:
            return 3 * D * P[n]
        return 3 * D * P[k] + (4 * n * X - 3 * k * D) * b[k]

    def R4(X):
        return I4(X) if X <= D4 else I4(D4) + f * 4 * n * (X - D4)

    sq = int(sD / 4)
    out = [0] * n
    tot = I4(3 * D4)
    for j in range(q):
        XU = cD + sq + st * j
        Xp = max(0, XU + st - D4)
        assert 0 <= XU <= 2 * D4
        out[j] = max(0, 2 * (R4(XU) - R4(Xp)))
    for j in range(q, n):
        out[j] = tot - I4(max(0, cD - sq + st * (j + 1)))
    return out, 4 * n * D


def sqrt_up(x, Z=1 << 48):
    """Return rational > sqrt(x) for x >= 0."""
    assert x >= 0
    return Fr(isqrt(x.numerator * x.denominator * Z * Z) + 1, x.denominator * Z)


def notch_measures(n, cut):
    """Return (m, E) where m[j]/E <= mu({om in [0,1/8): phi(om)<=t0, g_a(om)>=t1})."""
    c, kap = cut
    b0 = c + kap / 4
    ta = max(Fr(0), b0 + kap / 8 - Fr(1, 4))
    q = n // 3
    h = Fr(3, 4 * n)
    E = 1 << 80
    m = [0] * q
    for j in range(q):
        t0 = j * h
        t1 = t0 + h
        lim = min((t0 + Fr(1, 4) - b0) / kap, Fr(1, 8))
        if lim <= 0:
            continue
        a2 = 8 * kap
        a1 = 8 * b0 + kap - 16 * ta + 8 * t1
        a0 = b0 - t1
        disc = a1 * a1 - 4 * a2 * a0
        if disc <= 0:
            v = lim
        else:
            su = sqrt_up(disc)
            lo = (a1 - su) / (2 * a2)
            hi = (a1 + su) / (2 * a2)
            v = max(Fr(0), min(lo, lim)) + max(Fr(0), lim - max(hi, Fr(0)))
        m[j] = (v.numerator * E) // v.denominator
    return m, E


def _atanh_bounds(z, terms=40):
    """Exact rational lower and upper bounds on atanh(z) for 0 <= z < 1."""
    z2 = z * z
    p = z
    lo = Fr(0)
    for k in range(terms):
        lo += p / (2 * k + 1)
        p *= z2
    rem = p / ((2 * terms + 1) * (1 - z2))
    return lo, lo + rem


def _ln_bounds(x):
    """Exact rational bounds on ln(x) for x > 1 via ln(x) = 2 * atanh((x-1)/(x+1))."""
    lo, hi = _atanh_bounds((x - 1) / (x + 1))
    return 2 * lo, 2 * hi


def c_bounds(lam, prec_exp=14):
    """Return (c_lo, c_up, c2_hi) as Fractions enclosing C(lam) = 2*sqrt(2*log2(1/lam))."""
    ln2_lo, ln2_hi = _ln_bounds(Fr(2, 1))
    l_lo, l_hi = _ln_bounds(1 / lam)
    c2_hi = 8 * l_hi / ln2_lo
    c2_lo = 8 * l_lo / ln2_hi
    S = 10**prec_exp
    c2_hi_S = c2_hi * S * S
    c2_lo_S = c2_lo * S * S
    c_up = Fr(isqrt(c2_hi_S.numerator // c2_hi_S.denominator) + 1, S)
    c_lo = Fr(isqrt(c2_lo_S.numerator // c2_lo_S.denominator), S)
    return c_lo, c_up, c2_hi


def parse_strict_rat(val):
    if not isinstance(val, str):
        raise ValueError("rational must be string, got %r" % (type(val).__name__,))
    return Fr(val)


def verify(J, target):
    try:
        n = J["n"]
        B = J["B"]
        F1 = J["F1"]
        lam_s = J["lambda"]
        cuts_raw = J["cuts"]
        kind = J["notch"]
        assert isinstance(n, int) and not isinstance(n, bool) and n > 0 and n % 3 == 0
        assert isinstance(B, list) and len(B) == n
        assert all(isinstance(v, int) and not isinstance(v, bool) and v > 0 for v in B)
        assert isinstance(F1, int) and not isinstance(F1, bool) and F1 > 0
        assert kind in ("apex", "none") and len(cuts_raw) == 3
        lam = parse_strict_rat(lam_s)
        cuts = [(parse_strict_rat(a), parse_strict_rat(s)) for a, s in cuts_raw]
        tg = parse_strict_rat(str(target))
        assert 0 < lam < 1 and tg > 0
    except Exception as ex:
        return False, "FORMAT " + repr(ex)

    for i, (c, s) in enumerate(cuts):
        if not (s > 0 and c + s / 4 >= 0 and c + s / 2 <= Fr(1, 2)):
            return False, "SIDE cut %d violates s>0, U(0)>=0, U(1/4)<=1/2" % i
    c2, k2 = cuts[2]
    if kind == "apex" and not (0 <= c2 + k2 / 4 <= Fr(1, 4)):
        return False, "SIDE notch cut violates 0 <= beta' <= 1/4 (N0)"

    p, q_ = lam.numerator, lam.denominator
    m0, K0 = step(B, F1, cuts[0], n)
    worst = None
    for j in range(n):
        l, r = m0[j] * q_, p * B[j] * K0
        if l < r:
            return False, "(M) fails at cell %d ratio %.10f" % (j, l / r)
        if worst is None or l * worst[1] < worst[0] * r:
            worst = (l, r, j)

    s1, K1 = step(B, F1, cuts[1], n)
    s2, K2 = step([v * q_ for v in s1], p * F1 * K1, cuts[2], n)
    h = Fr(3, 4 * n)
    main = h * Fr(sum(s2), K1 * q_ * K2)
    VN = Fr(0)
    if kind == "apex":
        m, E = notch_measures(n, cuts[2])
        VN = h * Fr(sum(a * b for a, b in zip(s1, m)), K1 * E)
    rhs = lam**3 * F1
    if main + VN < rhs:
        return False, "(S) fails ratio %.10f" % float((main + VN) / rhs)

    c_lo, c_up, c2_hi = c_bounds(lam)
    if not (c2_hi < tg * tg):
        return False, "(C) fails: C <= %.13f is not < %s" % (float(c_up), target)

    return True, (
        "n=%d lambda=%s (M) min_ratio=%.10f@%d (S) ratio=%.10f notch_share=%.6f C<=%.13f < %s"
        % (
            n,
            lam,
            worst[0] / worst[1],
            worst[2],
            float((main + VN) / rhs),
            float(VN / (main + VN)),
            float(c_up),
            target,
        )
    )


if __name__ == "__main__":
    from pathlib import Path
    import subprocess
    t0 = time.time()
    if len(sys.argv) == 1:
        here = Path(__file__).resolve().parent
        for cname, tgt in [("cert_apex_k2_n96000.json", "2.5857265253"), ("cert_apex_k2_n48000.json", "2.5885")]:
            with open(here / cname) as fh:
                J = json.load(fh)
            ok, msg = verify(J, tgt)
            print(("PASS " if ok else "FAIL ") + f"{cname}: " + msg)
            if not ok:
                sys.exit(1)
        p = subprocess.run([sys.executable, str(here / "run_controls.py")], check=False)
        if p.returncode != 0:
            sys.exit(p.returncode)
        print("wall %.2fs" % (time.time() - t0))
        sys.exit(0)
    if len(sys.argv) != 3:
        print("usage: verify.py [cert.json target]")
        sys.exit(2)
    with open(sys.argv[1]) as fh:
        J = json.load(fh)
    ok, msg = verify(J, sys.argv[2])
    print(("PASS " if ok else "FAIL ") + msg)
    print("wall %.2fs" % (time.time() - t0))
    sys.exit(0 if ok else 1)
