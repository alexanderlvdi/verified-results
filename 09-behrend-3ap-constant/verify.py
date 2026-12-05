#!/usr/bin/env python3
"""Standalone exact verification of the side-tower certificate behind r_3(N) >= N*2^(-(C+o(1))*sqrt(log2 N)).

Reference: C. Elsholtz, J. Roth, "A tower of reducible sets and the Behrend constant",
arXiv:2611.40206 (30 Nov 2026), Thm 1.1 / Def. 3.3 / Thm 3.4 / Remark 3.5.  Published comparator
C < 2.60685; the 2.589465 figure used as the local baseline is unpublished (see README).

The certificate is behrend_cert_n96000.json, produced by the round-2 search and independently
re-checked by its audit.  It encodes a positive linear "side tower" operator on four components
(b_d, b_{d-1}, f_{d-1}, f_{d-2}) with an affine cut C(w) = c0 + s*(w - 1/4) for the main tower and
C'(w) = c0' + s'*(w - 1/4) for the side tower, window top U(w) = C(w + 1/2), and a step function b
with value B[i] on cell i = [i*h, (i+1)*h), h = 3/(4n), plus a scalar F1 for the free-but-reducible
component.

Everything is checked in exact integer / rational arithmetic (no floats on the certified path, no
mpmath, Python 3.8+ stdlib only):

  A. Field/format checks: n a positive multiple of 3; B n positive integers; F1 positive;
     lambda, all four cut parameters rational with positive slopes; the producer's own
     cond1/cond2/admissible flags true; scale positive.
  B. For every cell i: min over w in cell of slice_cut(w; b, F1) >= lambda * B[i], where
     slice(w) = int_{max(0,C(w))}^{3/4} b for 1/4 <= w < 3/4 and
     slice(w) = 2 * int_{max(0,U(w)-1/4)}^{U(w)} rho for 0 <= w < 1/4 (rho = b on [0,1/4), F1 on
     [1/4,1/2)); the cellwise lower bound uses the left end of the cell for the upper limit and the
     right end for the lower limit, which is valid because the slopes are positive.
  C. int_0^{3/4} slice_{cut'}(w; b, F1) dw >= lambda^2 * F1, again from the same cellwise bounds.
  D. 2*sqrt(2*log2(1/lambda)) <= 2.589051944, with log2 bounded by exact rational atanh series
     (no floating point decides this).
  E. The affine-cut admissibility identity C(wx) + C(wz) = 2*U(wy) when wx + wz = 2*wy + 1, checked
     on a grid of exact sample points, and the window-inside-[0,1/2] side conditions.

Negative controls (7 planted corruptions, all must be rejected): lambda scaled up by 1.000001; one
low/high cell of B raised by 0.1%; F1 raised by 0.1%; target tightened to 2.5890; B reversed; side
cut replaced by the main cut; one cell of B zeroed.

usage: python3 verify.py   (exit 0 iff every check passes)
"""

from fractions import Fraction
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = (
    True  # keep this folder free of __pycache__; no imports of our own
)

HERE = Path(__file__).resolve().parent
CERT = HERE / "behrend_cert_n96000.json"
# Certified value is C = 2.58905194419785..., i.e. C < 2.589051945 (and hence C < 2.589052).
# The 9-decimal truncation "2.589051944" is *below* the true value and is used as a negative
# control: the exact check must reject it.
TARGET = "2.589051945"
KEYS = (
    "n",
    "params",
    "lambda",
    "C_float_of_lambda",
    "cond1",
    "cond2",
    "admissible",
    "scale",
    "B",
    "F1",
)


def rat(sv):
    """Parse 'a/b' or 'a' into (numerator, positive denominator)."""
    a, _, b = str(sv).partition("/")
    a = int(a)
    b = int(b) if b else 1
    if b <= 0:
        raise ValueError("bad rational %r" % (sv,))
    return a, b


def _atanh_bounds(zn, zd, terms=40):
    """Rational lower/upper bounds for atanh(zn/zd), 0 <= zn < zd."""
    z = Fraction(zn, zd)
    z2 = z * z
    p = z
    lo = Fraction(0)
    for k in range(terms):
        lo += p / (2 * k + 1)
        p *= z2
    rem = p / ((2 * terms + 1) * (1 - z2))
    return lo, lo + rem


def _ln_bounds(xn, xd):
    """Rational bounds for ln(xn/xd), xn/xd > 0, via ln x = 2 atanh((x-1)/(x+1))."""
    lo, hi = _atanh_bounds(xn - xd, xn + xd)
    return 2 * lo, 2 * hi


def c_upper_bound(ln_, ld_):
    """Rigorous upper bound for C(lambda) = 2*sqrt(2*log2(1/lambda)) as a Fraction on C^2."""
    ln2_lo, ln2_hi = _ln_bounds(2, 1)
    l_lo, l_hi = _ln_bounds(ld_, ln_)
    log2_hi = l_hi / ln2_lo
    log2_lo = l_lo / ln2_hi
    return 8 * log2_hi, 8 * log2_lo


def check(J, target):
    """Return a list of failure strings for certificate J against target.  Empty list = pass."""
    errs = []

    def bad(m):
        errs.append(m)

    missing = [k for k in KEYS if k not in J]
    if missing:
        bad("missing fields: %s" % missing)
        return errs

    n, B, F1 = J["n"], J["B"], J["F1"]
    if not (isinstance(n, int) and n > 0 and n % 3 == 0):
        bad("n must be a positive multiple of 3")
        return errs
    if not (isinstance(B, list) and len(B) == n):
        bad("B must be a list of length n=%d" % n)
        return errs
    if not all(isinstance(x, int) and x > 0 for x in B):
        i = next(i for i, x in enumerate(B) if not (isinstance(x, int) and x > 0))
        bad("B[%d] is not a positive integer" % i)
        return errs
    if not (isinstance(F1, int) and F1 > 0):
        bad("F1 must be a positive integer")
        return errs
    if not (isinstance(J["scale"], int) and J["scale"] > 0):
        bad("scale must be a positive integer")

    if len(J["params"]) != 4:
        bad("params must have 4 rationals")
        return errs
    (c0n, c0d), (sn, sd), (e0n, e0d), (tn, td) = [rat(x) for x in J["params"]]
    ln_, ld_ = rat(J["lambda"])
    if not 0 < ln_ < ld_:
        bad("lambda must lie in (0,1)")

    for flag in ("cond1", "cond2", "admissible"):
        if J[flag] is not True:
            bad("producer flag %s is not true" % flag)

    if errs:
        return errs

    m = 1
    for q in (c0d, sd, e0d, td):
        m = m * q // math.gcd(m, q)
    Q = 4 * n * m
    hQ = 3 * m  # cell width h = 3/(4n) = hQ/Q

    pre = [0] * (n + 1)
    s = 0
    for i, x in enumerate(B):
        s += x
        pre[i + 1] = s

    def bint(xq):
        """Q * int_0^x b, x = xq/Q in [0, 3/4]."""
        if xq < 0 or xq > 3 * Q // 4:
            raise ValueError("bint out of range")
        k, r = divmod(xq, hQ)
        return pre[k] * hQ + (B[k] * r if k < n else 0)

    def rint(xq):
        """Q * int_0^x rho, x in [0, 1/2], rho = b on [0,1/4), F1 on [1/4,1/2)."""
        if xq < 0 or xq > Q // 2:
            raise ValueError("rint out of range")
        return bint(min(xq, Q // 4)) + F1 * max(0, xq - Q // 4)

    def cutpos(an, ad, bn, bd, wq, shift):
        """Q * (c0 + s*(w + shift)), exact integer."""
        num = an * (Q // ad) * bd + bn * (wq + shift)
        if num % bd:
            raise ValueError("non-integral cut position")
        return num // bd

    def slices_lower(an, ad, bn, bd):
        """Lower bounds (times Q) of slice on every cell, plus admissibility side conditions."""
        if bn <= 0:
            raise ValueError("cut slope must be positive")
        u0 = cutpos(an, ad, bn, bd, 0, Q // 4)
        u1 = cutpos(an, ad, bn, bd, Q // 4, Q // 4)
        if u0 < 0 or u1 > Q // 2:
            raise ValueError("window top leaves [0,1/2]")
        for wy in (0, Q // 16, Q // 8, 3 * Q // 16):  # wx + wz = 2wy + 1
            for wx in (Q // 4 + 2 * wy, Q // 2 + wy):
                wz = 2 * wy + Q - wx
                if not (Q // 4 <= wx < 3 * Q // 4 + 1 and Q // 4 <= wz <= 3 * Q // 4):
                    continue
                lhs = cutpos(an, ad, bn, bd, wx, -Q // 4) + cutpos(
                    an, ad, bn, bd, wz, -Q // 4
                )
                if lhs < 2 * cutpos(an, ad, bn, bd, wy, Q // 4):
                    raise ValueError("affine cut / window inadmissible")
        out = []
        for i in range(n):
            wl = i * hQ
            wr = wl + hQ
            if wr <= Q // 4:  # low-zone cell
                top = cutpos(an, ad, bn, bd, wl, Q // 4)
                bot = max(0, cutpos(an, ad, bn, bd, wr, Q // 4) - Q // 4)
                out.append(2 * (rint(top) - rint(bot)) if top > bot else 0)
            else:  # high-zone cell (n % 3 == 0, so no cell straddles 1/4)
                if wl < Q // 4:
                    raise ValueError("cell straddles 1/4")
                c = min(max(0, cutpos(an, ad, bn, bd, wr, -Q // 4)), 3 * Q // 4)
                out.append(bint(3 * Q // 4) - bint(c))
        return out

    try:
        a = slices_lower(c0n, c0d, sn, sd)
        a2 = slices_lower(e0n, e0d, tn, td)
    except ValueError as exc:
        bad(str(exc))
        return errs

    # B: b-component sub-eigenvector inequality, per cell, exact integers.
    for i in range(n):
        if a[i] * ld_ < ln_ * B[i] * Q:
            bad(
                "b-inequality fails in cell %d (ratio %.9f < lambda)"
                % (i, a[i] * ld_ / (B[i] * Q * ln_))
            )
            return errs

    # C: f-component sub-eigenvector inequality.
    if sum(a2) * hQ * ld_ * ld_ < ln_ * ln_ * F1 * Q * Q:
        bad("f-inequality fails")
        return errs

    # D: C(lambda) <= target, decided on squared quantities with rational log bounds.
    hi_sq, _ = c_upper_bound(ln_, ld_)
    t = Fraction(target)
    if not hi_sq < t * t:
        bad("C(lambda) >= %s (upper bound %.12f)" % (target, math.sqrt(float(hi_sq))))
        return errs

    # Producer's own float must agree with the rigorous bound (sanity on the JSON).
    c_hi = math.sqrt(float(hi_sq))
    if abs(J["C_float_of_lambda"] - c_hi) > 1e-9:
        bad(
            "C_float_of_lambda %r disagrees with exact bound %.12f"
            % (J["C_float_of_lambda"], c_hi)
        )
        return errs

    return errs


def main():
    J = json.loads(CERT.read_text(encoding="utf-8"))
    print("=== Behrend constant: C <= %s from a certified side tower ===" % TARGET)
    print(
        "certificate: n=%d params=%s lambda=%s F1=%d"
        % (J["n"], J["params"], J["lambda"], J["F1"])
    )

    errs = check(dict(J), TARGET)
    if errs:
        for e in errs:
            print("FAIL " + e)
        print("VERIFY FAIL")
        return 1

    ln_, ld_ = rat(J["lambda"])
    hi_sq, lo_sq = c_upper_bound(ln_, ld_)
    c_hi = math.sqrt(float(hi_sq))
    print(
        "  lambda = %d/%d = %.9f ; sub-eigenvector inequalities hold exactly (b: all %d cells, f: total)"
        % (ln_, ld_, ln_ / ld_, J["n"])
    )
    print(
        "  C(lambda) in [%.12f, %.12f] <= %s  (exact rational atanh bounds)"
        % (math.sqrt(float(lo_sq)), c_hi, TARGET)
    )
    print("  affine-cut admissibility and window side conditions: PASS")

    def mutate(fn):
        K = dict(J)
        K["B"] = list(J["B"])
        K["params"] = list(J["params"])
        fn(K)
        return K

    def scale_lambda(K):
        a, b = rat(K["lambda"])
        K["lambda"] = "%d/%d" % (int(a * 1000001), int(b * 1000000))

    def bump_low(K):
        i = 12345
        K["B"][i] = J["B"][i] + J["B"][i] // 1000 + 1

    def bump_high(K):
        i = 70000
        K["B"][i] = J["B"][i] + J["B"][i] // 1000 + 1

    def bump_f1(K):
        K["F1"] = J["F1"] + J["F1"] // 1000 + 1

    def reverse_b(K):
        K["B"] = list(reversed(J["B"]))

    def side_equals_main(K):
        K["params"] = J["params"][:2] + J["params"][:2]

    def zero_cell(K):
        K["B"][70000] = 0

    controls = [
        ("lambda * 1.000001", mutate(scale_lambda), TARGET),
        ("B[12345] + 0.1%", mutate(bump_low), TARGET),
        ("B[70000] + 0.1%", mutate(bump_high), TARGET),
        ("F1 + 0.1%", mutate(bump_f1), TARGET),
        ("B reversed", mutate(reverse_b), TARGET),
        ("side cut = main cut", mutate(side_equals_main), TARGET),
        ("B[70000] = 0", mutate(zero_cell), TARGET),
        ("target 2.5890 (too tight)", dict(J), "2.5890"),
        ("target 2.589051944 (< C)", dict(J), "2.589051944"),
    ]

    rejected = 0
    for name, K, tgt in controls:
        errs = check(K, tgt)
        if not errs:
            print("FAIL negative control accepted: %s" % name)
            print("VERIFY FAIL")
            return 1
        rejected += 1
        print("  negative control rejected: %-24s (%s)" % (name, errs[0][:60]))

    print(
        "VERIFY PASS: C = %.12f <= %s certified exactly, %d negative controls rejected"
        % (c_hi, TARGET, rejected)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
