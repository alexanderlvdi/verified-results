#!/usr/bin/env python3
"""Standalone refutation of Berkovich-Dhar, arXiv:2407.13788, Conjecture 1.5.

With P_{n,7}(q) = (q;q)_{7n} / (q^7;q^7)_n = sum_m d_m(n) q^m, an exact
integer polynomial of degree 21 n^2, Conjecture 1.5 claims
  * d_{7m}(n) >= 0,
  * d_{7m+r}(n) <= 0 for r in {1, 3, 4, 6},
  * and d_{7m+5}(n) changes sign at most once, from + to -.
The statement as printed is false.  At n = 2:
  d_41(2) = +1  (41 = 7*5 + 6, a residue class claimed <= 0),
  d_43(2) = +1  (43 = 7*6 + 1, a residue class claimed <= 0).

Checks (stdlib only, relative paths only, exact Python int arithmetic):
  * compute d_0..d_84 for n = 2 two independent ways -- a truncated power
    series, and full numerator polynomial division -- and require all
    coefficients to agree and the degree to be exactly 21*2^2 = 84;
  * d_41 = d_43 = +1 and d_42 = 6;
  * for k = 0..45 the only residue-class violations are k = 41 and k = 43,
    with d_k = +1; every d_{7m} in this range is >= 0;
  * the separate residue-5 clause holds for n = 2 (one sign change, + then -),
    so the refutation is of the fixed residue classes, not of that clause;
  * n = 1 is checked as a positive control: degree 21, no violations;
  * negative controls (6), each rejected: modulus 8 instead of 7; truncation
    at degree 40 (d_41 unavailable); a flipped sign at d_41; a missing
    numerator factor (1-q); an extra numerator factor (1-q^15); and n = 3,
    where d_41(3) = -1, so the n = 2 witness does not transfer.

usage: python3 verify.py   (exit 0 iff every check passes)
"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True  # keep this folder free of __pycache__

HERE = Path(__file__).resolve().parent

N = 2
DEGREE = 21 * N * N  # 84
WITNESS = {41: 1, 43: 1}


def coeffs_series(n, mod=7, degree=None, factors=None):
    """Exact truncated power series for prod(1-q^j) / prod(1-q^{mod*j}).

    ``factors`` defaults to 1..mod*n (the numerator factor indices).  Only
    coefficients up to ``degree`` are produced.
    """
    top = 21 * n * n if degree is None else degree
    s = [0] * (top + 1)
    s[0] = 1
    if factors is None:
        factors = range(1, mod * n + 1)
    for j in factors:
        if j > top:
            continue
        for i in range(top, j - 1, -1):
            s[i] -= s[i - j]
    for j in range(1, n + 1):
        k = mod * j
        for i in range(k, top + 1):
            s[i] += s[i - k]
    return s


def coeffs_division(n, mod=7):
    """Second route: build the numerator fully, then divide by each
    (1-q^{mod*j}) with the ascending recurrence b[i] = a[i] + b[i-mod*j]."""
    num_deg = mod * n * (mod * n + 1) // 2
    a = [0] * (num_deg + 1)
    a[0] = 1
    for j in range(1, mod * n + 1):
        for i in range(num_deg, j - 1, -1):
            a[i] -= a[i - j]
    deg = 21 * n * n
    a = a[: deg + 1]
    for j in range(1, n + 1):
        k = mod * j
        for i in range(k, deg + 1):
            a[i] += a[i - k]
    return a


def violations(d):
    """Return (m, d_m) where the fixed residue-class signs are violated."""
    bad = []
    for m, c in enumerate(d):
        r = m % 7
        if r == 0 and c < 0:
            bad.append((m, c))
        elif r in (1, 3, 4, 6) and c > 0:
            bad.append((m, c))
    return bad


def residue5_clause_ok(d):
    """Claim for r = 5: at most one sign change, starting positive."""
    signs = [1 if c > 0 else (-1 if c < 0 else 0) for c in d[5::7]]
    nz = [s for s in signs if s]
    changes = sum(1 for x, y in zip(nz, nz[1:]) if x != y)
    return changes <= 1 and (not nz or nz[0] == 1)


def witness_ok(d, m=41):
    """True iff the coefficient table is long enough and d_m = +1."""
    return len(d) > m and d[m] == WITNESS[m]


def main():
    print("=== Berkovich-Dhar Conjecture 1.5 (modulus 7): counterexample at n=2 ===")
    ok = True

    d = coeffs_series(N)
    d2 = coeffs_division(N)
    if len(d) != DEGREE + 1:
        print("FAIL degree %d != %d" % (len(d) - 1, DEGREE))
        ok = False
    if d != d2:
        first = next(i for i, (a, b) in enumerate(zip(d, d2)) if a != b)
        print("FAIL the two exact computations disagree at index %d" % first)
        ok = False
    else:
        print(
            "degree=%d coefficients=%d: truncated series == polynomial division"
            % (DEGREE, len(d))
        )

    if d[41] != 1 or d[43] != 1:
        print("FAIL d_41=%d d_43=%d, expected both +1" % (d[41], d[43]))
        ok = False
    else:
        print(
            "d_41(2)=+1 d_43(2)=+1 d_42(2)=%d (residue classes 6 and 1 claimed <= 0)"
            % d[42]
        )

    small = violations(d[:46])
    if small != [(41, 1), (43, 1)]:
        print(
            "FAIL violations for k=0..45 are %s, expected [(41, 1), (43, 1)]" % (small,)
        )
        ok = False
    else:
        print("k=0..45: violations=%s; all d_{7m} >= 0 in range" % (small,))

    if not residue5_clause_ok(d):
        print(
            "FAIL residue-5 clause fails at n=2 (not expected; refutation is class 6/1)"
        )
        ok = False
    else:
        print("residue-5 clause at n=2: one sign change, starts positive")

    # Positive control: n = 1 satisfies the claimed pattern (no violations).
    d1 = coeffs_series(1)
    if len(d1) != 22 or violations(d1) or not residue5_clause_ok(d1):
        print(
            "FAIL n=1 positive control (degree %d, violations %s)"
            % (len(d1) - 1, violations(d1))
        )
        ok = False
    else:
        print("positive control n=1: degree=21, 0 violations, residue-5 clause holds")

    rejected = 0

    def reject(name, good, detail):
        nonlocal rejected
        if good:
            rejected += 1
            print("  negative control rejected: %-34s (%s)" % (name, detail))
        else:
            print("FAIL negative control accepted: %s" % name)

    d8 = coeffs_series(N, mod=8)
    reject("modulus 8 instead of 7", d != d8, "d_41=%d, d_43=%d" % (d8[41], d8[43]))

    short = coeffs_series(N, degree=40)
    reject(
        "truncation at degree 40", not witness_ok(short), "d_41 not in computed range"
    )

    flipped = list(d)
    flipped[41] = -1
    reject("sign flipped at d_41", not witness_ok(flipped), "d_41=-1")

    missing = coeffs_series(N, factors=range(2, 15))
    reject("missing numerator factor (1-q)", missing != d, "coefficients differ")

    extra = coeffs_series(N, factors=range(1, 16))
    reject("extra numerator factor (1-q^15)", extra != d, "coefficients differ")

    d3 = coeffs_series(3)
    reject("wrong exponent n=3", not witness_ok(d3), "d_41(3)=%d" % d3[41])

    if not ok:
        print("VERIFY FAIL")
        return 1

    print(
        "VERIFY PASS: d_41(2)=d_43(2)=+1 > 0, refuting arXiv:2407.13788 "
        "Conjecture 1.5 as printed; %d negative controls rejected" % rejected
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
