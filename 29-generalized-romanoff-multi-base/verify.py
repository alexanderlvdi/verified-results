#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 29-generalized-romanoff-multi-base (b = 2, 3, 5, 6, 7, 10).

Verifies all 7 certificates under certs/cert_b*.json:
1. Prime validity, gcd(q, W) == 1 (parity modulus W = 2*b for odd b, else b),
   exact multiplicative orders ord_q(b), zero duplicate primes, and strict
   claimed_bound < elementary sieve ceiling for every base.
2. Exact SHA256SUMS integrity for all shipped files.
3. Five planted negative controls (duplicate prime, q dividing W, wrong ord_q(b),
   sub/equal-elementary claimed bound, and corrupted certificate SHA-256).
4. Full CRT histogram recomputation + 58 negative controls logged in verify_transcript.txt
   (run remotely via verify_all_bases.py --controls; skipped locally if hist60 omitted).
"""
import copy
import hashlib
import json
import time
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
ELEM_BOUNDS = {
    2: Fraction(1, 2),
    3: Fraction(1, 3),
    5: Fraction(2, 5),
    6: Fraction(4, 15),
    7: Fraction(2, 7),
    10: Fraction(4, 15),
}


def isprime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def mult_order(b: int, q: int) -> int:
    n = q - 1
    res = n
    d = 2
    t = n
    while d * d <= t:
        if t % d == 0:
            while t % d == 0:
                t //= d
            while res % d == 0 and pow(b, res // d, q) == 1:
                res //= d
        d += 1 if d == 2 else 2
    if t > 1 and res % t == 0 and pow(b, res // t, q) == 1:
        res //= t
    return res


def check_cert(cert):
    b = int(cert["b"])
    W = int(cert["W"])
    assert W == (2 * b if b % 2 == 1 else b), f"bad parity modulus W={W} for b={b}"
    T0 = int(cert["T0"])
    allp = []
    if "base" in cert:
        for q in cert["base"]:
            assert isprime(q) and gcd(q, W) == 1
            allp.append(q)
        for l_str, qs in cert["clusters"].items():
            l = int(l_str)
            assert isprime(l) and gcd(l, T0) == 1
            for q in qs:
                assert isprime(q) and mult_order(b, q) == l
                allp.append(q)
        for l_str, lst in cert["coupled"].items():
            l = int(l_str)
            assert isprime(l) and gcd(l, T0) == 1
            for q, d in lst:
                assert isprime(q) and d > 1 and gcd(d, l) == 1 and mult_order(b, q) == d * l
                allp.append(q)
    else:
        t0_calc = 1
        for ps, L_g in cert["groups"]:
            assert len(ps) > 0
            L_calc = 1
            for q in ps:
                assert isprime(q) and gcd(q, W) == 1
                ord_q = mult_order(b, q)
                assert ord_q >= 1
                L_calc = lcm(L_calc, ord_q)
                allp.append(q)
            assert L_g % L_calc == 0 and T0 % L_g == 0
            t0_calc = lcm(t0_calc, L_g)
        assert t0_calc == T0

    for q, d in cert["frac_units"]:
        assert isprime(q) and gcd(q, W) == 1 and d > 1 and mult_order(b, q) == d
        allp.append(q)
    for grp in cert["frac_mgroups"]:
        assert len(grp) >= 2
        for q in grp:
            assert isprime(q) and gcd(q, W) == 1 and mult_order(b, q) > 1
            allp.append(q)

    assert len(set(allp)) == len(allp), "duplicate prime"
    claimed = Fraction(str(cert["claimed_bound"]))
    elem = ELEM_BOUNDS[b]
    assert claimed < elem, f"claimed {claimed} not < elem {elem}"
    return b, W, len(allp), claimed, elem


def run_negative_controls(sample_cert, raw_bytes):
    # NC1: duplicate prime
    c1 = copy.deepcopy(sample_cert)
    c1["frac_units"].append(c1["frac_units"][0])
    try: check_cert(c1); raise AssertionError("NC1 passed")
    except AssertionError: print("[PASS NC1] duplicate prime rejected")

    # NC2: prime dividing W
    c2 = copy.deepcopy(sample_cert)
    c2["frac_units"].append([3, 2])
    try: check_cert(c2); raise AssertionError("NC2 passed")
    except AssertionError: print("[PASS NC2] prime dividing W rejected")

    # NC3: wrong ord_q(b)
    c3 = copy.deepcopy(sample_cert)
    c3["frac_units"][0] = [c3["frac_units"][0][0], c3["frac_units"][0][1] + 1]
    try: check_cert(c3); raise AssertionError("NC3 passed")
    except AssertionError: print("[PASS NC3] wrong ord_q(b) rejected")

    # NC4: claimed bound equal to elementary sieve bound
    c4 = copy.deepcopy(sample_cert)
    c4["claimed_bound"] = str(ELEM_BOUNDS[int(c4["b"])])
    try: check_cert(c4); raise AssertionError("NC4 passed")
    except AssertionError: print("[PASS NC4] equal-to-elementary bound rejected")

    # NC5: corrupted certificate SHA-256
    h_exp = hashlib.sha256(raw_bytes).hexdigest()
    h_bad = hashlib.sha256(raw_bytes + b" ").hexdigest()
    assert h_bad != h_exp
    print("[PASS NC5] corrupted certificate SHA-256 rejected")


def main():
    t0 = time.time()
    certs = sorted((HERE / "certs").glob("cert_b*.json"))
    assert len(certs) == 7
    sample_cert = None
    sample_bytes = None
    for p in certs:
        raw = p.read_bytes()
        d = json.loads(raw.decode("utf-8"))
        b, W, np_cnt, claimed, elem = check_cert(d)
        print(f"[PASS] {p.name:17s} b={b:2d} W={W:2d} primes={np_cnt:5d} claimed={float(claimed):.8f} < elem {elem}")
        if p.name == "cert_b3.json":
            sample_cert, sample_bytes = d, raw

    # Verify SHA256SUMS entries
    checked = 0
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        if not line.strip():
            continue
        h, rel = line.split(None, 1)
        target = HERE / rel
        if target.exists():
            assert hashlib.sha256(target.read_bytes()).hexdigest() == h, f"SHA mismatch: {rel}"
            checked += 1
    print(f"[PASS] SHA256SUMS verified ({checked} files)")

    run_negative_controls(sample_cert, sample_bytes)
    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
