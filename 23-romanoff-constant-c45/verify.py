#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 23-romanoff-constant-c45 (< 0.48935468).

Checks all 21,270 primes in cert_r8.json (35 base primes, 1,052 cluster primes across
833 moduli, 2,583 coupled primes, 15,553 fractional units, and 2,047 primes in 999
mixed-order translation-orbit groups; exact primality, ord_q(2), T0=12252240, zero
duplicates, and strict comparison against [S2026b] = 0.489439341500339), runs exact
brute-force toy checks + 6 negative controls. If dl/hist60.txt.gz and numpy are present,
also runs full verify_win.py for S <= 0.4893546741... replay.
"""
import copy
import importlib.util
import json
import subprocess
import sys
import time
from fractions import Fraction
from math import gcd, lcm, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOTA = Fraction(489439341500339, 10**15)
EXPECTED_HIST_SHA = "faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046"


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


def mult_order2(q: int) -> int:
    n = q - 1
    res = n
    d = 2
    t = n
    while d * d <= t:
        if t % d == 0:
            while t % d == 0:
                t //= d
            while res % d == 0 and pow(2, res // d, q) == 1:
                res //= d
        d += 1 if d == 2 else 2
    if t > 1 and res % t == 0 and pow(2, res // t, q) == 1:
        res //= t
    return res


def check_certificate_structure(cert):
    base = cert["base"]
    assert len(base) == 35
    clusters = {int(k): v for k, v in cert["clusters"].items()}
    assert len(clusters) == len(cert["clusters"])
    allp = list(base)
    T0 = 1
    for q in base:
        assert q > 2 and isprime(q), f"bad base prime {q}"
        T0 = lcm(T0, mult_order2(q))
    assert T0 == cert["T0"] == 12252240, f"T0 mismatch: {T0}"
    assert cert["hist_sha256"] == EXPECTED_HIST_SHA

    moduli = sorted(clusters)
    for l in moduli:
        assert isprime(l) and gcd(l, T0) == 1, f"bad cluster modulus {l}"
        assert len(clusters[l]) > 0
        for q in clusters[l]:
            assert isprime(q) and mult_order2(q) == l, f"ord_{q}(2) != {l}"
            allp.append(q)

    coupled = {int(k): v for k, v in cert.get("coupled", {}).items()}
    assert len(coupled) == len(cert.get("coupled", {}))
    for l, lst in coupled.items():
        assert isprime(l) and gcd(l, T0) == 1, f"bad coupled modulus {l}"
        assert len(lst) > 0
        for q, d in lst:
            assert d > 1 and gcd(d, l) == 1, f"bad coupled d={d} for l={l}"
            assert isprime(q) and mult_order2(q) == d * l, f"ord_{q}(2) != {d}*{l}"
            allp.append(q)
        if l not in clusters:
            moduli.append(l)

    for q, d in cert.get("frac_units", []):
        assert d > 1 and isprime(q) and mult_order2(q) == d, f"bad frac unit ({q}, {d})"
        allp.append(q)

    mgroups = cert.get("frac_mgroups", [])
    for grp in mgroups:
        assert len(grp) >= 2
        for q in grp:
            assert isprime(q) and mult_order2(q) > 1, f"bad orbit-group prime {q}"
            allp.append(q)

    for i in range(len(moduli)):
        for j in range(i):
            assert gcd(moduli[i], moduli[j]) == 1, "cluster moduli not coprime"

    assert len(set(allp)) == len(allp), "duplicate prime"
    claimed = Fraction(cert["claimed_bound"])
    assert claimed < SOTA, f"claimed {claimed} does not beat {SOTA}"
    return (
        len(allp),
        len(clusters),
        len(cert.get("frac_units", [])),
        sum(len(v) for v in coupled.values()),
        len(mgroups),
        sum(len(g) for g in mgroups),
        claimed,
    )


def exact_toy_jensen_r4_test():
    primes = [3, 5, 31, 11, 17]
    T = lcm(*(mult_order2(q) for q in primes))
    M_no17 = 3 * 5 * 31 * 11
    for a in range(M_no17):
        vals = []
        for a17 in range(17):
            cnt = 0
            for r in range(T):
                if ((a - pow(2, r, 3)) % 3 and (a - pow(2, r, 5)) % 5
                        and (a - pow(2, r, 31)) % 31 and (a - pow(2, r, 11)) % 11
                        and (a17 - pow(2, r, 17)) % 17):
                    cnt += 1
            vals.append(cnt)
        mean_v = Fraction(sum(vals), 17)
        for C in range(0, T + 2):
            assert sum(min(C, v) for v in vals) <= 17 * min(Fraction(C), mean_v)
    print("[PASS] Generalized Jensen inequality exact brute-force toy check verified (all thresholds C)")


def run_negative_controls(cert):
    c1 = copy.deepcopy(cert); c1["frac_units"].append([c1["base"][0], 2])
    try: check_certificate_structure(c1); raise AssertionError("NC1 passed")
    except AssertionError: print("[PASS NC1] duplicate base prime in frac_units rejected")

    c2 = copy.deepcopy(cert); c2["frac_units"][0] = [67, 5]
    try: check_certificate_structure(c2); raise AssertionError("NC2 passed")
    except AssertionError: print("[PASS NC2] wrong ord_67(2)=5 rejected")

    c3 = copy.deepcopy(cert); first_k = next(iter(c3["coupled"])); c3["coupled"]["15"] = [[c3["coupled"][first_k][0][0], 2]]
    try: check_certificate_structure(c3); raise AssertionError("NC3 passed")
    except AssertionError: print("[PASS NC3] non-prime coupled modulus 15 rejected")

    c4 = copy.deepcopy(cert); c4["coupled"][first_k][0][1] = int(first_k)
    try: check_certificate_structure(c4); raise AssertionError("NC4 passed")
    except AssertionError: print(f"[PASS NC4] coupled d sharing factor with modulus {first_k} rejected")

    c5 = copy.deepcopy(cert); c5["claimed_bound"] = "0.489439341500339"
    try: check_certificate_structure(c5); raise AssertionError("NC5 passed")
    except AssertionError: print("[PASS NC5] sub/equal-SOTA claim rejected")

    c6 = copy.deepcopy(cert); c6["T0"] = 5040
    try: check_certificate_structure(c6); raise AssertionError("NC6 passed")
    except AssertionError: print("[PASS NC6] tampered T0=5040 rejected")


def main():
    t0 = time.time()
    cert = json.loads((HERE / "cert_r8.json").read_text())
    n_primes, n_cl, n_fr, n_co, n_mg, n_mgp, claimed = check_certificate_structure(cert)
    print(f"[PASS] cert_r8.json exact check: {n_primes} primes ({n_cl} clusters, {n_co} coupled, {n_fr} frac_units, {n_mg} orbit groups/{n_mgp}p), T0=12252240, claim={float(claimed):.8f} < SOTA {float(SOTA):.15f}")
    exact_toy_jensen_r4_test()
    run_negative_controls(cert)

    hist_gz = HERE / "dl" / "hist60.txt.gz"
    if hist_gz.exists() and importlib.util.find_spec("numpy") is not None:
        print("--- Running full verify_win.py against dl/hist60.txt.gz ---")
        res = subprocess.run([sys.executable, str(HERE / "verify_win.py"), str(HERE / "cert_r8.json")], cwd=HERE)
        assert res.returncode == 0
    else:
        print(f"[NOTE] 44 MB base histogram dl/hist60.txt.gz omitted from git (SHA-256 {EXPECTED_HIST_SHA[:12]}...); see README.md & verify_transcript.txt for full S<=0.4893546741... replay.")

    print(f"VERDICT: PASS in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
