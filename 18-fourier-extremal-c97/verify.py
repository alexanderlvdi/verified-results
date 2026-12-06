#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for 18-fourier-extremal-c97 (C_97 >= 250000/293791 = 0.850945059583...)."""
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED_SHA256 = "4ef59d5af9f972d33eb1e922fe37f6a5fc731647ca0d8934237088eb91f1af1a"


def verify_cert_with_bin(bin_path: Path, cert_path: Path, B_override=None, p_override=None, verbose=True):
    raw = cert_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    cert = json.loads(raw)
    A = Fr(cert["A"])
    T = Fr(cert["T"])
    n = int(cert["n"])
    p = [Fr(s) for s in cert["p"]]
    if p_override:
        for j, v in p_override.items():
            p[j] = Fr(v)
    B = Fr(cert["B"]) if B_override is None else Fr(B_override)
    assert A == 4 and T > 1 and n >= 1 and len(p) == n + 1
    bad = [j for j, v in enumerate(p) if not (1 - A <= v <= 1)]
    if bad:
        return False, f"p_j outside [1-A,1] at {bad[:5]}"

    d = (T - 1) / n
    s = [(p[j + 1] - p[j]) / d for j in range(n)]
    c = [(s[j - 1] if j >= 1 else Fr(0)) - (s[j] if j < n else Fr(0)) for j in range(n + 1)]
    h0 = 2 * (1 + sum(d * (p[j] + p[j + 1]) / 2 for j in range(n)))
    if not (abs(h0) <= B):
        return False, f"|h(0)|={float(h0):.12f} > B={float(B):.12f}"

    X = 41
    J0 = abs(1 - p[0]) + abs(p[n])
    J1 = sum(abs(v) for v in c)
    # Exact upper bound on tail using pi_lo = 3.141592653589793
    twopi_lo = 2.0 * 3.141592653589793
    tail_hi = 2.0 * float(J0) / (twopi_lo * X) + 2.0 * float(J1) / ((twopi_lo * X) ** 2)
    if tail_hi >= float(B):
        return False, f"tail_hi={tail_hi} >= B"

    lines = [f"{int(T)} {n} {X} 21 {float(B):.18e} {float(1 - p[0]):.18e} {float(p[n]):.18e} {float(h0):.18e}"]
    for v in c:
        lines.append(f"{float(v):.20e}")
    inp = "\n".join(lines) + "\n"
    res = subprocess.run([str(bin_path)], input=inp, capture_output=True, text=True)
    if verbose and res.stdout.strip():
        print(f"  [sha={sha[:12]} h0={float(h0):.12f} tail<={tail_hi:.6f}] {res.stdout.strip()}")
    if res.returncode != 0 or "PASS" not in res.stdout:
        return False, (res.stdout + res.stderr).strip()
    return True, res.stdout.strip()


def main():
    t0 = time.time()
    cert_path = HERE / "certificate_C97.json"
    assert hashlib.sha256(cert_path.read_bytes()).hexdigest() == EXPECTED_SHA256

    with tempfile.TemporaryDirectory() as tmp:
        bin_path = Path(tmp) / "verify_c97_ld"
        subprocess.run(["gcc", "-O3", "-Wall", "-Wextra", str(HERE / "verify_c97_ld.c"), "-lm", "-o", str(bin_path)], check=True)

        ok, msg = verify_cert_with_bin(bin_path, cert_path, verbose=True)
        assert ok, f"Primary verification failed: {msg}"

        # 4 Negative Controls
        ncs = [
            ("NC1_B_below_h0", dict(B_override=Fr(117516, 100000))),
            ("NC2_B_below_peak", dict(B_override=Fr(1175162, 1000000))),
            ("NC3_box_violation", dict(p_override={5000: Fr(-30001, 10000)})),
            ("NC4_integral_preserving_bump", dict(p_override={3000: Fr(cert_p := json.loads(cert_path.read_text())["p"][3000]) + Fr(1, 20), 3001: Fr(json.loads(cert_path.read_text())["p"][3001]) - Fr(1, 20)})),
        ]
        for name, kw in ncs:
            ok_nc, msg_nc = verify_cert_with_bin(bin_path, cert_path, verbose=False, **kw)
            assert not ok_nc, f"{name} unexpectedly passed!"
            print(f"[PASS {name}] Rejected: {msg_nc[:80]}")

    print(f"VERDICT: PASS (C_97 >= 250000/293791 = 0.850945059583) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
