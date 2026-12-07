#!/usr/bin/env python3
"""Standalone pure-Python verifier for record-low ancilla-free Clifford+T
GF(2^m) multiplier circuits and phase-polynomial certificates.

Dependencies: Python 3 standard library only.
Exit code: 0 iff all certificates, executable OpenQASM 2.0 Clifford+T circuits,
F_2[x]/(x^2) = 15 optimality, and all planted negative controls behave as specified.
"""

from __future__ import annotations

import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# Benchmark records: m -> (cert_file, qasm_file_or_None, poly_int, published_sota, sota_source)
RECORDS = {
    8: (
        "certs/WIN_gf2_8.txt",
        "circuits/gf2_8_T113.qasm",
        (1 << 8) | (1 << 4) | (1 << 3) | (1 << 2) | 1,
        123,
        "arXiv:2603.29894v2 Table 1 (ATQ / VarTODD+GigaEvo V,K); arXiv:2602.15285v2",
    ),
    11: (
        "certs/WIN_gf2_11.txt",
        "circuits/gf2_11_T183.qasm",
        (1 << 11) | (1 << 2) | 1,
        215,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    12: (
        "certs/WIN_gf2_12.txt",
        "circuits/gf2_12_T195.qasm",
        (1 << 12) | (1 << 6) | (1 << 4) | (1 << 1) | 1,
        243,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    13: (
        "certs/WIN_gf2_13.txt",
        "circuits/gf2_13_T221.qasm",
        (1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1,
        293,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    14: (
        "certs/WIN_gf2_14.txt",
        "circuits/gf2_14_T239.qasm",
        (1 << 14) | (1 << 8) | (1 << 6) | (1 << 1) | 1,
        319,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    15: (
        "certs/WIN_gf2_15.txt",
        "circuits/gf2_15_T253.qasm",
        (1 << 15) | (1 << 1) | 1,
        363,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    16: (
        "certs/WIN_gf2_16.txt",
        "circuits/gf2_16_T273.qasm",
        (1 << 16) | (1 << 12) | (1 << 3) | (1 << 1) | 1,
        383,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    32: (
        "certs/WIN_gf2_32.txt",
        None,
        (1 << 32) | (1 << 28) | (1 << 3) | (1 << 2) | 1,
        1177,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
    64: (
        "certs/WIN_gf2_64.txt",
        None,
        (1 << 64) | (1 << 4) | (1 << 3) | (1 << 1) | 1,
        3729,
        "arXiv:2603.29894v2 Table 1 (VarTODD+GigaEvo V)",
    ),
}


def poly_mul_mod(a: int, b: int, m: int, poly: int) -> int:
    res = 0
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if (a >> m) & 1:
            a ^= poly
    return res


def poly_mod(a: int, b: int) -> int:
    db = b.bit_length() - 1
    while a and a.bit_length() - 1 >= db:
        a ^= b << (a.bit_length() - 1 - db)
    return a


def poly_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, poly_mod(a, b)
    return a


def is_irreducible(poly: int, m: int) -> bool:
    """Rabin irreducibility test over F_2[x]."""
    if poly.bit_length() - 1 != m or (poly & 1) == 0:
        return False
    # Prime divisors of m
    primes = []
    tmp = m
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            primes.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        primes.append(tmp)

    # Compute x^(2^k) mod poly for k = 0..m
    x = 2
    cur = x
    pows = [cur]
    for _ in range(m):
        cur = poly_mul_mod(cur, cur, m, poly)
        pows.append(cur)
    if pows[m] != x:
        return False
    for q in primes:
        if poly_gcd(poly, pows[m // q] ^ x) != 1:
            return False
    return True


def parse_parity_text(text: str, expected_n: int | None = None) -> tuple[int, int, list[int]]:
    toks = text.split()
    if len(toks) < 2:
        raise ValueError("malformed parity matrix header")
    N, n = int(toks[0]), int(toks[1])
    if expected_n is not None and n != expected_n:
        raise ValueError(f"width mismatch: got {n}, expected {expected_n}")
    rows_str = toks[2:]
    if len(rows_str) != N:
        raise ValueError(f"row count mismatch: header N={N}, actual={len(rows_str)}")
    rows: list[int] = []
    seen: set[int] = set()
    for s in rows_str:
        if len(s) != n or any(ch not in "01" for ch in s):
            raise ValueError("invalid binary row")
        mask = 0
        for i, ch in enumerate(s):
            if ch == "1":
                mask |= 1 << i
        if mask == 0:
            raise ValueError("zero row present")
        if mask in seen:
            raise ValueError("duplicate row present")
        seen.add(mask)
        rows.append(mask)
    return N, n, rows


def gf_target_triples(m: int, poly: int) -> set[tuple[int, int, int]]:
    if not is_irreducible(poly, m):
        raise ValueError(f"polynomial 0x{poly:x} is not irreducible of degree {m}")
    red = []
    cur = 1
    for _ in range(2 * m - 1):
        red.append(cur)
        cur <<= 1
        if (cur >> m) & 1:
            cur ^= poly
    triples: set[tuple[int, int, int]] = set()
    for i in range(m):
        for j in range(m):
            v = red[i + j]
            for k in range(m):
                if (v >> k) & 1:
                    triples.add((i, m + j, 2 * m + k))
    return triples


def verify_parity_rows(
    rows: list[int],
    n: int,
    target_triples: set[tuple[int, int, int]],
    threshold: int | None = None,
) -> tuple[list[int], list[tuple[int, int]]]:
    """Verify full symmetric F_2 signature tensor (deg 1, 2, 3) using bit-packed
    column masks, returning explicit (linear_rem_mod8, cz_pairs) Clifford data."""
    N = len(rows)
    if threshold is not None and N >= threshold:
        raise ValueError(f"T-count {N} >= threshold {threshold}")

    cols = [0] * n
    for j, r in enumerate(rows):
        bit = 1 << j
        tmp = r
        while tmp:
            lsb = tmp & -tmp
            i = lsb.bit_length() - 1
            cols[i] |= bit
            tmp ^= lsb

    lin_rem = [0] * n
    for i in range(n):
        wt = cols[i].bit_count()
        if wt & 1:
            raise ValueError(f"odd linear column weight at index {i}")
        lin_rem[i] = (-wt) % 8

    cz_pairs: list[tuple[int, int]] = []
    for i in range(n):
        ci = cols[i]
        for j in range(i + 1, n):
            ov = (ci & cols[j]).bit_count()
            if ov & 1:
                raise ValueError(f"odd quadratic overlap at pair ({i},{j})")
            if (2 * ov) % 8 == 4:
                cz_pairs.append((i, j))

    # Full symmetric cubic tensor check over all (x < y < z)
    m = n // 3
    for x in range(n):
        cx = cols[x]
        for y in range(x + 1, n):
            cxy = cx & cols[y]
            if not cxy:
                continue
            is_ab = x < m and m <= y < 2 * m
            for z in range(y + 1, n):
                got = (cxy & cols[z]).bit_count() & 1
                exp = 1 if (is_ab and z >= 2 * m and (x, y, z) in target_triples) else 0
                if got != exp:
                    raise ValueError(f"cubic tensor mismatch at ({x},{y},{z}): got {got}, exp {exp}")

    # Also verify nonzero target triples whose (x, y) had cxy == 0 are caught
    for x, y, z in target_triples:
        if ((cols[x] & cols[y] & cols[z]).bit_count() & 1) != 1:
            raise ValueError(f"missing target triple ({x},{y},{z})")

    return lin_rem, cz_pairs


def check_z8_phase_functional(
    rows: list[int],
    lin_rem: list[int],
    cz_pairs: list[tuple[int, int]],
    m: int,
    poly: int,
    samples: int = 300,
) -> None:
    """Verify g(x) + R_Clifford(x) == 4 * (c . (a*b mod p)) (mod 8) on random inputs."""
    rng = random.Random(20261207 + m)
    mask_m = (1 << m) - 1
    for _ in range(samples):
        a = rng.getrandbits(m)
        b = rng.getrandbits(m)
        c = rng.getrandbits(m)
        x = a | (b << m) | (c << (2 * m))

        g = 0
        for r in rows:
            if (r & x).bit_count() & 1:
                g += 1
        g &= 7

        r_clif = 0
        for i, coeff in enumerate(lin_rem):
            if coeff and ((x >> i) & 1):
                r_clif += coeff
        for i, j in cz_pairs:
            if ((x >> i) & 1) and ((x >> j) & 1):
                r_clif += 4
        r_clif &= 7

        prod = poly_mul_mod(a, b, m, poly)
        f_val = (c & prod).bit_count() & 1
        if ((g + r_clif) & 7) != (4 * f_val):
            raise ValueError("Z8 phase-polynomial Clifford-remainder mismatch")


def walsh_basis_masks(m: int) -> list[int]:
    M = 1 << m
    all_ones = (1 << M) - 1
    masks = []
    for k in range(m):
        unit = ((1 << (1 << k)) - 1) << (1 << k)
        cur = unit
        width = 1 << (k + 1)
        while width < M:
            cur |= cur << width
            width <<= 1
        masks.append(cur & all_ones)
    return masks


def verify_qasm_circuit(
    qasm_text: str,
    m: int,
    poly: int,
    expected_t_count: int,
    target_triples: set[tuple[int, int, int]],
    sim_trials: int = 8,
) -> dict[str, int]:
    """Parse an OpenQASM 2.0 Clifford+T circuit, perform symbolic frame + Z8
    extraction, AND execute bit-sliced gate-by-gate quantum simulation."""
    n = 3 * m
    gates: list[tuple[str, list[int]]] = []
    saw_qreg = False
    for raw in qasm_text.splitlines():
        ln = raw.split("//")[0].strip()
        if not ln or ln.startswith("OPENQASM") or ln.startswith("include"):
            continue
        if ln.startswith("qreg "):
            assert ln == f"qreg q[{n}];", f"unexpected qreg: {ln}"
            saw_qreg = True
            continue
        if not ln.endswith(";"):
            raise ValueError(f"missing semicolon: {ln}")
        op, rest = ln[:-1].strip().split(None, 1)
        args = []
        for tok in rest.split(","):
            tok = tok.strip()
            if not (tok.startswith("q[") and tok.endswith("]")):
                raise ValueError(f"unexpected qubit arg: {tok}")
            idx = int(tok[2:-1])
            if not (0 <= idx < n):
                raise ValueError(f"qubit index out of range: {idx}")
            args.append(idx)
        gates.append((op, args))
    if not saw_qreg:
        raise ValueError("missing qreg declaration")

    # Outer Hadamard conjugation on c register
    exp_h = [("h", [2 * m + k]) for k in range(m)]
    if len(gates) < 2 * m or gates[:m] != exp_h or gates[-m:] != exp_h:
        raise ValueError("missing or malformed Hadamard conjugation on c register")
    mid = gates[m:-m]

    allowed = {"cx", "t", "s", "sdg", "z", "cz"}
    counts = {g: 0 for g in allowed}
    counts["h"] = 2 * m

    # 1) Symbolic F2 frame propagation + Z8 coefficient extraction
    frame = [1 << i for i in range(n)]
    t_forms: list[int] = []
    lin_clif = [0] * n
    quad_clif: dict[tuple[int, int], int] = {}

    for op, args in mid:
        if op not in allowed:
            raise ValueError(f"forbidden gate {op!r} inside diagonal subcircuit")
        counts[op] += 1
        if op == "cx":
            if len(args) != 2 or args[0] == args[1]:
                raise ValueError(f"invalid cx args: {args}")
            frame[args[1]] ^= frame[args[0]]
        elif op == "t":
            if len(args) != 1:
                raise ValueError("invalid t args")
            t_forms.append(frame[args[0]])
        elif op in ("s", "sdg", "z"):
            if len(args) != 1:
                raise ValueError(f"invalid {op} args")
            fmask = frame[args[0]]
            # Only identity-frame Clifford corrections are emitted after uncomputation,
            # though general linear forms fmask work too; check fmask is single bit or handle generally:
            coeff = 2 if op == "s" else (4 if op == "z" else 6)
            bits = [i for i in range(n) if (fmask >> i) & 1]
            # mod 8 expansion of coeff * (fmask . x mod 2): coeff * sum x_i - 2*coeff * sum_{i<j} x_i x_j + ...
            if len(bits) != 1:
                raise ValueError("non-basis Clifford correction inside diagonal block")
            lin_clif[bits[0]] = (lin_clif[bits[0]] + coeff) % 8
        elif op == "cz":
            if len(args) != 2 or args[0] == args[1]:
                raise ValueError(f"invalid cz args: {args}")
            f0, f1 = frame[args[0]], frame[args[1]]
            if f0.bit_count() != 1 or f1.bit_count() != 1:
                raise ValueError("non-basis cz gate")
            i0 = f0.bit_length() - 1
            i1 = f1.bit_length() - 1
            pair = (min(i0, i1), max(i0, i1))
            quad_clif[pair] = (quad_clif.get(pair, 0) + 4) % 8

    if frame != [1 << i for i in range(n)]:
        raise ValueError("CNOT network failed to uncompute back to identity basis")
    if counts["t"] != expected_t_count:
        raise ValueError(f"T-count mismatch: circuit has {counts['t']}, expected {expected_t_count}")

    # Verify extracted T forms + Clifford gates give exact target cubic and 0 mod 8 linear/quad remainder
    lin_rem, cz_pairs = verify_parity_rows(t_forms, n, target_triples)
    for i in range(n):
        if lin_clif[i] != lin_rem[i]:
            raise ValueError(f"Clifford linear correction mismatch at qubit {i}")
    cz_set = {p for p, v in quad_clif.items() if v == 4}
    if cz_set != set(cz_pairs):
        raise ValueError("Clifford CZ correction mismatch")

    # 2) Bit-sliced gate-by-gate quantum statevector simulation over all 2^m Walsh branches
    M = 1 << m
    all_ones = (1 << M) - 1
    c_masks = walsh_basis_masks(m)
    rng = random.Random(20261207 + m)
    for trial in range(sim_trials):
        a = rng.randrange(1, M) if trial > 0 else 1
        b = rng.randrange(1, M) if trial > 0 else 1
        c = rng.randrange(0, M)
        expected_c = c ^ poly_mul_mod(a, b, m, poly)

        q = [all_ones if ((a >> i) & 1) else 0 for i in range(m)]
        q += [all_ones if ((b >> i) & 1) else 0 for i in range(m)]
        q += list(c_masks)

        ph0 = 0
        ph1 = 0
        ph2 = 0
        for k in range(m):
            if (c >> k) & 1:
                ph2 ^= c_masks[k]

        for op, args in mid:
            if op == "cx":
                q[args[1]] ^= q[args[0]]
            elif op == "t":
                v = q[args[0]]
                c1 = ph0 & v
                ph0 ^= v
                c2 = ph1 & c1
                ph1 ^= c1
                ph2 ^= c2
            elif op == "s":
                v = q[args[0]]
                c2 = ph1 & v
                ph1 ^= v
                ph2 ^= c2
            elif op == "sdg":
                v = q[args[0]]
                c2 = ph1 & v
                ph1 ^= v
                ph2 ^= c2 ^ v
            elif op == "z":
                ph2 ^= q[args[0]]
            elif op == "cz":
                ph2 ^= q[args[0]] & q[args[1]]

        for i in range(m):
            if q[i] != (all_ones if ((a >> i) & 1) else 0):
                raise ValueError("register a mutated")
            if q[m + i] != (all_ones if ((b >> i) & 1) else 0):
                raise ValueError("register b mutated")
            if q[2 * m + i] != c_masks[i]:
                raise ValueError("register c frame mutated")

        if ph0 != 0 or ph1 != 0:
            raise ValueError("non-real residual phase (T/S error)")
        exp_mask = 0
        for k in range(m):
            if (expected_c >> k) & 1:
                exp_mask ^= c_masks[k]
        if ph2 != exp_mask:
            raise ValueError("output state mismatch after un-Hadamard")

    return counts


def verify_ring_x2_optimality(cert_path: str) -> None:
    """Verify F_2[x]/(x^2) = 15 certificate and exhaustive RM(2,6) optimality."""
    text = open(cert_path).read()
    N, n, rows = parse_parity_text(text, expected_n=6)
    if N != 15:
        raise ValueError(f"expected 15 rows for F_2[x]/x^2, got {N}")
    # Target triples for f = c0*a0*b0 + c1*(a0*b1 + a1*b0), vars (a0,a1,b0,b1,c0,c1) = (0..5)
    triples = {(0, 2, 4), (0, 3, 5), (1, 2, 5)}
    lin_rem, cz_pairs = verify_parity_rows(rows, 6, triples)

    # Exhaustive search over all 2^21 coset elements of RM(2,6) \cap {h(0)=0}
    y_star = 0
    for r in rows:
        y_star |= 1 << r

    q_basis = []
    for i in range(5):
        q_basis.append(sum((1 << p) for p in range(64) if (p >> i) & 1))
    for i in range(5):
        for j in range(i + 1, 5):
            q_basis.append(sum((1 << p) for p in range(64) if ((p >> i) & 1) and ((p >> j) & 1)))

    l_basis = [sum((1 << p) for p in range(64) if (p >> 5) & 1)]
    for i in range(5):
        l_basis.append(sum((1 << p) for p in range(64) if ((p >> 5) & 1) and ((p >> i) & 1)))

    mask_c1_0 = sum((1 << p) for p in range(64) if ((p >> 5) & 1) == 0)
    mask_c1_1 = sum((1 << p) for p in range(64) if ((p >> 5) & 1) == 1)
    y0_half = y_star & mask_c1_0
    y1_half = y_star & mask_c1_1

    ells = [0]
    for b in l_basis:
        ells += [x ^ b for x in ells]
    qs = [0]
    for b in q_basis:
        qs += [x ^ b for x in qs]

    best = 64
    cnt_best = 0
    for q in qs:
        w0 = (y0_half ^ (q & mask_c1_0)).bit_count()
        if w0 > 15:
            continue
        base1 = y1_half ^ (q & mask_c1_1)
        for l in ells:
            w = w0 + (base1 ^ l).bit_count()
            if w < best:
                best = w
                cnt_best = 1
            elif w == best:
                cnt_best += 1
    if best != 15:
        raise ValueError(f"RM(2,6) coset minimum was {best}, expected 15")
    print(f"OPT  F_2[x]/(x^2) exact T=15 certified (RM(2,6) 2^21 coset min={best}, multiplicity={cnt_best})")


def verify_base_components() -> None:
    specs = [
        ("certs/base_f2_T7.txt", 1, {(0, 1, 2)}, 7, "F_2"),
        ("certs/base_gf2_2_T17.txt", 2, gf_target_triples(2, 0b111), 17, "GF(2^2)"),
        ("certs/base_ring_x3_T25.txt", 3, {(0, 3, 6), (0, 4, 7), (1, 3, 7), (0, 5, 8), (1, 4, 8), (2, 3, 8)}, 25, "F_2[x]/(x^3)"),
        ("certs/base_gf2_3_T29.txt", 3, gf_target_triples(3, 0b1011), 29, "GF(2^3)"),
        ("certs/base_gf2_4_T39.txt", 4, gf_target_triples(4, 0b10011), 39, "GF(2^4)"),
    ]
    for rel, d, triples, exp_n, label in specs:
        N, n, rows = parse_parity_text(open(os.path.join(HERE, rel)).read(), expected_n=3 * d)
        assert N == exp_n
        verify_parity_rows(rows, n, triples)
        print(f"BASE {label:12s} N={N:2d} exact tensor OK")


def run_negative_controls() -> None:
    def load_raw(rel):
        return open(os.path.join(HERE, rel)).read()

    # Helper to check a parity text fails
    def must_reject_parity(name, fn):
        try:
            fn()
        except Exception as exc:
            print(f"NEG  {name:48s} -> REJECTED ({exc})")
            return
        raise AssertionError(f"Negative control {name} was NOT rejected!")

    # 1. Bitflip row 0 col 0 in GF(2^8)
    raw8 = load_raw("certs/WIN_gf2_8.txt").splitlines()
    r1 = ("1" if raw8[1][0] == "0" else "0") + raw8[1][1:]
    txt_bitflip8 = "\n".join([raw8[0], r1] + raw8[2:])
    must_reject_parity("bitflip P[0,0] in GF(2^8)", lambda: verify_parity_rows(parse_parity_text(txt_bitflip8, 24)[2], 24, gf_target_triples(8, RECORDS[8][2])))

    # 2. Drop last row in GF(2^11)
    raw11 = load_raw("certs/WIN_gf2_11.txt").splitlines()
    N11 = int(raw11[0].split()[0])
    txt_drop11 = "\n".join([f"{N11-1} 33"] + raw11[1:-1])
    must_reject_parity("drop last row in GF(2^11)", lambda: verify_parity_rows(parse_parity_text(txt_drop11, 33)[2], 33, gf_target_triples(11, RECORDS[11][2])))

    # 3. Duplicate row in GF(2^12)
    raw12 = load_raw("certs/WIN_gf2_12.txt").splitlines()
    N12 = int(raw12[0].split()[0])
    txt_dup12 = "\n".join([f"{N12+1} 36"] + raw12[1:] + [raw12[1]])
    must_reject_parity("duplicate row in GF(2^12)", lambda: verify_parity_rows(parse_parity_text(txt_dup12, 36)[2], 36, gf_target_triples(12, RECORDS[12][2])))

    # 4. Wrong irreducible polynomial (0x11B AES instead of 0x11D) in GF(2^8)
    must_reject_parity("wrong irred poly 0x11B for GF(2^8)", lambda: verify_parity_rows(parse_parity_text(load_raw("certs/WIN_gf2_8.txt"), 24)[2], 24, gf_target_triples(8, 0x11B)))

    # 5. Reducible polynomial x^13 + 1
    must_reject_parity("reducible poly x^13 + 1", lambda: gf_target_triples(13, (1 << 13) | 1))

    # 6. Swapped a <-> c blocks in GF(2^14)
    _, _, rows14 = parse_parity_text(load_raw("certs/WIN_gf2_14.txt"), 42)
    swapped14 = [((r & 0x3FFF) << 28) | (r & (0x3FFF << 14)) | ((r >> 28) & 0x3FFF) for r in rows14]
    must_reject_parity("swap a<->c registers in GF(2^14)", lambda: verify_parity_rows(swapped14, 42, gf_target_triples(14, RECORDS[14][2])))

    # 7. Bit-reversed c register in GF(2^15)
    _, _, rows15 = parse_parity_text(load_raw("certs/WIN_gf2_15.txt"), 45)
    rev15 = []
    for r in rows15:
        c = (r >> 30) & 0x7FFF
        rc = 0
        for k in range(15):
            if (c >> k) & 1:
                rc |= 1 << (14 - k)
        rev15.append((r & ((1 << 30) - 1)) | (rc << 30))
    must_reject_parity("bit-reversed c register in GF(2^15)", lambda: verify_parity_rows(rev15, 45, gf_target_triples(15, RECORDS[15][2])))

    # 8. Bitflip in GF(2^64)
    raw64 = load_raw("certs/WIN_gf2_64.txt").splitlines()
    r64 = raw64[1][:-1] + ("1" if raw64[1][-1] == "0" else "0")
    txt_bitflip64 = "\n".join([raw64[0], r64] + raw64[2:])
    must_reject_parity("bitflip last col in GF(2^64)", lambda: verify_parity_rows(parse_parity_text(txt_bitflip64, 192)[2], 192, gf_target_triples(64, RECORDS[64][2])))

    # 9. Tie with threshold (N >= threshold rejected)
    must_reject_parity("tie threshold check (N >= 113)", lambda: verify_parity_rows(parse_parity_text(load_raw("certs/WIN_gf2_8.txt"), 24)[2], 24, gf_target_triples(8, RECORDS[8][2]), threshold=113))

    # 10a. QASM corruption: replace first t gate with tdg
    q8 = load_raw("circuits/gf2_8_T113.qasm").replace("\nt q[", "\ntdg q[", 1)
    must_reject_parity("QASM t->tdg corruption (GF(2^8))", lambda: verify_qasm_circuit(q8, 8, RECORDS[8][2], 113, gf_target_triples(8, RECORDS[8][2]), sim_trials=1))

    # 10b. QASM corruption: drop a cz gate in GF(2^11)
    q11_lines = load_raw("circuits/gf2_11_T183.qasm").splitlines()
    idx_cz = next(i for i, ln in enumerate(q11_lines) if ln.startswith("cz "))
    q11_drop_cz = "\n".join(q11_lines[:idx_cz] + q11_lines[idx_cz + 1:])
    must_reject_parity("QASM dropped cz gate (GF(2^11))", lambda: verify_qasm_circuit(q11_drop_cz, 11, RECORDS[11][2], 183, gf_target_triples(11, RECORDS[11][2]), sim_trials=1))

    # 10c. QASM corruption: drop a cx uncompute gate in GF(2^12)
    q12_lines = load_raw("circuits/gf2_12_T195.qasm").splitlines()
    idx_cx = next(i for i, ln in enumerate(q12_lines) if ln.startswith("cx "))
    q12_drop_cx = "\n".join(q12_lines[:idx_cx] + q12_lines[idx_cx + 1:])
    must_reject_parity("QASM dropped cx gate (GF(2^12))", lambda: verify_qasm_circuit(q12_drop_cx, 12, RECORDS[12][2], 195, gf_target_triples(12, RECORDS[12][2]), sim_trials=1))

    # 10d. QASM corruption: drop first cx compute+uncompute pair around T gate in GF(2^13)
    q13_lines = load_raw("circuits/gf2_13_T221.qasm").splitlines()
    idx_t13 = next(i for i, ln in enumerate(q13_lines) if ln.startswith("t "))
    # Drop the cx immediately before and immediately after the first t gate
    q13_pair = "\n".join(q13_lines[:idx_t13 - 1] + [q13_lines[idx_t13]] + q13_lines[idx_t13 + 2:])
    must_reject_parity("QASM dropped cx pair around T (GF(2^13))", lambda: verify_qasm_circuit(q13_pair, 13, RECORDS[13][2], 221, gf_target_triples(13, RECORDS[13][2]), sim_trials=1))


def main() -> int:
    t_start = time.time()
    print("=== 1. Main GF(2^m) Parity Certificates & Executable OpenQASM 2.0 Circuits ===")
    for m in sorted(RECORDS):
        cert_rel, qasm_rel, poly, sota, _ = RECORDS[m]
        cert_path = os.path.join(HERE, cert_rel)
        N, n, rows = parse_parity_text(open(cert_path).read(), expected_n=3 * m)
        triples = gf_target_triples(m, poly)
        lin_rem, cz_pairs = verify_parity_rows(rows, n, triples, threshold=sota)
        check_z8_phase_functional(rows, lin_rem, cz_pairs, m, poly, samples=300)

        qasm_info = "phase-poly Z8 verified"
        if qasm_rel is not None:
            qasm_path = os.path.join(HERE, qasm_rel)
            counts = verify_qasm_circuit(
                open(qasm_path).read(), m, poly, N, triples, sim_trials=8
            )
            qasm_info = (
                f"QASM(T={counts['t']}, CX={counts['cx']}, CZ={counts['cz']}, "
                f"S/Sdg={counts['s']+counts['sdg']}, Z={counts['z']}, H={counts['h']}) "
                f"sim=8x2^{m} PASS"
            )
        print(
            f"PASS GF(2^{m:2d}) | N={N:4d} < SOTA {sota:4d} (margin -{sota-N:4d}) | "
            f"tensor+Z8(300) OK | {qasm_info}"
        )

    print("\n=== 2. Exact Optimality of F_2[x]/(x^2) & Base Component Certificates ===")
    verify_ring_x2_optimality(os.path.join(HERE, "certs/ring_x2_opt15.txt"))
    verify_base_components()

    print("\n=== 3. Planted Negative Controls (all must be REJECTED) ===")
    run_negative_controls()

    elapsed = time.time() - t_start
    print(f"\nVERIFY PASS: all 9 GF(2^m) records, 7 OpenQASM circuits, F_2[x]/(x^2)=15 optimality, and 13 negative controls verified in {elapsed:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
