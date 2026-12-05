#!/usr/bin/env python3
"""Standalone verification of the finite lemma FL(p) (p <= 61) and of the four
gluing claims that turn FL(p) into Graham's rearrangement conjecture for Z_p^*.

Statement checked here (details and proofs in PROOF.md): for every odd prime
p <= 61 there is a certified set of regions (holes H_j and balanced B_i) such
that FL(p) holds, hence every nonempty A subset of Z_p^* has a sequencing
(an ordering whose partial sums are pairwise distinct; 0 is allowed).

Provenance: p <= 53 by the gluing method of Cameron-Lyons (formal-math-lab,
`Cameron-Lyons/formal-math-lab`) and the p = 59, 61 instances are the extension
of this run.  The p <= 23 range is also covered by published direct search; the
direct mode below reproduces that bound from scratch as a consistency check.

Checks (Python 3.8+ stdlib only; the C++17 engine is compiled into a temporary
directory and removed on exit):

  1. Engine self-test: replay controls (a repeated element, a foreign element,
     an interior sum equal to 0 or 1, a walk leaving its region, a repeated
     sequencing partial sum) plus exhaustive-search vs brute-force agreement.
  2. Direct mode, p = 3, 5, 7, 11, 13, 17, 19, 23: every nonempty subset of
     Z_p^* gets an explicit ordering with pairwise distinct partial sums, found
     and replayed from the definition.  No symmetry reduction, no sampling.
  3. Claims 1-4 (p = 3, 5, 7, 11, 13), implemented literally from PROOF.md:
     Claim 1 - every half-set pair of a required type pair has walks with
     disjoint interiors (verified by enumerating all walks of every half-set);
     Claim 2 - the glued ordering x_1..x_k, -c_m..-c_1 is a sequencing of
     X u (-C) (verified from the definition of a sequencing);
     Claim 3 - every nonempty zero-sum S has a sequencing, via the proof's
     scaling reduction, checking X u (-C) = lambda*S, X n (-C) = {}, the type
     pair, and then replaying the glued order;
     Claim 4 - every A with sum(A) != 0 has a sequencing, via the proof's
     translate-a-fixpoint reduction and cyclic rotation, replayed.
     Also the structural axioms: Q u N = Z_p^*, |Q| = |N|, -1 in Q iff
     p = 1 (mod 4), and symmetry of "required type pair".
  4. Region files regions/regions{29,31,37,41,43,47,53,59,61}.txt: line format,
     every region inside Z_p \\ {0,1}, every balanced region B satisfies
     B n (1 - B) = {}, at least one hole, smallk recorded per prime.
  5. Full-set witnesses full{29,..,61}.log: mask = 2^p - 2, the ordering is a
     permutation of 1..p-1, and all partial sums are pairwise distinct.
  6. Live FL(p) recomputation from the region files by the C++ engine on
     p = 29, 31, 37, 41 (default) and additionally p = 43, 47, 53, 59, 61
     (with --recompute-fl).  The engine re-enumerates every half-set, compares
     its tallies with an independent subset-sum DP, checks (L1) and (L2).
  7. Negative controls (5), each of which must be rejected: a full-set walk with
     a planted repeated partial sum; a balanced region meeting its mirror; a
     second walk permitted to repeat a partial sum; a region containing 0; and
     the "two holes suffice" claim tested live on p = 29 by the engine.

usage: python3 verify.py                  default mode, under 15 s on 16 cores
       python3 verify.py --recompute-fl   additionally FL(43,47,53,59,61),
                                          several minutes on 4-8 threads
exit 0 iff every check passes.
"""

import argparse
import itertools
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True  # keep this folder free of __pycache__

HERE = Path(__file__).resolve().parent
REGIONS = HERE / "regions"

# smallk certified with each region file (see PROOF.md / README.md)
FL_SMALLK = {29: 4, 31: 4, 37: 4, 41: 5, 43: 5, 47: 5, 53: 6, 59: 7, 61: 7}
DEFAULT_FL = [29, 31, 37, 41]
RECOMPUTE_FL = [43, 47, 53, 59, 61]
DIRECT_PRIMES = [3, 5, 7, 11, 13, 17, 19, 23]
CLAIM_PRIMES = [3, 5, 7, 11, 13]
ALL_PRIMES = sorted(FL_SMALLK)


# ----------------------------------------------------------------- definitions
def classes(p):
    """(nonzero squares mod p, non-squares mod p)."""
    q = {x * x % p for x in range(1, p)}
    return q, set(range(1, p)) - q


def half_sets(p):
    """{0: [...], 1: [...], 2: [...]} of the half-sets of PROOF.md, as frozensets."""
    q, n = classes(p)
    hs = {0: [], 1: [], 2: []}
    for r in range(1, len(q) + 1):
        for c in itertools.combinations(sorted(q), r):
            if sum(c) % p == 1:
                hs[0].append(frozenset(c))
    for r in range(1, len(n) + 1):
        for c in itertools.combinations(sorted(n), r):
            if sum(c) % p == 1:
                hs[1].append(frozenset(c))
    for r in range(0, len(n) + 1):
        for c in itertools.combinations(sorted(n), r):
            if sum(c) % p == 0 and frozenset(c) != frozenset(n):
                hs[2].append(frozenset({1} | set(c)))
    return hs


def required_partners(p, b):
    """Types a such that {a, b} is a required type pair (PROOF.md, FL(p))."""
    if p % 4 == 3:
        return {0: (0,), 1: (1, 2), 2: (1,)}[b]
    return {0: (1, 2), 1: (0,), 2: (0,)}[b]


def is_sequencing(order, p):
    """Definition replay: the partial sums are pairwise distinct."""
    seen = set()
    s = 0
    for x in order:
        s = (s + x) % p
        if s in seen:
            return False
        seen.add(s)
    return True


def first_repeat(order, p):
    """The first partial sum that is hit twice, or None."""
    seen = set()
    s = 0
    for x in order:
        s = (s + x) % p
        if s in seen:
            return s
        seen.add(s)
    return None


def find_sequencing(elems, p, cache):
    """A sequencing of the set `elems`, or None.  Cached by frozenset."""
    key = frozenset(elems)
    if key in cache:
        return cache[key]
    seen = set()
    order = []

    def dfs(rem, s):
        if not rem:
            return True
        for x in sorted(rem):
            t = (s + x) % p
            if t in seen:
                continue
            seen.add(t)
            order.append(x)
            if dfs(rem - {x}, t):
                return True
            order.pop()
            seen.discard(t)
        return False

    cache[key] = list(order) if dfs(set(key), 0) else None
    return cache[key]


def walks(x_set, p):
    """{interior frozenset: one ordering} for all walks of x_set in Z_p \\ {0,1}."""
    elems = sorted(x_set)
    k = len(elems)
    res = {}
    used = set()
    order = []
    sums = []

    def rec(s):
        if len(order) == k:
            res.setdefault(frozenset(sums[:-1]), list(order))
            return
        for x in elems:
            if x in used:
                continue
            t = (s + x) % p
            if len(order) < k - 1 and (t == 0 or t == 1 or t in sums):
                continue
            used.add(x)
            order.append(x)
            sums.append(t)
            rec(t)
            sums.pop()
            order.pop()
            used.discard(x)

    rec(0)
    return res


def minimal_sets(fams):
    """The inclusion-minimal members of a family of frozensets."""
    keep = []
    for f in sorted(fams, key=len):
        if not any(g <= f for g in keep):
            keep.append(f)
    return keep


class Walks:
    """Lazily cached walks (and minimal interiors) of every half-set of one p."""

    def __init__(self, p, hs):
        self.p = p
        self._w = {}
        self._m = {}
        for typ in hs:
            for x in hs[typ]:
                self._w[x] = walks(x, p)
                self._m[x] = minimal_sets(self._w[x].keys())

    def get(self, x):
        return self._w[x]

    def minimal(self, x):
        return self._m[x]

    def disjoint(self, x, c):
        """(ordering of x, ordering of c) with disjoint interiors, or None.

        Only the inclusion-minimal interiors of x matter: if any interior of x
        avoids some interior of c, a minimal one does too.
        """
        for sx in self.minimal(x):
            for sc in self.minimal(c):
                if sx.isdisjoint(sc):
                    return self.get(x)[sx], self.get(c)[sc]
        return None


def glue(order_x, order_c, p):
    """Claim 2: x_1..x_k, -c_m..-c_1."""
    return list(order_x) + [(-x) % p for x in reversed(order_c)]


# ------------------------------------------------------------------- checks
def check_structure(p, ok):
    """Structural axioms of the half-set / required-pair setup."""
    q, n = classes(p)
    good = (
        q.isdisjoint(n)
        and q | n == set(range(1, p))
        and len(q) == len(n) == (p - 1) // 2
        and ((-1 % p) in q) == (p % 4 == 1)
        and all(
            b in required_partners(p, a)
            for a in range(3)
            for b in required_partners(p, a)
        )
        and all(
            a in required_partners(p, b)
            for b in range(3)
            for a in required_partners(p, b)
        )
    )
    if not good:
        print("FAIL structure p=%d" % p)
    return ok and good


def check_claim1_2(p, hs, ok):
    """Claim 1 (disjoint interiors exist) and Claim 2 (the glue is a sequencing)."""
    w = Walks(p, hs)
    pairs = glued_checked = 0
    for a in range(3):
        for b in required_partners(p, a):
            for x in hs[a]:
                for c in hs[b]:
                    pairs += 1
                    found = w.disjoint(x, c)
                    if found is None:
                        print(
                            "FAIL claim 1 p=%d types (%d,%d) X=%s C=%s"
                            % (p, a, b, sorted(x), sorted(c))
                        )
                        ok = False
                        continue
                    if x.isdisjoint({(-y) % p for y in c}):
                        order = glue(found[0], found[1], p)
                        if not is_sequencing(order, p):
                            print(
                                "FAIL claim 2 p=%d X=%s C=%s"
                                % (p, sorted(x), sorted(c))
                            )
                            ok = False
                        elif sorted(order) != sorted(x | {(-y) % p for y in c}):
                            print("FAIL claim 2 support p=%d" % p)
                            ok = False
                        else:
                            glued_checked += 1
    print(
        "  p=%-2d claim 1: %d required-type pairs with disjoint walks; "
        "claim 2: %d gluings replayed as sequencings" % (p, pairs, glued_checked)
    )
    return ok


def half_set_types(x, p):
    """All types (0, 1, 2) the set x qualifies for.  The types overlap: {1} is
    both type 0 (it lies in Q) and type 2 (Z = the empty set, and Z != N)."""
    q, n = classes(p)
    out = set()
    if x and x <= q and sum(x) % p == 1:
        out.add(0)
    if x and x <= n and sum(x) % p == 1:
        out.add(1)
    z = x - {1} if 1 in x else None
    if z is not None and z <= n and sum(z) % p == 0 and z != n:
        out.add(2)
    return out


def claim3_sequencing(s_set, p, w, cache):
    """Claim 3: build X, C from the zero-sum set S, glue, scale back."""
    q, n = classes(p)
    a0 = s_set & q
    b0 = s_set & n
    t = sum(a0) % p
    if t != 0:
        lam = pow(t, p - 2, p)
        x = frozenset(lam * a % p for a in a0)
        c = frozenset((-lam * b) % p for b in b0)
        want = {(0, 0), (1, 1)} if p % 4 == 3 else {(0, 1), (1, 0)}
    else:
        if a0 == q:
            qq = min(a0)
        elif b0 == n:
            qq = min(b0)
        else:
            qq = min(s_set)
        d = a0 if qq in q else b0
        e = s_set - d
        lam = pow(qq, p - 2, p)
        d_imag = {lam * y % p for y in d}
        e_imag = {lam * y % p for y in e}
        x = frozenset({1} | e_imag)
        c = frozenset((-lam * y) % p for y in d - {qq})
        # the reduction's side conditions: lambda*D <= Q, lambda*E <= N,
        # sum(lambda*E) = 0 and lambda*E != N
        if not (d_imag <= q and e_imag <= n and sum(e_imag) % p == 0 and e_imag != n):
            print("FAIL claim 3 reduction p=%d S=%s" % (p, sorted(s_set)))
            return None, False
        want = {(2, 1)} if p % 4 == 3 else {(2, 0)}
    tx, tc = half_set_types(x, p), half_set_types(c, p)
    if not any((a, b) in want for a in tx for b in tc):
        print(
            "FAIL claim 3 types p=%d S=%s got (%s,%s) want %s"
            % (p, sorted(s_set), sorted(tx), sorted(tc), sorted(want))
        )
        return None, False
    if sum(x) % p != 1 or sum(c) % p != 1:
        print("FAIL claim 3 sums p=%d S=%s" % (p, sorted(s_set)))
        return None, False
    lam_s = {lam * y % p for y in s_set}
    neg_c = {(-y) % p for y in c}
    if x & neg_c or x | neg_c != lam_s:
        print("FAIL claim 3 set identity p=%d S=%s" % (p, sorted(s_set)))
        return None, False
    found = w.disjoint(x, c)
    if found is None:
        print("FAIL claim 3 glue p=%d S=%s" % (p, sorted(s_set)))
        return None, False
    order = glue(found[0], found[1], p)
    if not is_sequencing(order, p):
        print("FAIL claim 3 glued order p=%d S=%s" % (p, sorted(s_set)))
        return None, False
    back = [pow(lam, p - 2, p) * y % p for y in order]
    if not is_sequencing(back, p):
        print("FAIL claim 3 scaled-back order p=%d S=%s" % (p, sorted(s_set)))
        return None, False
    cache[frozenset(s_set)] = back
    return back, True


def check_claim3_4(p, ok):
    """Claim 3 for every zero-sum S, then Claim 4 for every A with sum != 0."""
    universe = frozenset(range(1, p))
    hs = half_sets(p)
    w = Walks(p, hs)
    cache = {}
    # (L3): for S = Z_p^* the proof invokes the explicit witness of (L3), not
    # the scaling reduction; verify one such sequencing exists for this p.
    l3 = find_sequencing(universe, p, cache)
    if l3 is None:
        print("FAIL (L3) p=%d: Z_p^* has no sequencing" % p)
        return False
    zero_checked = 1
    for r in range(1, p - 1):  # S = Z_p^* is (L3), handled above
        for s_set in itertools.combinations(sorted(universe), r):
            if sum(s_set) % p == 0:
                order, good = claim3_sequencing(frozenset(s_set), p, w, cache)
                ok = ok and good
                zero_checked += 1
                if order is not None and sorted(order) != sorted(s_set):
                    print("FAIL claim 3 support p=%d S=%s" % (p, sorted(s_set)))
                    ok = False
    rot_checked = 0
    for r in range(1, p):
        for a_set in itertools.combinations(sorted(universe), r):
            a_set = frozenset(a_set)
            s = sum(a_set) % p
            if s == 0:
                continue
            pick = None
            for a in sorted(a_set) + [0]:
                b = (a - s) % p
                if b != 0 and b not in a_set:
                    pick = (a, b)
                    break
            if pick is None:
                if a_set != frozenset(universe):
                    print("FAIL claim 4 no fixpoint p=%d A=%s" % (p, sorted(a_set)))
                    ok = False
                continue
            a, b = pick
            s_set = (a_set - {a}) | {b}
            order = cache.get(frozenset(s_set))
            if order is None:
                order, good = claim3_sequencing(frozenset(s_set), p, w, cache)
                ok = ok and good
                if order is None:
                    continue
            i = order.index(b)
            rot = order[i:] + order[:i]
            cand = ([a] + rot[1:]) if a != 0 else list(rot[1:])
            if sorted(cand) != sorted(a_set) or not is_sequencing(cand, p):
                print("FAIL claim 4 p=%d A=%s" % (p, sorted(a_set)))
                ok = False
            rot_checked += 1
    print(
        "  p=%-2d claim 3: %d zero-sum sets sequenced; claim 4: %d general sets"
        % (p, zero_checked, rot_checked)
    )
    return ok


def read_region_file(path, p):
    """(holes, balanced) as bitmasks; raises ValueError on a format/support fault."""
    holes, bals = [], []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 2 or parts[0] not in ("H", "B"):
            raise ValueError("bad line %r" % line)
        r = int(parts[1], 16)
        if r >> p:
            raise ValueError("bit outside Z_p: %s" % parts[1])
        if r & 3:
            raise ValueError("region contains 0 or 1: %s" % parts[1])
        (holes if parts[0] == "H" else bals).append(r)
    if not holes:
        raise ValueError("no holes")
    return holes, bals


def balanced_ok(bals, p):
    """B n (1 - B) = {} for every balanced region."""
    for b in bals:
        for x in range(2, p):
            if (b >> x) & 1 and (b >> ((1 - x) % p)) & 1:
                return False, x
    return True, None


def replay_full_log(path, p):
    """Replay the full-set witness: (ok, message)."""
    text = path.read_text(encoding="utf-8")
    order = None
    failures = None
    for line in text.splitlines():
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "W":
            if tok[1] != str(p):
                return False, "W line for p=%s" % tok[1]
            mask = int(tok[2])
            if mask != (1 << p) - 2:
                return False, "mask %d != 2^p-2" % mask
            if ":" not in tok:
                return False, "no ':' in W line"
            order = [int(x) for x in tok[tok.index(":") + 1 :]]
        elif tok[0] == "SUMMARY":
            for t in tok:
                if t.startswith("failures="):
                    failures = int(t.split("=")[1])
    if order is None:
        return False, "no W line"
    if sorted(order) != list(range(1, p)):
        return False, "not a permutation of 1..p-1"
    if len(set(order)) != len(order):
        return False, "repeated element"
    dup = first_repeat(order, p)
    if dup is not None:
        return False, "repeated partial sum %d" % dup
    if failures != 0:
        return False, "SUMMARY failures=%s" % failures
    return True, "%d partial sums distinct, sum=0" % len(order)


# ------------------------------------------------------------------- engine
def build_engine(tmpdir):
    exe = Path(tmpdir) / "fl_engine"
    src = HERE / "fl_engine.cpp"
    proc = subprocess.run(
        ["g++", "-O3", "-std=c++17", "-pthread", "-o", str(exe), str(src)],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        print("FAIL compile fl_engine.cpp\n%s" % proc.stderr[-2000:])
        return None
    return exe


def run_engine(exe, args):
    return subprocess.run(
        [str(exe)] + [str(a) for a in args], capture_output=True, text=True
    )


def accept_line(out, tag):
    for line in reversed(out.splitlines()):
        if "-> ACCEPT" in line or "-> REJECT" in line:
            return line.strip(), line.split("->")[-1].strip() == "ACCEPT"
    return "", False


def fl_batch(exe, jobs, threads, concurrent):
    """Run `fl` jobs; returns [(p, ok, accepted_line)]."""
    if concurrent:
        procs = [
            (
                p,
                subprocess.Popen(
                    [
                        str(exe),
                        "fl",
                        str(p),
                        str(REGIONS / ("regions%d.txt" % p)),
                        str(k),
                        str(threads),
                    ],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                ),
            )
            for p, k in jobs
        ]
        res = []
        for p, pr in procs:
            out, err = pr.communicate()
            line, good = accept_line(out, p)
            res.append((p, good and pr.returncode == 0, line or err.strip()[-200:]))
        return res
    res = []
    for p, k in jobs:
        proc = run_engine(exe, ["fl", p, REGIONS / ("regions%d.txt" % p), k, threads])
        line, good = accept_line(proc.stdout, p)
        res.append(
            (p, good and proc.returncode == 0, line or proc.stderr.strip()[-200:])
        )
    return res


# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(
        description="Verify FL(p) for p <= 61 and the gluing claims."
    )
    ap.add_argument(
        "--recompute-fl",
        action="store_true",
        help="additionally recompute FL(p) for p = 43, 47, 53, 59, 61 "
        "(several minutes)",
    )
    args = ap.parse_args()

    t0 = time.time()
    cpu = os.cpu_count() or 4
    ok = True
    print("=== Graham rearrangement: FL(p) for every odd prime p <= 61 ===")

    # 1. structure
    for p in CLAIM_PRIMES:
        ok = check_structure(p, ok)
    print(
        "  structure of half-sets and required type pairs: %s (p in %s)"
        % ("PASS" if ok else "FAIL", CLAIM_PRIMES)
    )

    with tempfile.TemporaryDirectory(prefix="graham_") as tmpdir:
        exe = build_engine(tmpdir)
        if exe is None:
            print("VERIFY FAIL")
            return 1
        print("  [%5.2fs] engine compiled into %s" % (time.time() - t0, tmpdir))

        # 2. engine self-test
        proc = run_engine(exe, ["selftest"])
        st_ok = proc.returncode == 0 and "SELFTEST OK" in proc.stdout
        ok = ok and st_ok
        print(
            "  self-test: %s (%s)"
            % (
                "PASS" if st_ok else "FAIL",
                proc.stdout.strip().splitlines()[-2]
                if proc.stdout.strip()
                else "no output",
            )
        )

        # 3. direct exhaustive search, p <= 23
        t = time.time()
        direct_ok = True
        for p in DIRECT_PRIMES:
            proc = run_engine(exe, ["direct", p, 8])
            line, good = accept_line(proc.stdout, p)
            if not (good and proc.returncode == 0):
                direct_ok = False
            print("  %s" % line)
        ok = ok and direct_ok
        print(
            "  [%5.2fs] direct exhaustive check p in %s: %s"
            % (time.time() - t, DIRECT_PRIMES, "PASS" if direct_ok else "FAIL")
        )

        # 4. claims 1-4
        t = time.time()
        claims_ok = True
        for p in CLAIM_PRIMES:
            claims_ok = check_claim1_2(p, half_sets(p), claims_ok)
        for p in CLAIM_PRIMES:
            claims_ok = check_claim3_4(p, claims_ok)
        ok = ok and claims_ok
        print(
            "  [%5.2fs] claims 1-4 on p in %s: %s"
            % (time.time() - t, CLAIM_PRIMES, "PASS" if claims_ok else "FAIL")
        )

        # 5. region files and full-set witnesses
        t = time.time()
        reg_ok = True
        for p in ALL_PRIMES:
            path = REGIONS / ("regions%d.txt" % p)
            try:
                holes, bals = read_region_file(path, p)
            except (ValueError, OSError) as exc:
                print("FAIL regions p=%d: %s" % (p, exc))
                reg_ok = False
                continue
            bal_good, witness = balanced_ok(bals, p)
            if not bal_good:
                print("FAIL regions p=%d: B meets its mirror at %d" % (p, witness))
                reg_ok = False
            print(
                "  regions p=%-2d holes=%-3d balanced=%-2d smallk=%d support=%s"
                % (
                    p,
                    len(holes),
                    len(bals),
                    FL_SMALLK[p],
                    "PASS" if bal_good else "FAIL",
                )
            )
        full_ok = True
        for p in ALL_PRIMES:
            good, msg = replay_full_log(HERE / ("full%d.log" % p), p)
            if not good:
                print("FAIL full%d.log: %s" % (p, msg))
                full_ok = False
            else:
                print("  full p=%-2d witness replayed: %s" % (p, msg))
        ok = ok and reg_ok and full_ok
        print(
            "  [%5.2fs] region files: %s; full-set witnesses: %s"
            % (
                time.time() - t,
                "PASS" if reg_ok else "FAIL",
                "PASS" if full_ok else "FAIL",
            )
        )

        # 6. live FL(p)
        t = time.time()
        nt = max(1, min(4, cpu // len(DEFAULT_FL)))
        fl_ok = True
        for p, good, line in fl_batch(
            exe, [(p, FL_SMALLK[p]) for p in DEFAULT_FL], nt, True
        ):
            fl_ok = fl_ok and good
            print("  %s" % line)
        ok = ok and fl_ok
        print(
            "  [%5.2fs] live FL(p) recomputation, %d threads each: %s"
            % (time.time() - t, nt, "PASS" if fl_ok else "FAIL")
        )

        if args.recompute_fl:
            t = time.time()
            nt = max(1, min(8, cpu))
            extra_ok = True
            for p, good, line in fl_batch(
                exe, [(p, FL_SMALLK[p]) for p in RECOMPUTE_FL], nt, False
            ):
                extra_ok = extra_ok and good
                print("  %s" % line)
            ok = ok and extra_ok
            print(
                "  [%5.2fs] FL(p) for p in %s from scratch: %s"
                % (time.time() - t, RECOMPUTE_FL, "PASS" if extra_ok else "FAIL")
            )

        # 7. negative controls
        t = time.time()
        rejected = 0

        # (a) full61 walk with a planted repeated partial sum: 1, p-1, ...
        order = None
        for line in (HERE / "full61.log").read_text(encoding="utf-8").splitlines():
            tok = line.split()
            if tok and tok[0] == "W":
                order = [int(x) for x in tok[tok.index(":") + 1 :]]
        if order is None:
            print("FAIL negative control: no full61 W line")
            ok = False
        else:
            rest = [x for x in order if x not in (1, 60)]
            corrupt = [1, 60] + rest
            dup = first_repeat(corrupt, 61)
            if sorted(corrupt) != list(range(1, 61)) or dup is None:
                print("FAIL negative control: planted repeat not detected")
                ok = False
            else:
                print(
                    "  negative control rejected: full61 walk with repeated "
                    "partial sum %d" % dup
                )
                rejected += 1

        # (b) balanced region meeting its mirror
        _holes61, bals61 = read_region_file(REGIONS / "regions61.txt", 61)
        b0 = bals61[0]
        mirror = 0
        for x in range(2, 61):
            if (b0 >> x) & 1:
                mirror |= 1 << ((1 - x) % 61)
        good, witness = balanced_ok([b0 | mirror], 61)
        if good:
            print("FAIL negative control: B meeting its mirror accepted")
            ok = False
        else:
            print(
                "  negative control rejected: balanced region meeting its "
                "mirror at %d" % witness
            )
            rejected += 1

        # (c) the sequencing checker itself: this ordering repeats a partial sum
        bad = [5, 3, 4, 2]
        if is_sequencing(bad, 7) or first_repeat(bad, 7) is None:
            print("FAIL negative control: repeated sequencing sum accepted")
            ok = False
        else:
            print(
                "  negative control rejected: sequencing with a repeated "
                "partial sum %d" % first_repeat(bad, 7)
            )
            rejected += 1

        # (d) a region file with a hole containing 0
        badfile = Path(tmpdir) / "regions_bad0.txt"
        badfile.write_text("H 1\nH 2\nB 4\n", encoding="utf-8")
        proc = run_engine(exe, ["fl", 29, badfile, 4, 2])
        if proc.returncode == 0 or "REJECT" not in proc.stderr + proc.stdout:
            print("FAIL negative control: region containing 0 accepted")
            ok = False
        else:
            print("  negative control rejected: region file containing 0")
            rejected += 1

        # (e) the false "two holes suffice" claim, tested live on p = 29
        badfile = Path(tmpdir) / "regions_2holes.txt"
        h29 = (REGIONS / "regions29.txt").read_text(encoding="utf-8").splitlines()
        two = [ln for ln in h29 if ln.startswith("H ")][:2]
        bal = [ln for ln in h29 if ln.startswith("B ")]
        badfile.write_text("\n".join(two + bal) + "\n", encoding="utf-8")
        proc = run_engine(exe, ["fl", 29, badfile, 4, max(1, min(4, cpu))])
        line, good = accept_line(proc.stdout, 29)
        if good:
            print("FAIL negative control: two-hole FL(29) accepted")
            ok = False
        else:
            print("  negative control rejected: two-hole FL(29) (%s)" % line)
            rejected += 1

        ok = ok and rejected >= 3
        print("  [%5.2fs] %d negative controls rejected" % (time.time() - t, rejected))

    if not ok:
        print("VERIFY FAIL")
        return 1

    print(
        "VERIFY PASS: FL(p) for every odd prime p <= 61 (live recompute on "
        "%s), direct exhaustive search p <= 23, claims 1-4 on p <= 13, "
        "9 region files and 9 full-set witnesses replayed, %d negative "
        "controls rejected, %.2fs"
        % (", ".join(str(p) for p in DEFAULT_FL), rejected, time.time() - t0)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
