#!/usr/bin/env python3
"""Standalone verification of two non-mid-point reducible lifting sets.

These are NOT 3-AP-free sets.  They satisfy the weaker reducibility property of
Elsholtz-Proske-Sauermann (arXiv:2401.12802, Def. 2.3 / Prop. 2.4): a set S in F_p^d is
*reducible* if it can be emptied by repeatedly deleting a point that is not the midpoint of two
remaining points.  Prop. 2.4 turns such a set into 3-AP-free sets in F_p^n for every n, giving
r_3(F_p^n) >= |S|^(n/d - o(n)); the rate is |S|^(1/d).

Objects:
  object-d3-86-w.txt  86 points in F_7^3,  rate 86^(1/3) = 4.414005   (F_7^3, arXiv:2611.40206
                      local baseline 86)
  p11d2_44_w.txt      44 points in F_11^2, rate 44^(1/2) = 6.633250   (F_11^2, local baseline 40;
                      the 264-point F_11^3 object is only its product with a 6-point set and has
                      a lower rate 6.415069, so it is deliberately not included here)

File format: one point per line, d coordinates in 0..p-1 followed by one non-negative integer weight.

Checks (Python 3.8+ stdlib only, exact integer arithmetic; no division by 2 anywhere):
  1. Format: exactly d coordinates in range, one integer weight, all points distinct, count exact.
  2. Weight certificate: for every unordered pair x != z in S whose midpoint y = (x+z)/2 mod p is
     also in S, the exact integers satisfy 2*w(y) < w(x) + w(z).  (Midpoints are computed as
     y = (p+1)/2 * (x+z) mod p.)
  3. Weight-free greedy peel: repeatedly delete one non-mid-point of the current set until the set
     is empty.  This is the definition of reducibility itself, independent of the weights.
  4. Replay: the removal order found in (3) is re-validated point by point against the remaining
     set, using brute force over unordered pairs.
  5. Rate: the exact 6-decimal value of |S|^(1/d) is 4.414005 (86) and 6.633250 (44), decided by
     integer bracketing (2m-1)^d <= |S|*2^d*10^(6d) < (2m+1)^d with m = 4414005 / 6633250.
  6. Negative controls (5): a duplicated point, a coordinate equal to p, a weight swap on one
     contained progression, all weights made equal, and the full group F_7^3 (not reducible).

usage: python3 verify.py   (exit 0 iff every check passes)
"""

from itertools import combinations
from pathlib import Path
import sys

sys.dont_write_bytecode = True  # keep this folder free of __pycache__

HERE = Path(__file__).resolve().parent

# file name -> (p, d, expected size, expected 6-decimal rate)
OBJECTS = [
    ("object-d3-86-w.txt", 7, 3, 86, 4414005),
    ("p11d2_44_w.txt", 11, 2, 44, 6633250),
]


def parse(path, p, d):
    """Return (points, weights) or raise ValueError with a readable message."""
    pts, wts = [], {}
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        toks = line.split()
        if not toks or toks[0].startswith("#"):
            continue
        if len(toks) != d + 1:
            raise ValueError(
                "line %d: expected %d coordinates and 1 weight, got %d tokens"
                % (n, d, len(toks))
            )
        try:
            q = tuple(int(v) for v in toks[:d])
            w = int(toks[d])
        except ValueError:
            raise ValueError("line %d: non-integer token" % n)
        if any(c < 0 or c >= p for c in q):
            raise ValueError("line %d: coordinate outside 0..%d" % (n, p - 1))
        pts.append(q)
        wts[q] = w
    return pts, wts


def midpoint(x, z, p):
    """y with 2y = x + z in F_p^d (p odd); no division by 2."""
    inv2 = (p + 1) // 2
    return tuple(((a + c) % p) * inv2 % p for a, c in zip(x, z))


def contained_progressions(points, p):
    """Yield (x, y, z) with x < z, y the midpoint, for every 3-AP inside the sorted point set."""
    S = sorted(points)
    member = set(S)
    out = []
    for x, z in combinations(S, 2):
        y = midpoint(x, z, p)
        if y in member:
            out.append((x, y, z))
    return out


def is_midpoint(y, cur, p):
    """True iff y = (x+z)/2 for two distinct points x, z of cur."""
    for x in cur:
        if x == y:
            continue
        z = tuple((2 * b - a) % p for a, b in zip(x, y))
        if z != x and z in cur:
            return True
    return False


def peel_to_empty(points, p):
    """Return a full removal order, or (None, stuck_core) if no non-mid-point remains."""
    cur = set(points)
    order = []
    while cur:
        y = next((q for q in sorted(cur) if not is_midpoint(q, cur, p)), None)
        if y is None:
            return None, cur
        order.append(y)
        cur.remove(y)
    return order, set()


def check(p, d, points, weights, expect_size):
    """Return a list of failure strings.  Empty list = pass."""
    errs = []
    S = set(points)
    if len(S) != len(points):
        errs.append("duplicate points (%d lines, %d distinct)" % (len(points), len(S)))
        return errs
    if len(S) != expect_size:
        errs.append("size %d != %d" % (len(S), expect_size))
        return errs
    if not all(isinstance(w, int) and w >= 0 for w in weights.values()):
        errs.append("weights must be non-negative integers")
        return errs

    progs = contained_progressions(points, p)
    for x, y, z in progs:
        if not (2 * weights[y] < weights[x] + weights[z]):
            errs.append(
                "weight clause fails on progression %s,%s,%s: %d,%d,%d"
                % (x, y, z, weights[x], weights[y], weights[z])
            )
            return errs

    order, stuck = peel_to_empty(points, p)
    if order is None:
        errs.append("not reducible: stuck core of %d points" % len(stuck))
        return errs

    rem = set(points)
    for y in order:
        for x, z in combinations(sorted(rem), 2):
            if midpoint(x, z, p) == y:
                errs.append("replay: %s is a midpoint of %s, %s" % (y, x, z))
                return errs
        rem.remove(y)
    if rem:
        errs.append("replay left %d points" % len(rem))
    return errs


def rate_6dp(size, d, expected):
    """True iff the nearest 6-decimal value of size^(1/d) is expected/1e6, by exact integers."""
    scaled = size * (2**d) * (10 ** (6 * d))
    m = 2 * expected
    return (m - 1) ** d <= scaled < (m + 1) ** d


def main():
    print("=== Non-mid-point reducible lifting sets in F_p^d ===")
    ok = True
    data = {}

    for fname, p, d, size, rate in OBJECTS:
        try:
            pts, wts = parse(HERE / fname, p, d)
        except ValueError as exc:
            print("FAIL %-18s %s" % (fname, exc))
            ok = False
            continue
        data[fname] = (p, d, pts, wts)
        errs = check(p, d, pts, wts, size)
        if errs:
            print("FAIL %-18s p=%d d=%d %s" % (fname, p, d, errs[0]))
            ok = False
            continue
        if not rate_6dp(size, d, rate):
            print("FAIL %-18s rate %d^(1/%d) is not %d/1e6" % (fname, size, d, rate))
            ok = False
            continue
        progs = contained_progressions(pts, p)
        print(
            "PASS %-18s p=%-2d d=%d size=%-3d contained 3-APs=%-4d 3AP-free=False "
            "reducible=True rate=%d.%06d"
            % (fname, p, d, size, len(progs), rate // 10**6, rate % 10**6)
        )

    # Negative controls on the F_7^3 object.
    fname, p, d, size, _ = OBJECTS[0]
    rejected = 0
    if fname in data:
        _, _, pts, wts = data[fname]
        progs = contained_progressions(pts, p)
        lines = (HERE / fname).read_text(encoding="utf-8").splitlines()

        # Format-level controls: parse() must raise.
        fmt = []
        bad = lines[0].split()
        bad[0] = str(p)
        fmt.append(("coordinate equal to p", "\n".join([ " ".join(bad)] + lines[1:])))
        bad = lines[0].split()
        bad[-1] = "w"
        fmt.append(("non-integer weight", "\n".join([" ".join(bad)] + lines[1:])))
        bad = lines[0].split()
        bad.pop()
        fmt.append(("missing weight token", "\n".join([" ".join(bad)] + lines[1:])))
        for name, text in fmt:
            tmp = HERE / ".control_tmp.txt"
            tmp.write_text(text, encoding="utf-8")
            try:
                parse(tmp, p, d)
            except ValueError as exc:
                rejected += 1
                print("  negative control rejected: %-24s (%s)" % (name, str(exc)[:62]))
            else:
                print("FAIL negative control accepted: %s" % name)
                ok = False
            finally:
                tmp.unlink()

        # Semantic controls: check() must fail.
        controls = [("duplicate point", pts + [pts[0]], dict(wts))]
        x, y, z = next((a, b, c) for a, b, c in progs if wts[a] != wts[c])
        w2 = dict(wts)
        w2[y], w2[z] = wts[z], wts[y]  # midpoint gets the heavier endpoint's weight
        controls.append(("weight swap on one 3-AP", list(pts), w2))
        controls.append(("all weights equal", list(pts), {q: 1 for q in pts}))
        for name, cpts, cwts in controls:
            errs = check(p, d, cpts, cwts, len(cpts))
            if not errs:
                print("FAIL negative control accepted: %s" % name)
                ok = False
            else:
                rejected += 1
                print("  negative control rejected: %-24s (%s)" % (name, errs[0][:62]))

        # Weight-free control: the full group has no non-mid-point, so the peel must get stuck
        # even though no weight is involved.
        full = [(a, b, c) for a in range(p) for b in range(p) for c in range(p)]
        order, stuck = peel_to_empty(full, p)
        if order is None:
            rejected += 1
            print("  negative control rejected: %-24s (peel stuck with %d points)"
                  % ("full group F_7^3 (no weights)", len(stuck)))
        else:
            print("FAIL negative control accepted: full group F_7^3")
            ok = False

    if not ok:
        print("VERIFY FAIL")
        return 1

    print(
        "VERIFY PASS: 2 reducible lifting sets (86 in F_7^3, 44 in F_11^2), rates 4.414005 and "
        "6.633250, %d negative controls rejected" % rejected
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
