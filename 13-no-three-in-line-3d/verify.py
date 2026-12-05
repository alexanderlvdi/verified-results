#!/usr/bin/env python3
"""Standalone verification of no-three-in-line point sets in {0..n-1}^3.

For each n the file best_n<n>.txt lists one grid point per line as three
decimal integers x y z.  A valid witness has the claimed number of points,
all coordinates in 0..n-1, no repeated point, and no three distinct points
on a common line.

Checks (stdlib only, relative paths only, exact integer arithmetic):
  * every row is exactly three integer tokens, each coordinate in 0..n-1;
  * the point count equals the claimed size (194, 222, 248, 278, 308, 344,
    380, 452 for n = 12, 13, 14, 15, 16, 17, 18, 20);
  * all points are distinct;
  * no three points are collinear.  Method: from each point, bucket the other
    points by their GCD-normalised, sign-canonicalised direction; a repeated
    bucket is a collinear triple.  O(m^2) per cube, exact integers;
  * negative controls (6) built from the n=12 witness: an appended collinear
    third point, a coordinate shifted to n (out of range), a coordinate
    shifted to -1, a duplicated point, a row with two tokens, and a dropped
    row with the claimed count kept.  Each must be rejected.

These are lower-bound witnesses only.  No optimality is claimed; the
elementary upper bound is 2n^2.

usage: python3 verify.py   (exit 0 iff every check passes)
"""

import sys
from math import gcd
from pathlib import Path

sys.dont_write_bytecode = True  # keep this folder free of __pycache__

HERE = Path(__file__).resolve().parent

# n -> (file, claimed number of points)
CUBES = [
    (12, "best_n12.txt", 194),
    (13, "best_n13.txt", 222),
    (14, "best_n14.txt", 248),
    (15, "best_n15.txt", 278),
    (16, "best_n16.txt", 308),
    (17, "best_n17.txt", 344),
    (18, "best_n18.txt", 380),
    (20, "best_n20.txt", 452),
]


def check_cube(n, text, expected):
    """Return (points, errors).  Empty errors means a valid witness."""
    errs = []
    points = []
    for lineno, line in enumerate(text.splitlines(), 1):
        toks = line.split()
        if len(toks) != 3:
            errs.append("line %d: %d tokens, expected 3" % (lineno, len(toks)))
            continue
        try:
            p = tuple(int(t) for t in toks)
        except ValueError:
            errs.append("line %d: non-integer token" % lineno)
            continue
        if any(c < 0 or c >= n for c in p):
            errs.append("line %d: point %s outside {0..%d}^3" % (lineno, p, n - 1))
            continue
        points.append(p)
    if len(points) != expected:
        errs.append("point count %d != %d" % (len(points), expected))
    distinct = len(set(points)) == len(points)
    if not distinct:
        errs.append(
            "duplicate points (%d rows, %d distinct)" % (len(points), len(set(points)))
        )
    if not errs:
        triple = collinear_triple(points)
        if triple is not None:
            i, j, k = triple
            errs.append("collinear triple %s %s %s" % (points[i], points[j], points[k]))
    return points, errs


def collinear_triple(points):
    """Return one collinear triple of indices, or None if there is none.

    Only pairs i < j are enumerated: if i < j < k is collinear, the two
    directions i->j and i->k coincide after normalisation, so the triple is
    found at its lowest-index point.
    """
    m = len(points)
    gcd_ = gcd
    for i in range(m - 2):
        x, y, z = points[i]
        seen = {}
        for j in range(i + 1, m):
            a, b, c = points[j]
            dx, dy, dz = a - x, b - y, c - z
            g = gcd_(gcd_(dx, dy), dz)
            if g != 1:
                dx //= g
                dy //= g
                dz //= g
            # canonical sign: first nonzero component positive
            if dx < 0 or (dx == 0 and (dy < 0 or (dy == 0 and dz < 0))):
                dx, dy, dz = -dx, -dy, -dz
            key = (dx, dy, dz)
            hit = seen.get(key)
            if hit is not None:
                return i, hit, j
            seen[key] = j
    return None


def negative_controls(base_points, n, text):
    """Yield (name, text, expected_count) for each planted corruption."""
    lines = text.splitlines()
    yield ("dropped row, count kept", "\n".join(lines[1:]), len(base_points))

    # A point on the line through two witness points, inside the grid and not
    # already in the set: extend one pair by one step past its second point.
    extra = None
    for a, b in zip(base_points, base_points[1:]):
        r = tuple(2 * b[i] - a[i] for i in range(3))
        if all(0 <= c < n for c in r) and r not in base_points:
            extra = r
            break
    if extra is not None:
        yield (
            "appended collinear third point %s" % (extra,),
            text.rstrip("\n") + "\n%d %d %d\n" % extra,
            len(base_points) + 1,
        )

    toks = lines[0].split()
    bad = list(toks)
    bad[0] = str(n)
    yield (
        "coordinate equal to n",
        "\n".join([" ".join(bad)] + lines[1:]),
        len(base_points),
    )

    bad = list(toks)
    bad[2] = "-1"
    yield (
        "coordinate equal to -1",
        "\n".join([" ".join(bad)] + lines[1:]),
        len(base_points),
    )

    dup = list(lines)
    dup[-1] = lines[0]
    yield ("duplicated point", "\n".join(dup), len(base_points))

    bad = list(toks)
    bad.pop()
    yield (
        "row with two tokens",
        "\n".join([" ".join(bad)] + lines[1:]),
        len(base_points),
    )


def main():
    print("=== No-three-in-line sets in {0..n-1}^3 ===")
    ok = True
    data = {}
    total_pairs = 0

    for n, fname, expected in CUBES:
        text = (HERE / fname).read_text(encoding="utf-8")
        points, errs = check_cube(n, text, expected)
        if errs:
            print("FAIL n=%-2d %-12s %s" % (n, fname, errs[0]))
            ok = False
            continue
        data[fname] = (n, points, text)
        pairs = len(points) * (len(points) - 1) // 2
        total_pairs += pairs
        print(
            "PASS n=%-2d points=%-3d pairs=%-6d upper_bound_2n^2=%-3d "
            "distinct=True collinear_triples=0" % (n, len(points), pairs, 2 * n * n)
        )

    rejected = 0
    if "best_n12.txt" in data:
        n, points, text = data["best_n12.txt"]
        for name, ctext, ccount in negative_controls(points, n, text):
            _, errs = check_cube(n, ctext, ccount)
            if errs:
                rejected += 1
                print("  negative control rejected: %-40s (%s)" % (name, errs[0][:58]))
            else:
                print("FAIL negative control accepted: %s" % name)
                ok = False
    else:
        ok = False

    if not ok:
        print("VERIFY FAIL")
        return 1

    sizes = ", ".join("%d@%d" % (size, n) for n, _, size in CUBES)
    print(
        "VERIFY PASS: 8 no-three-in-line witnesses (%s), %d direction pairs, "
        "%d negative controls rejected" % (sizes, total_pairs, rejected)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
