#!/usr/bin/env python3
"""Standalone verification of seven explicit van der Waerden lower bounds W(r,3) > N.

Convention: W(r,3) > N means there is a colouring c: {1..N} -> {1..r} with no monochromatic
3-term arithmetic progression, i.e. no a, d >= 1 with a + 2d <= N and
c(a) = c(a+d) = c(a+2d).  (This matches arXiv:2611.41715 Sec. 6.)

Witnesses (exact best colourings merged from two search rounds):
  W13_3_n2393.txt  W(13,3) > 2393
  W14_3_n2716.txt  W(14,3) > 2716
  W15_3_n2960.txt  W(15,3) > 2960
  W16_3_n3798.txt  W(16,3) > 3798
  W17_3_n4040.txt  W(17,3) > 4040
  W19_3_n7071.txt  W(19,3) > 7071
  W20_3_n7318.txt  W(20,3) > 7318

Checks (Python 3.8+ stdlib only):
  1. Each file holds exactly N decimal tokens, every label in 1..r, every colour in 1..r used.
  2. No monochromatic 3-AP: per colour, one big-integer bitset M of positions and
     M & (M>>d) & (M>>2d) == 0 for every d >= 1 (this covers every (a, a+d, a+2d) with a+2d <= N
     in one pass, and is fast enough for N = 7318).
  3. Exact baseline W(2,3) = 9: all 2^9 two-colourings of [1,9] contain a monochromatic 3-AP,
     while [1,8] admits one with none.
  4. Negative controls (5): a single recoloured cell that completes a 3-AP, a truncated file, a
     label above r, a token that is not an integer, and a planted AP at the two ends.

usage: python3 verify.py   (exit 0 iff every check passes)
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True  # keep this folder free of __pycache__

HERE = Path(__file__).resolve().parent

# file name -> (r, N)
WITNESSES = [
    ("W13_3_n2393.txt", 13, 2393),
    ("W14_3_n2716.txt", 14, 2716),
    ("W15_3_n2960.txt", 15, 2960),
    ("W16_3_n3798.txt", 16, 3798),
    ("W17_3_n4040.txt", 17, 4040),
    ("W19_3_n7071.txt", 19, 7071),
    ("W20_3_n7318.txt", 20, 7318),
]


def parse(text):
    """Split on whitespace; return the raw token list."""
    return text.split()


def no_mono_ap(colours, r, n):
    """First monochromatic 3-AP (a, d, colour) found, or None.  Bitset per colour."""
    masks = [0] * (r + 1)
    for pos, c in enumerate(colours, 1):
        masks[c] |= 1 << pos
    for d in range(1, (n - 1) // 2 + 1):
        for c in range(1, r + 1):
            m = masks[c]
            if m & (m >> d) & (m >> (2 * d)):
                low = m & (m >> d) & (m >> (2 * d))
                a = (low & -low).bit_length() - 1
                return (a, d, c)
    return None


def check_colouring(text, r, n):
    """Return (ok, message, colours) for a colouring given as file text."""
    toks = parse(text)
    if len(toks) != n:
        return False, "length %d != %d" % (len(toks), n), None
    colours = [0] * (n + 1)
    for i, t in enumerate(toks, 1):
        try:
            v = int(t)
        except ValueError:
            return False, "non-integer token at %d" % i, None
        if not 1 <= v <= r:
            return False, "label %s at position %d not in 1..%d" % (t, i, r), None
        colours[i] = v
    used = sorted(set(colours[1:]))
    if used != list(range(1, r + 1)):
        return False, "colours used %s != 1..%d" % (used, r), None
    bad = no_mono_ap(colours[1:], r, n)
    if bad is not None:
        a, d, c = bad
        return (
            False,
            "monochromatic 3-AP (%d, %d, %d) in colour %d" % (a, a + d, a + 2 * d, c),
            None,
        )
    return True, "0 monochromatic 3-APs, colours used=%d" % len(used), colours


def has_mono_ap(colours, r, n):
    return no_mono_ap(colours, r, n) is not None


def w2_3_baseline():
    """Return (ok, message): W(2,3) = 9 exactly, by exhaustive 2^9 enumeration."""
    n = 9
    for mask in range(1 << n):
        c = [1 + ((mask >> i) & 1) for i in range(n)]
        if not has_mono_ap(c, 2, n):
            return (
                False,
                "2-colouring of [1,%d] without a mono 3-AP exists (mask %d)"
                % (n, mask),
            )
    found = None
    for mask in range(1 << 8):
        c = [1 + ((mask >> i) & 1) for i in range(8)]
        if not has_mono_ap(c, 2, 8):
            found = mask
            break
    if found is None:
        return False, "[1,8] has no valid 2-colouring (W(2,3) would be <= 8)"
    return True, "all 512 colourings of [1,9] fail, [1,8] has one (mask %d)" % found


def main():
    print("=== van der Waerden W(r,3): seven explicit lower bounds ===")
    ok = True
    loaded = {}

    for fname, r, n in WITNESSES:
        text = (HERE / fname).read_text(encoding="utf-8")
        good, msg, colours = check_colouring(text, r, n)
        if good:
            loaded[fname] = (r, n, text)
            print(
                "PASS %-18s r=%-2d N=%-5d %s => W(%d,3) > %d" % (fname, r, n, msg, r, n)
            )
        else:
            print("FAIL %-18s r=%-2d N=%-5d %s" % (fname, r, n, msg))
            ok = False

    base_ok, base_msg = w2_3_baseline()
    print("baseline W(2,3) = 9: %s (%s)" % ("PASS" if base_ok else "FAIL", base_msg))
    ok = ok and base_ok

    # Negative controls.
    fname = "W13_3_n2393.txt"
    r, n = 13, 2393
    toks = loaded[fname][2].split() if fname in loaded else None
    controls = []
    if toks:
        toks = list(toks)
        d = (n - 1) // 2  # 1 + 2d = n, so (1, 1+d, n) is a 3-AP
        bad = list(toks)
        bad[d] = bad[0]  # recolour the midpoint to the colour of position 1
        controls.append(("single cell completes a 3-AP", " ".join(bad)))
        controls.append(("truncated by one token", " ".join(toks[:-1])))
        bad = list(toks)
        bad[0] = str(r + 1)
        controls.append(("label r+1", " ".join(bad)))
        bad = list(toks)
        bad[5] = "x"
        controls.append(("non-integer token", " ".join(bad)))
        bad = list(toks)
        bad[n - 1] = toks[0]
        controls.append(("planted AP at both ends", " ".join(bad)))

    rejected = 0
    for name, text in controls:
        good, msg, _ = check_colouring(text, r, n)
        if good:
            print("FAIL negative control accepted: %s" % name)
            ok = False
        else:
            rejected += 1
            print("  negative control rejected: %-32s (%s)" % (name, msg))

    if not ok:
        print("VERIFY FAIL")
        return 1

    print(
        "VERIFY PASS: 7 colourings valid (r=13,14,15,16,17,19,20), W(2,3)=9 baseline, "
        "%d negative controls rejected" % rejected
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
