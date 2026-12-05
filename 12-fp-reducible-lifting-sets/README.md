# 12 — Non-Mid-Point Reducible Lifting Sets: `F_7³ = 86`, `F_11² = 44`

## What these objects are — and are not

**They are not 3-AP-free sets.** Both files contain three-term progressions: 745 of them in the
86-point set, 277 in the 44-point set. Anyone recording these as "progression-free" is misreading
the object.

What they satisfy is **reducibility** in the sense of Elsholtz–Proske–Sauermann
([arXiv:2401.12802](https://arxiv.org/abs/2401.12802), Def. 2.3): a set `S ⊂ F_p^d` is reducible
if it can be emptied by repeatedly deleting a point that is **not the midpoint of two remaining
points**. The 3-AP-free sets are a special case; reducible sets are much larger.

The payoff is Prop. 2.4 of the same paper: a reducible set of size `s` in `F_p^d` lifts to
3-AP-free sets in `F_p^n` for every `n`, of size `s^(n/d − O(log n))`. So the asymptotic lower bound
for `r_3(F_p^n)` is governed by the rate `s^(1/d)` — the geometric mean of the set size per
dimension — not by any finite-dimension 3-AP-free count.

| File | Group | Size `s` | Rate `s^(1/d)` | Contained 3-APs | Local baseline |
|---|---|---|---|---|---|
| `object-d3-86-w.txt` | `F_7³` | **86** | **4.414005** | 745 | 86 (no gain; this is a seed set) |
| `p11d2_44_w.txt` | `F_11²` | **44** | **6.633250** | 277 | 40 |

`44^(1/2) = 6.6332` exceeds every published rate for `r_3(F_11^n)` found in the source audit:
`6.105` from Elsholtz–Roth's `c = 0.554993`, `5.94` from the EPS guarantee `(7/24)m²`, and `6` from
the Elsholtz–Klahn–Lipnik digit-set method ([arXiv:2211.02588](https://arxiv.org/abs/2211.02588),
Table 1, `(p+1)/2 = 6` for `p = 11`).

The `F_11³` object of size 264 is deliberately **not** included. It is exactly the product of the
44-set with a 6-point reducible set in `Z/11Z`, so its rate `264^(1/3) = 6.415069` is lower than
the 44-set's and it carries no information beyond it. (Its 6-point factor is optimal: exhaustive
search over all `2^11` subsets shows the largest reducible subset of `Z/11Z` has size 6.)

## Honest Scope

- **No published record is claimed.** No table of best-known reducible-set sizes in `F_11²` or
  `F_7³` was found, and the audit notes that the Graz group demonstrably has unpublished small-prime
  computations. A plateau walk found 44 in under 10 s twice, so specialists may well know it.
- **No upper bound is proved.** The only bound the audit could name for `F_11²` is the reflection
  bound `(11²+1)/2 = 61` (Elsholtz–Roth, Prop. 7.1). The 44-set is inclusion-maximal (none of the
  77 one-point extensions is reducible), which is local maximality only.
- **The lift is asymptotic and lossy.** `s^(n/d − O(log n))` is not a statement about `F_p^d`
  itself, and the `O(log n)` term is not quantified here.
- The `F_7³ = 86` set is a seed, not an improvement; it is included because it is the other rate
  used in this batch and because the verifier's negative controls are built on it.

## Verification

`verify.py` (Python 3.8+ stdlib only, exact integer arithmetic; no division by 2 anywhere):

1. **Format**: exactly `d` coordinates in `0..p−1` plus one non-negative integer weight per line;
   all points distinct; point count exactly 86 / 44.
2. **Weight certificate**: for every unordered pair `x ≠ z` in `S` whose midpoint
   `y = (x+z)/2 mod p` is also in `S`, the exact integers satisfy `2·w(y) < w(x) + w(z)`
   (midpoints via `(p+1)/2·(x+z) mod p`).
3. **Weight-free greedy peel**: repeatedly delete a non-mid-point until the set is empty. This is
   the definition of reducibility itself and uses no weights, so a valid weight array cannot hide
   a non-reducible set.
4. **Replay**: the removal order found in (3) is re-validated point by point by brute force over
   unordered pairs of the remaining set.
5. **Rate**: the nearest 6-decimal value of `s^(1/d)` is `4.414005` / `6.633250`, decided by exact
   integer bracketing `(2m−1)^d ≤ s·2^d·10^(6d) < (2m+1)^d` with `m = 4414005` / `6633250` — no
   floating-point root is trusted.
6. **Negative controls (7)**, all rejected: a coordinate equal to `p`; a non-integer weight; a
   missing weight token; a duplicated point; a midpoint given the heavier endpoint's weight on one
   contained progression; all weights set equal; and the full group `F_7³` under the weight-free
   peel (it has no non-mid-point at all).

## Files

| File | Role |
|---|---|
| `object-d3-86-w.txt` | 86 points of `F_7³`, `d` coordinates + integer weight per line |
| `p11d2_44_w.txt` | 44 points of `F_11²`, `d` coordinates + integer weight per line |
| `verify.py` | Standalone exact stdlib verifier |
| `README.md` | What the objects are, the lift, caveats, and usage |

Weights are order certificates (the `3^rank` insertion order from the source run); they are not
part of the geometric object.

## References

- Elsholtz–Pach, [arXiv:1903.08266](https://arxiv.org/abs/1903.08266)
- Elsholtz–Klahn–Lipnik, [arXiv:2211.02588](https://arxiv.org/abs/2211.02588)
- Elsholtz–Proske–Sauermann, [arXiv:2401.12802](https://arxiv.org/abs/2401.12802) — Def. 2.3,
  Props. 2.4/2.5 (reducibility and the lift)
- Elsholtz–Roth, [arXiv:2611.40206](https://arxiv.org/abs/2611.40206) — Def. 2.1, the tower that
  turns these sets into `r_3(N)` bounds

## Usage

```bash
cd 12-fp-reducible-lifting-sets
python3 verify.py
```

Runtime ≈ 0.25 s.
