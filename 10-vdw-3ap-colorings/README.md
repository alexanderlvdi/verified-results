# 10 — Seven Explicit van der Waerden Bounds `W(r,3) > N`

## Result

Seven explicit colourings of `[1,N]` with `r` colours and no monochromatic 3-term arithmetic
progression, i.e. no `a, d ≥ 1` with `a+2d ≤ N` and `c(a) = c(a+d) = c(a+2d)`. This convention is
the one used by [arXiv:2611.41715](https://arxiv.org/abs/2611.41715) §6 ("`W(r,3) > n` exactly when
`[n]` has a valid `r`-coloring").

| Witness | `r` | `N` | Best published / implied comparator found | Source of comparator | Margin |
|---|---|---|---|---|---|
| `W13_3_n2393.txt` | 13 | **2393** | 2389 | arXiv:2611.41715 Table 2 | +4 |
| `W14_3_n2716.txt` | 14 | **2716** | 2461 | arXiv:2611.41715 Table 2 | +255 |
| `W15_3_n2960.txt` | 15 | **2960** | **2820** | `3·(W(10,3) − 1)` on Amaru's `W(10,3) > 940`, `q = 3` recurrence | +140 |
| `W16_3_n3798.txt` | 16 | **3798** | 3237 | arXiv:2611.41715 Table 2 | +561 |
| `W17_3_n4040.txt` | 17 | **4040** | 3620 | [arXiv:2611.22205](https://arxiv.org/abs/2611.22205) | +420 |
| `W19_3_n7071.txt` | 19 | **7071** | 6987 | recurrence `3·W(12,3)`, `W(12,3) > 2329` (Heule) | +84 |
| `W20_3_n7318.txt` | 20 | **7318** | 7167 | recurrence `3·W(13,3)`, `W(13,3) > 2389` (published) | +151 |

Notes on the comparator column:

- `r = 15`: the corrected comparator is **2820** (from Amaru's `W(10,3) > 940` under the `q = 3`
  product bound), not 2814 and not the paper's stated 2776. The round-4 audit applies the product
  bound as `q·W`; the strict form `W(r,3) > q·(W(r−⌈r/q⌉,3) − 1)` would give `3·939 = 2817`.
  Both are far below 2960.
- `r = 19, 20`: no published value exists for these colour counts. These witnesses **beat the
  recurrence-implied values** (`3·2329 = 6987`, `3·2389 = 7167` in the audit's `q·W` convention;
  `6984` and `7164` in the strict `q·(W−1)` form). That is a weaker statement than beating a
  published record, and the `q = 3` recurrence is the only published route to `r = 19, 20`.

Baseline check: `W(2,3) = 9` exactly — every 2-colouring of `[1,9]` contains a monochromatic 3-AP
and `[1,8]` admits one with none. `verify.py` re-derives this by exhaustive enumeration of all 512
colourings, so the "no 3-AP" predicate used on the witnesses is calibrated against known ground
truth (`W(3,3) = 27` was also confirmed by the source audit).

## Honest Scope

- Each row is an exact, machine-checked certificate. Nothing here is a proof of optimality: only
  the lower bounds `W(r,3) > N` are established.
- All comparators are **unrefereed preprints 4–33 days old** (or Zenodo records cited by them), and
  there is no maintained table for 13–20 colours. An unpublished or unindexed better colouring
  cannot be excluded. For `r = 19, 20` no published value was found at all.
- `r = 13` is marginal (`+4`) and `r = 19` is small (`+84`); the result that carries weight is
  `W(14,3) > 2716`, `W(15,3) > 2960`, `W(16,3) > 3798`, `W(17,3) > 4040`.
- The witnesses are fixed-length constructions, not a new method.

## Verification

`verify.py` (Python 3.8+ stdlib only):

1. **Format**: each file holds exactly `N` decimal tokens, every label in `1..r`, and all `r`
   colours are used.
2. **No monochromatic 3-AP**: for each colour, a big-integer bitset `M` of its positions and the
   test `M & (M>>d) & (M>>2d) == 0` for every `d ≥ 1`. One pass covers every `(a, a+d, a+2d)` with
   `a+2d ≤ N`; shifts are right-shifts so no wraparound. All seven files together take ≈ 0.3 s.
3. **Baseline `W(2,3) = 9`**: exhaustive over all `2^9` colourings of `[1,9]` (all fail) and `2^8`
   of `[1,8]` (one succeeds).
4. **Negative controls (5)**, all rejected: one recoloured cell that completes a 3-AP; a file
   truncated by one token; a label `r+1`; a non-integer token; an AP planted at the two ends.

## Files

| File | Role |
|---|---|
| `W13_3_n2393.txt` … `W20_3_n7318.txt` | The seven colourings (space-separated labels, one line) |
| `verify.py` | Standalone stdlib verifier with bitset AP test |
| `README.md` | Bounds, comparators, scope, and runtime |

The `W14` witness here is the round-4 file (`2716`), superseding the round-3 file (`2557`); `W13`,
`W19`, `W20` are the round-3 bests and `W15`, `W16`, `W17` the round-4 bests.

## Usage

```bash
cd 10-vdw-3ap-colorings
python3 verify.py
```

Runtime ≈ 0.3 s for all seven witnesses.
