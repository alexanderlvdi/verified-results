# 13 — No-Three-in-Line in the 3D Grid: Eight Explicit Witnesses (`n = 12..18, 20`)

## What these are — and are not

Each `best_n<n>.txt` is an explicit set of grid points in `{0,...,n−1}³` with **no three collinear**.
The sets are **lower-bound witnesses only**. No optimality is claimed, and none of these counts is known
to be the maximum.

| n | Points | `points / n²` | Elementary upper bound `2n²` | Best published/implied before this |
|---|---|---|---|---|
| 12 | **194** | 1.347 | 288 | 164 (monotone from `a(11) ≥ 164`) |
| 13 | **222** | 1.314 | 338 | 169 (`p²`, `p = 13`) |
| 14 | **248** | 1.265 | 392 | 169 (implied) |
| 15 | **278** | 1.235 | 450 | 169 (implied) |
| 16 | **308** | 1.203 | 512 | 169 (implied) |
| 17 | **344** | 1.190 | 578 | 289 (`p²`, `p = 17`) |
| 18 | **380** | 1.173 | 648 | 289 (implied) |
| 20 | **452** | 1.130 | 800 | 361 (`p²`, `p = 19`) |

There is **no `n = 19` witness** in this batch.

The elementary bound `a(n) ≤ 2n²` comes from pairing each grid point with its reflection through the
centre of the cube: a collinear triple can contain at most two points from each such pair (Por–Wood,
*No-Three-in-Line-in-3D*, Algorithmica 2007, give the asymptotic `Θ(n²)` picture). The ratio
`points / n²` falls from 1.36 at the published `n = 11` value to 1.13 at `n = 20`, so the larger cubes
are probably well below the true maximum.

## Prior published record

The published record stops at **`n = 11`, with 164 points**: OEIS A399138, Kudriashov
([arXiv:2609.25133](https://arxiv.org/abs/2609.25133)), and the witness repositories all stop at
`n = 11`. Kudriashov also proves `a(p) ≥ p²` for prime `p`. The values in the last column for
`n ≥ 12` are therefore **implied** by monotonicity of `a(n)` and the prime construction; no source
states them as explicit `n ≥ 12` records.

So these are, as far as the source audit could determine, the **first explicit lower bounds for
`n ≥ 12`**, not the defeat of a contested published record.

## Honest scope

- **Not optimal.** The elementary upper bound is `2n²`; nothing here bounds the true maximum from above.
- **Restricted search.** The sets come from a tabu search over symmetric orbit-union configurations
  (`D3d` and `Td`). They are valid regardless of how they were found, but better non-symmetric sets
  may exist.
- **One fragile find.** The 344-point set at `n = 17` was found once and did not repeat on a rerun.
  Its validity is unaffected; its reproducibility is weaker than the other seven.
- **Literature coverage was not exhaustive.** The audit read OEIS A399138, Kudriashov
  arXiv:2609.25133, two GitHub witness repositories, and Por–Wood; it did not open every linked
  archive. An unindexed table with `n ≥ 12` values could exist.

## Verification

`verify.py` (Python 3.8+ stdlib only, exact integer arithmetic, no dependencies):

1. **Format**: exactly three decimal integer tokens per row, every coordinate in `0..n−1`.
2. **Count**: exactly 194 / 222 / 248 / 278 / 308 / 344 / 380 / 452 points for `n = 12..18, 20`.
3. **Distinctness**: all points in a file are distinct.
4. **No three collinear**: from each point, every later point is bucketed by its GCD-normalised,
   sign-canonicalised direction; a repeated bucket is a collinear triple. This is exact (`O(m²)`,
   about 393,000 pairs over all eight cubes, ≈ 0.2 s) and needs no floating point.
5. **Negative controls (6)**, each rejected: an appended collinear third point, a coordinate set to
   `n`, a coordinate set to `−1`, a duplicated point, a row with two tokens, and a dropped row with the
   claimed count kept.

The witness files match the SHA-256 hashes in the source `VERDICT.md` byte for byte.

## Files

| File | Role |
|---|---|
| `best_n12.txt` … `best_n18.txt`, `best_n20.txt` | Point sets, one `x y z` per line |
| `verify.py` | Standalone exact stdlib verifier |
| `README.md` | This file |

## Usage

```bash
cd 13-no-three-in-line-3d
python3 verify.py
```

Runtime ≈ 0.2 s.

## References

- OEIS A399138, maximum number of points in an `n × n × n` grid with no three collinear.
- A. Kudriashov, [arXiv:2609.25133](https://arxiv.org/abs/2609.25133) — `a(n)` lower bounds through
  `n = 11` and `a(p) ≥ p²`.
- A. Por and D. R. Wood, "No-Three-in-Line-in-3D", *Algorithmica* 50 (2008), 411–421.
