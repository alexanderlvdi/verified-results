# 14 — Berkovich–Dhar Conjecture 1.5 (Modulus 7) Is False as Printed

## The statement

Berkovich–Dhar, [arXiv:2407.13788](https://arxiv.org/abs/2407.13788) (v3), Conjecture 1.5 concerns

```
P_{n,7}(q) = (q;q)_{7n} / (q^7;q^7)_n = sum_m d_m(n) q^m,
```

an exact integer polynomial of degree `21n²`. It claims:

- `d_{7m}(n) ≥ 0` for every `m`;
- `d_{7m+r}(n) ≤ 0` for `r ∈ {1, 3, 4, 6}`;
- `d_{7m+5}(n)` changes sign at most once, from `+` to `−`.

## The counterexample

At **`n = 2`** the printed residue-class claim fails:

| Coefficient | Value | Class | Claimed |
|---|---|---|---|
| `d_41(2)` | **`+1`** | `41 = 7·5 + 6` | `≤ 0` |
| `d_43(2)` | **`+1`** | `43 = 7·6 + 1` | `≤ 0` |

Both are positive, so the statement as printed is false. For context, `d_42(2) = +6` is the adjacent
class-0 coefficient and is positive as claimed (`41` and `43` sit on either side of it).

Checking the first 46 coefficients (`k = 0..45`) gives exactly two violations, at `k = 41` and
`k = 43`, both equal to `+1`. Every `d_{7m}` in that range is non-negative. The separate residue-5
clause is also satisfied at `n = 2` (one sign change, `+` then `−`), so the failure is specifically in
the two fixed residue classes `6` and `1`.

The source run also found violations at `n = 3` (`d_55(3) = +1`, `d_134(3) = +1`); they are not needed
for this certificate.

## Verification

`verify.py` is self-contained, pure Python 3.8+ standard library, exact `int` arithmetic — no `sympy`,
no `numpy`. It:

1. Computes `d_0..d_84` for `n = 2` two independent ways: a truncated power series (multiply by
   `(1−q^j)`, then by `1/(1−q^{7j})`) and full numerator polynomial division. The two tables must be
   identical and the degree must be exactly `21·2² = 84`.
2. Requires `d_41 = d_43 = +1` and `d_42 = 6`.
3. Requires the violations for `k = 0..45` to be exactly `(41, +1)` and `(43, +1)`, with no negative
   `d_{7m}` in that range.
4. Checks the residue-5 clause holds at `n = 2`.
5. Runs `n = 1` as a positive control: degree 21, zero violations, residue-5 clause holds.
6. Runs **6 negative controls**, each rejected: modulus 8 instead of 7 (`d_41 = 0`); truncation at
   degree 40 (`d_41` unavailable); a sign flip at `d_41`; a missing numerator factor `(1−q)`; an extra
   numerator factor `(1−q^15)`; and `n = 3`, where `d_41(3) = −1` (the `n = 2` witness does not
   transfer).

The exact product definition above is the only input; no data file is needed.

## Honest scope

- **"As printed" matters.** The claim was read from the extracted PDF text of arXiv:2407.13788v3,
  Conjecture 1.5 (around lines 132–144 of `sources/arxiv-2407.13788.txt`), read in full. The
  extraction is text, not a table, and the authors' intent could differ in indexing or conventions.
  What is refuted is the statement **as written**, not a charitable reformulation.
- **Literature check is not exhaustive.** A plan-level search found no prior refutation; a deeper
  search could.
- **No priority or publication claim.** This has not been submitted anywhere. Whether and how to
  notify the authors is a separate decision.
- The reader can reproduce the two coefficients from the definition in under 0.05 s.

## Files

| File | Role |
|---|---|
| `verify.py` | Self-contained exact stdlib verifier with the counterexample and controls |
| `README.md` | Statement, values, evidence, and caveats |

Provenance: the source verification package used a frozen checker, an independent `sympy` exact
division, and a truncated-series check; `verify.py` re-derives the same values here with two
stdlib-only routes.

## Usage

```bash
cd 14-berkovich-dhar-counterexample
python3 verify.py
```

Runtime ≈ 0.03 s.

## Reference

- M. Berkovich and A. Dhar, [arXiv:2407.13788](https://arxiv.org/abs/2407.13788), Conjecture 1.5
  (modulus-7 Borwein conjecture).
