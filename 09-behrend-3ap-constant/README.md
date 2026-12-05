# 09 — Behrend Constant `C ≤ 2.589051945` from a Certified Side Tower

## Result

The file `behrend_cert_n96000.json` certifies a side-tower sub-eigenvector inequality
`L(u) ≥ λu` with

```
λ = 279728907 / 500000000 = 0.559457814
C(λ) = 2·√(2·log₂(1/λ)) = 2.58905194419785...
```

so `C < 2.589051945` (and `C < 2.589052`). This gives the lower bound
`r₃(N) ≥ N·2^(−(C+o(1))·√log₂N)` with `C ≤ 2.589052`.

| Comparator | `C` | Source |
|---|---|---|
| Elsholtz–Roth, as published | `2.60685` | [arXiv:2611.40206](https://arxiv.org/abs/2611.40206), Thm 1.1 |
| Same operator restricted to unit-slope cuts (reconstruction at `n = 4800`) | `2.606417` | source run `behrend/probe3.log` |
| Elsholtz–Hunter–Proske–Sauermann (previous published) | `2.66654` | [arXiv:2406.12290](https://arxiv.org/abs/2406.12290): `2√log₂(24/7)` |
| **Local baseline (unpublished)** | `2.589465` | track prompt only; no source found |
| **This certificate, affine cuts, depth 1** | **`2.589052`** | this folder |

Exploration beyond the certified point (float only, `behrend/deep.log` in the source run, not
encoded in this repository): depth 2 reaches `2.5889780`, depth 3 `2.5889760`, saturating near
`2.58898`. None of those is certified.

## What the certificate contains

`n = 96000` cells of width `h = 3/(4n)`. A step function `b` (the `B` array, 96000 positive
integers), a scalar `F1`, and two affine cuts

```
main  C(w) = c₀ + s·(w − 1/4)     c₀ = −2329/10000,  s = 14331/10000
side  C'(w) = c₀' + s'·(w − 1/4)  c₀' = −1609/10000, s' = 1497/1250
```

with window top `U(w) = C(w + 1/2)` and

```
slice(w) = ∫_{max(0,C(w))}^{3/4} b                       for 1/4 ≤ w < 3/4
slice(w) = 2·∫_{max(0,U(w)−1/4)}^{U(w)} ρ                for 0 ≤ w < 1/4
```

(`ρ = b` on `[0,1/4)`, `ρ = F1` on `[1/4,1/2)`). The four-component operator

```
L(b_d, b_{d−1}, f_{d−1}, f_{d−2}) = (slice_cut(b_d, f_{d−1}), b_d, vol_step_cut'(b_{d−1}, f_{d−2}), f_{d−1})
```

is positive and linear, so `L(u) ≥ λu` with `u` positive implies `vol T_d` decays no faster than
`λ^d`, hence the exponent `C(λ)`.

## Honest Scope

These caveats come from `audit/AUDIT.md` in the source run and must travel with the claim.

1. **Exact, machine-checked here.** `L(u) ≥ λu` for the stated cells, cuts and `λ`, and
   `2√(2·log₂(1/λ)) < 2.589051945` — both decided in exact integer/rational arithmetic.
2. **Reducibility** of the sets follows from Thm 3.4 with Remark 3.5(a),(b). Remark 3.5(b) is
   stated in the paper **without a written-out proof**; the affine-cut case was re-derived by hand
   (the chain `2τ < 2U(w_y) = C(w_x)+C(w_z) ≤ t_x+t_z < 3/2` is unchanged).
3. **Short affine-cut potential lemma.** The paper's potential theorem (`thm:steppot`, needed for
   the integer bound `r₃(N)`, not for `F_p^n`) is proved only for unit-slope cuts. The extension to
   affine cuts is a **hand-checked proof sketch**, not a published or formalised result: the only
   place the cut enters is Lemma `lem:chart` (Case 3), whose argument carries over because an
   affine `U` satisfies `U(w_x)+U(w_z) = 2U(w_y)` and `φ = max(0, U−1/4)` is convex with
   `φ + 1/4 ≥ U`. Cases 1, 2, 4 do not use the cut and Case 5 uses property (B).
4. **Growth-rate transfer** (`vol T_d ≥ const·λ^d`): the paper's sandwich lemma is stated for a
   2-component state; for this 4-component operator the same argument applies (positive operator,
   slices bounded away from 0 after one step since `C(3/4) < 3/4` and `U(0) > 0`). That step is
   the source run's argument, not the paper's.
5. **The `2.589465` comparator is unpublished.** It appears only in the track statement; a search of
   the arXiv and the web found no source. The published comparator is `2.60685` (Elsholtz–Roth,
   unrefereed preprint of 30 Nov 2026). Against `2.60685` the gain is `0.0178`; against
   `2.589465` it is `4.1·10⁻⁴`.
6. The certificate is depth 1. Deeper towers in the same run reached `C ≈ 2.58898` in floating
   point but were never certified.

## Verification

`verify.py` (Python 3.8+ stdlib only) reads `behrend_cert_n96000.json` and checks:

1. **Fields**: `n` a positive multiple of 3; `B` exactly `n` positive integers; `F1`, `scale`
   positive; `λ` and all four cut parameters rational with positive slopes; the producer's
   `cond1`/`cond2`/`admissible` flags true; `C_float_of_lambda` agrees with the rigorous bound.
2. **b-inequality**: for every one of the 96000 cells, the exact cellwise lower bound of `slice`
   satisfies `slice_min·λ_den ≥ λ_num·B[i]·Q`, with all positions scaled to integers over a common
   denominator `Q = 4n·lcm(denominators)`. No floats, no `Fraction` on the certified path.
3. **f-inequality**: `∫ slice_cut' ≥ λ²·F1`, from the same cellwise bounds.
4. **Affine-cut admissibility**: `C(w_x)+C(w_z) = 2U(w_y)` whenever `w_x+w_z = 2w_y+1`, checked on
   exact sample points, plus the window side conditions `U(0) ≥ 0`, `U(1/4) ≤ 1/2`.
5. **`C(λ) ≤ 2.589051945`**: decided on `C² = 8·log₂(1/λ)` with `log₂` bounded by exact rational
   `atanh` series (`ln2 = 2·atanh(1/3)`, `ln(1/λ) = 2·atanh((λ_d−λ_n)/(λ_d+λ_n))`, remainder
   bounded by the geometric tail). The 9-decimal truncation `2.589051944` is *below* the true value
   and is therefore one of the negative controls.
6. **Negative controls (9)** — each must be rejected: `λ·1.000001`; `B[12345] + 0.1%`;
   `B[70000] + 0.1%`; `F1 + 0.1%`; `B` reversed; side cut set equal to the main cut; one `B` cell
   zeroed; target tightened to `2.5890`; target `2.589051944`.

## Files

| File | Role |
|---|---|
| `behrend_cert_n96000.json` | The certificate (`n`, cuts, `λ`, 96000 cell values, `F1`) |
| `verify.py` | Standalone exact stdlib verifier |
| `README.md` | Claim, caveats, and verification description |

## Usage

```bash
cd 09-behrend-3ap-constant
python3 verify.py
```

Runtime ≈ 5 s (96000 cells × 2 cuts, pure Python integers).
