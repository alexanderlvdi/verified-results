# AUDIT — tao_86a_47a_hl_poly round 1, claim C86 >= 180222466721/100000000000 = 1.80222466721

Auditor: independent re-derivation. **No solver code was used**, including the vendored `fs_engine.py`, `verify_win.py` and the K2026 checkers.
My code is `parse.py`, `audit_verify.py` (Python: exact Fractions, Sturm sequences, flint factoring only) and
`audit_panel.c` (C, IEEE binary128 `long double` on aarch64, OpenMP with 4 threads). All runs used `nice -n 10 timeout 180`.

## 0. Inputs inspected directly
- `cert/base_new.cert` (sha256 7d697db7…) is the K2026 `record.cert` with only the 14 polynomial weights changed. A token diff shows
  14 changed tokens, all weights. The 8680 nodes and 8678 hat masses are byte-identical to K2026 (`ext/k30/c86-lower/record.cert`, sha256 a7eb0943…).
  The header target in that file (1.802224664) is ignored; the claimed target comes from `certificate.json`.
- `cert/certificate.json` lists 5 extra polynomials with positive rational weights, and the target 1.80222466721.

## 1. Criterion (derived from the definition, as in K2026 PROOF.md §1 / Tomar Lemma 2.1)
F(x) = x − Σ_Q c_Q log|Q(x)| − 2U_g(x) + I(g)/s, with g the hat density, s = ∫g,
U_g = Σ C_i G(x−e_i), G = t²log|t|/2 − 3t²/4, and I(g) = Σ C_iC_j Ψ(e_i−e_j), Ψ = t⁴log|t|/24 − 25t⁴/288. Here C_i are the slope jumps of g.
I re-derived G'' = log|t| and Ψ'''' = log|t| by hand, and checked the chain
"I(σ−ν) ≤ 0, discriminant ≥ 1, Res(P,Q) ≠ 0 ⇒ mean trace ≥ min F − o(1)". If F > target on (0,∞), then C86 ≥ target.
The lemma itself is taken as published, exactly as for the [K2026] and [FS2026] rows.

## 2. Layer A (exact, Python Fractions) — PASS
- 8680 strictly increasing nodes, all 8678 masses ≥ 0, Σ masses = declared s exactly. Support lies in (1/100, 8).
- Slope jumps C_i computed exactly. Σ C = 0, Σ C e = 0 and Σ C e² = 2s all hold exactly.
- All 19 polynomials (14 base + 5 extra):
  - weight > 0, primitive, irreducible (flint factor), no duplicates;
  - totally real (own Sturm sequence);
  - every root in (1/100, 8), except Q = x;
  - B = 2s + Σc·deg = 2.722889869 < 8.
- The certificate's own root brackets in the base file all show exact sign changes.
- The target exceeds the live SOTA 90111233353/50000000000 by exactly 1.5e-10 (rational comparison).

## 3. Layer B (my own binary128 panel prover) — PASS (main_run.log, 63 s wall)
- Energy is computed by the full O(N²) double sum in binary128 with an a-posteriori error bound:
  I(g) = −1.2145180189128e−8, I/s = −2.269032010878557e−8 ± 7e−17.
- Right tail [8,∞): margin at 8 ≥ 0.535685. This matches the solver's independently printed 0.5356850033, which is a consistency check on the energy.
  Left tail (0, 1/100]: margin ≥ 0.4868.
- [1/100, 8] is cut at every node and at every root bracket. My brackets are dyadic, from exact Sturm/bisection, so they are exact in binary128.
  8835 initial panels were adaptively bisected; 86,659 terminal panels were accepted.
  Each panel is bounded by a tangent at the midpoint plus a curvature bound. The polynomial part is convex on root-free panels.
  Concave singular node terms at endpoints are bounded by a chord.
  The far field uses a hierarchical degree-26 Taylor model with a rigorous remainder (≤ 2.1e−33) and tracked coefficient rounding.
- Minimum certified lower bound of F − target: **1.44e−14 > 0**.
  Minimum sampled F − target: **7.433e−11 at x ≈ 1.3216484**. The second-lowest region is 1.385e−10 at x ≈ 0.1313211, the solver's witness location.
- Internal cross-check: at 40 low points the Taylor model agrees with a direct full quad sum to within 2e−27.
- Soundness caveat: decisions rely on IEEE binary128 arithmetic with explicit error budgets. The errors are around 1e−25, roughly 1e11 times smaller than the margin.
  They also assume glibc `logl` is accurate to a few ulp. This is not directed-rounding interval arithmetic, but the safety factor is enormous.
- Formula unit test (`formula_check.py`, mpmath at 30 digits, asymmetric single hat):
  - the closed form Σ C G(x−e) matches the direct quadrature of ∫g log|x−y| to 1e−30 at x inside and outside the support;
  - Σ C_iC_jΨ matches the directly integrated energy: −2.0522071536109326541 both ways.

## 4. Negative controls (nc_run.log, 49 s total) — all 8 REJECTED
| control | corruption | result |
|---|---|---|
| NC1 | target + 7.5e−11 (just above the true min F − target = 7.433e−11) | REJECTED: counterexample at x = 1.3216484375, F − target' = −6.7e−13 |
| NC2 | base weights reverted to unmodified K2026, extras kept | REJECTED: counterexample at x = 0.1313211, −2.25e−10 |
| NC3 | one hat mass at x ≈ 1.3217 halved, with s updated so the exact layer passes | REJECTED: counterexample, −2.2e−5 |
| NC4 | off-by-one: hat masses shifted by one index (s unchanged, exact layer passes) | REJECTED: counterexample at x = 0.636, −3.1e−3 |
| NC5 | single coefficient: FS2026 extra polynomial's weight set to 1e−30 | REJECTED: counterexample at x = 0.48756, −6.0e−12 |
| NC6 | extra replaced by x² − x + 1 (non-real roots) | REJECTED by Layer A (Sturm: 0/2 real roots) |
| NC7 | negative weight on an extra | REJECTED by Layer A |
| NC8 | target = SOTA | REJECTED by Layer A |

NC1 is a sharpness test: the verifier accepts the claimed target and rejects a target 7.5e−11 higher. That matches the measured minimum margin of 7.43e−11.

## 5. Priority / literature
- Live table, re-fetched by me today with curl from teorth/optimizationproblems `constants/86a.md`.
  The best lower bound is **1.80222466706\* [FS2026]** (90111233353/50000000000). Below it are [K2026] 1.802224664\*, [Gir2026] 1.80220 and [OSS25] 1.80203 (the published, journal value).
  Open PRs, re-fetched: none touch 86a.
- WebSearch also found Tomar's repositories (1.8022225), Giraudin's arXiv:2609.29298 (1.80220), and PR #441 (K2026, 1.802224664).
  I found nothing at or above 1.80222466721.
- So the claim **beats the live table record**, by 1.5e−10. It beats the best *peer-reviewed* bound [OSS25] 1.80203 by a wide margin.
  But it is a tiny incremental improvement over an asterisked (unreplayed) row. It reuses the K2026 nodes and masses unchanged, plus the FS2026 polynomial.
  It is a re-weighting of polynomial multipliers plus four small new auxiliaries: x³−6x²+8x−1, 2x³−9x²+10x−2, x−3 and x³−6x²+7x−1.
  This should be credited as building on [K2026] and [FS2026].
- Caveats:
  - The criterion (Tomar Lemma 2.1 / K2026 §1) is taken as published. I re-checked its logic but did not prove it formally.
  - My Layer B uses binary128 with a-posteriori error budgets rather than outward-rounded intervals. The worst budget is around 1e−25, against a margin of 7e−11 at the true minimum and a certified panel lower bound ≥ 1.4e−14.
  - 47a was not attempted.

## 6. Conclusion
I reproduced the claim C86 ≥ 180222466721/100000000000 from the certificate bytes. I used my own exact checks and my own binary128 panel prover on (0,∞), sharing no code with the solver.
Every planted corruption was rejected, including one 7.5e−11 above the claimed target. The bound beats the current live record 1.80222466706* by 1.5e−10.

AUDIT_VERDICT: PROMOTE
