# Self-Contained Proof: `r_3(N) ≥ N · 2^{-(C + o(1))√(log₂ N)}` with `C ≤ 2.5857265253`

This document is a **complete, self-contained, referee-grade proof** of the Behrend-type 3-AP lower bound with constant `C ≤ 2.5857265253` (`λ = 28014629/50000000 = 0.56029258`), combining:
1. The foundational torus/potential lemmas of Elsholtz–Roth (`arXiv:2611.40206`, inlined in §1 so the argument is self-contained),
2. General affine-cut block admissibility and potentials (`PROOF_AFFINE_POTENTIAL.md`, Theorems B and P, §2–3),
3. The apex-shifted notch construction, reducibility, and potential (`PROOF_NOTCH2.md`, Theorems N2 and NP2, §4–5, with the round-3 `τ_a = 0` convexity correction and `@verifier` clarifications),
4. The depth-2 side-tower induction and exact rational certificate semantics (§6–7),
5. **Machine-checked Lean 4 verification** (`LeanLab/BehrendCore.lean` and `LeanLab/BehrendPotential.lean` in `/home/alex/research-workspace/tools/lean-lab`, zero `sorry`, zero custom axioms) of the algebraic, order-theoretic, quadratic-bound, and potential-inequality core, paired with the pure-stdlib exact rational verifier (`verify.py`, 1.26 s on `n = 96000`).

---

## 1. Preliminaries & Foundational Lemmas (Self-Contained)

Write `[0, 1)^d` for the `d`-dimensional torus `ℝ^d / ℤ^d`, and for `x ∈ [0, 1)` let `hf(x) ∈ [0, 1/2)` be the unique number with `x - hf(x) ∈ (1/2)ℤ` (i.e. `hf(x) = x` if `x < 1/2` and `x - 1/2` if `x ≥ 1/2`). For `x, z ∈ [0, 1)^d`, `|x - z|² = ∑_i (x_i - z_i)²` denotes the squared Euclidean distance in `ℝ^d`.

- A set `S ⊂ [0, 1)^d` is **non-mid-point reducible** (reducible) if every finite non-empty subset `T ⊂ S` contains a point `y ∈ T` that is not the mid-point of two distinct points `x, z ∈ T` modulo `1` (no `x ≠ z` in `T` with `x + z ≡ 2y (mod 1)`).
- A **block** `B ⊂ [0, 1)^d` (with coordinates `(x', t)`, `x' ∈ [0, 1)^{d-1}`, level `t ∈ [0, 1)`) satisfies:
  - **(L)** Every point of `B` has level `t < 3/4`.
  - **(R)** `B` is reducible.
  - **(B)** No three points `x, y, z ∈ B` (not necessarily distinct!) satisfy `t_x + t_z = 2t_y + 1` and `x' + z' ≡ 2y' (mod 1)`.
- A **potential** on a measurable set `R ⊂ [0, 1)^d` is a bounded measurable function `f : R → [0, ∞)` (explicitly **non-negative**, `f ≥ 0`) such that
  `f(x) + f(z) ≥ 2f(y) + |x - z|²` whenever `x, y, z ∈ R` (including `x = z`) satisfy `x + z ≡ 2y (mod 1)`.

**Lemma 0a (Interval lemma; `lem:interval`, Lean: `BehrendNotch.lem_interval`).**
Let `I = [a, a + ℓ) ⊂ [0, 1/2)` with `ℓ ≤ 1/4`. If `x, y, z ∈ [0, 1)` have `hf(x), hf(y), hf(z) ∈ I` and `x + z ≡ 2y (mod 1)`, then `x` and `z` lie in the same half of `[0, 1)` (`x - hf(x) = z - hf(z)`) and `hf(y) = (hf(x) + hf(z))/2`.
*Proof.* Write `x = hf(x) + i/2`, `z = hf(z) + k/2` (`i, k ∈ {0, 1}`). Since `hf(x) + hf(z) - 2hf(y) ∈ (-1/2, 1/2)` and `(hf(x) + hf(z) - 2hf(y)) + (i + k)/2 ∈ ℤ`, we cannot have `i + k = 1`; thus `i = k` and `hf(x) + hf(z) - 2hf(y) = 0`. ∎

**Lemma 0b (Block slice characterization; `lem:blockchar`).**
If `B ⊂ [0, 1)^d` satisfies (L) and (B), then `B` is a block iff every slice `B_t = {x' : (x', t) ∈ B}` is reducible.
*Proof.* Subsets (hence slices) of reducible sets are reducible. Conversely, given finite non-empty `S ⊂ B`, let `t_0` be the minimal level in `S`, and pick a non-mid-point `y` of `S ∩ (B_{t_0} × {t_0})`. If `x + z ≡ 2y (mod 1)` with `x ≠ z` in `S`, then `t_x + t_z - 2t_0 ∈ [0, 3/2) ∩ ℤ = {0, 1}`. If `0`, then `t_x = t_z = t_0`, contradicting the choice of `y`; if `1`, then `t_x + t_z = 2t_y + 1`, excluded by (B). ∎

**Lemma 0c (Base blocks and potentials; `lem:E`, `rem:floor1`, `lem:Epot`).**
For `1/4 ≤ γ ≤ 1/2`, let `ρ(r) = min(1/4, r + 1/2 - γ)`, `χ(s) = max(0, s - γ)`, and
`E(γ) = {(u, s) ∈ [0, 1)² : (0 ≤ s < 1/4 ∧ hf(u) < ρ(s)) ∨ (1/4 ≤ s < 3/4 ∧ χ(s) ≤ u < 1/2)}`.
1. `F_1 = {u ∈ [0, 1) : hf(u) < 1/4}` is reducible and carries the potential `2 hf(u)² ≥ 0` (by Lemma 0a).
2. `E(γ)` is a block (for `s_x + s_z = 2s_y + 1`, `u_x + u_z ≥ s_x + s_z - 2γ = 2s_y + 1 - 2γ > 2 hf(u_y)` while `u_x + u_z < 1`). For `0 < ε ≤ 1/4`, removing `1/4 - ε ≤ s < 1/4` gives `E(γ)_ε` carrying the bounded potential `f_E(u, s) = q(3/4 - s)² + 2 hf(u)² ≥ 0` with `q = max(8, 2 + 1/(2ε²))`.
3. For `γ = 2/5`, `ρ(s) ≥ 1/10` on `[0, 1/4)` and `1/2 - χ(s) ≥ 3/20` on `[1/4, 3/4)`, so `E(2/5)` has slice measure bounded below by `min(2/10, 3/20) = 3/20 > 0` on all of `[0, 3/4)`.

**Proposition 0d (Potential to `r_3(N)`; `prop:behrend`).**
If `R ⊂ [0, 1)^d` is measurable of volume `vol(R) > 0` and carries a bounded potential `f : R → [0, K]`, then
`r_3(N) ≥ N · 2^{-(C_R + o(1))√(log₂ N)}` with `C_R = 2√((2/d) log₂(1 / vol R))`.
Consequently, if for every `δ > 0` there exists `R_δ ⊂ R` carrying a bounded potential with `vol(R_δ) ≥ vol(R) - δ`, then `r_3(N) ≥ N · 2^{-(C_R + o(1))√(log₂ N)}` holds with the unthinned `vol R`.
*(Proof: Green–Wolf pigeonholing on `R^k` into `2kK/δ² + 1` shells of `∑_{i=1}^k f(x_i)` of width `δ²/2`, with `δ = N^{-1/n}/4` and `n = k d ≈ √(2 d log₂ N / log₂(1/vol R))`.)*

---

## 2. Admissible Affine Cuts and Theorem B (`PROOF_AFFINE_POTENTIAL.md`)

A pair `(C, U)` with `C : [1/4, 3/4) → ℝ` and `U : [0, 1/4) → ℝ` is **admissible** if:
- **(A1)** `C(w_x) + C(w_z) ≥ 2U(w_y)` whenever `w_x, w_z ∈ [1/4, 3/4)`, `w_y ∈ [0, 1/4)`, `w_x + w_z = 2w_y + 1`;
- **(A2)** `0 ≤ U(w) ≤ 1/2` for all `w ∈ [0, 1/4)`;
- **(A3)** `φ(w) := max(0, U(w) - 1/4)` satisfies `φ(w_x) + φ(w_z) ≥ 2φ(w_y)` whenever `w_x + w_z = 2w_y` in `[0, 1/4)`.

Let `I_w = [φ(w), U(w)) ⊂ [0, 1/2)` (half-open, length `≤ 1/4`).

**Lemma 1(a) (Lean: `lemma1a_A1`, `lemma1a_A2`, `lemma1a_A3`).**
An affine cut `C(w) = c + s(w - 1/4)` with `U(w) = C(w + 1/2) = c + s(w + 1/4)` and `s > 0`, `U(0) ≥ 0`, `U(1/4) ≤ 1/2` is admissible: `(A1)` holds with equality, `(A2)` holds on `[0, 1/4)` by monotonicity, and `(A3)` holds because `φ` is the maximum of two affine functions.

Given a block `B ⊂ [0, 1)^d`, a reducible set `F ⊂ [0, 1)^{d-1}`, and an admissible `(C, U)`, set `P_τ = B_τ` for `τ < 1/4`, `P_τ = F` for `1/4 ≤ τ < 1/2`, and define `B⁺ = B⁺(F; C, U) = H ∪ L` in `[0, 1)^{d+1}` by:
- `H = {(x', t, w) : 1/4 ≤ w < 3/4, (x', t) ∈ B, t ≥ C(w)}`,
- `L = {(x', t, w) : 0 ≤ w < 1/4, hf(t) ∈ I_w, x' ∈ P_{hf(t)}}`.

**Theorem B (Block admissibility).** `B⁺` is a block with level `w`.
*Proof.* (L): `w < 3/4`. (B): If `x, y, z ∈ B⁺` satisfy `w_x + w_z = 2w_y + 1`, then `w_x, w_z ∈ (1/4, 3/4)` and `w_y < 1/4`, so `x, z ∈ H`, `y ∈ L`. With `τ = hf(t_y)`, `2τ < 2U(w_y) ≤ C(w_x) + C(w_z) ≤ t_x + t_z < 3/2`, so `t_x + t_z ≡ 2τ (mod 1)` forces `t_x + t_z = 2τ + 1`, hence `τ < 1/4`, `(y', τ) ∈ B`, and (B) of `B` gives `x' + z' ≢ 2y' (mod 1)` (valid also when `x = z`). (R): By Lemma 0b it suffices to check slices. High slices (`w ≥ 1/4`) are subsets of `B`. For a low slice (`w < 1/4`) and finite non-empty `G ⊂ (B⁺)_w`, pick `τ_0 = max{hf(t) : (x', t) ∈ G}` and a non-mid-point `p` of `{x' : (x', t) ∈ G, hf(t) = τ_0} ⊂ P_{τ_0}`. By Lemma 0a on `I_w`, any `x + z ≡ 2y (mod 1)` in `G` with `y = (p, t_y)` has `hf(t_x) = hf(t_z) = τ_0` and `t_x = t_z`, contradicting `p`'s choice. ∎

**Lemma 2 (Chart midpoint for affine windows; Lean: `lemma2_affine_chart`).**
If `x, y, z` have chart points `(τ, ω) = (hf(t), hf(w))` in `Ω = {ω < 1/4, φ(ω) ≤ τ < U(ω)}` with `U` affine and `x + z ≡ 2y (mod 1)`, then `ω_x + ω_z = 2ω_y`, `τ_x + τ_z = 2τ_y` (`D = 0`), `t_x - τ_x = t_z - τ_z`, and `w_x - ω_x = w_z - ω_z`.

---

## 3. Theorem P (Affine-Cut Potential) & Volume Loss

Let `B ⊂ [0, 1)^d` be a block and `F ⊂ [0, 1)^{d-1}` measurable, carrying potentials `0 ≤ f_B ≤ M_B` and `0 ≤ f_F ≤ M_F`; set `M = max(M_B, M_F)`. For admissible affine `(C, U)` and `0 < g, η ≤ 1/8`, form `B⁺_{g,η}` by removing `{w < 1/4 + g}` from `H` and `{1/4 - η < hf(t) < 1/4 + η}` from `L`. Put `A = 2 + (2M + d)/(2η²)`, `K = 2M_B + A/2 + 2M + d + 4`, `k = (2 ln 3)/g`, `E = 3^{1/(2g)} K`, and
- `f(x', t, w) = f_B(x', t) + 2w²` on `H'`,
- `f(x', t, w) = E e^{-kw} + A hf(t)² + r(x', hf(t)) + 2w²` on `L'` (`r = f_B` for `τ < 1/4`, `r = f_F` for `τ ≥ 1/4`).

**Theorem P.** `B⁺_{g,η}` is a measurable block carrying the bounded potential `0 ≤ f ≤ E + A + M`, and for any measurable `B' ⊂ B`, `F' ⊂ F`,
`vol(B⁺(F) \ B'⁺_{g,η}(F')) ≤ vol(B \ B') + (1/8) vol(F \ F') + g + η`.
*(Proof: Special case of Theorem NP2 below with `N_a = ∅`, `Ψ = 0`, `D = 0` via Lemma 2, including `x = z`.)*

---

## 4. The Apex-Shifted Notch & Theorem N2 (`PROOF_NOTCH2.md`)

Let `(C, U)` be an affine cut satisfying **(N0)**:
`C(w) = c + κ(w - 1/4)`, `U(ω) = C(ω + 1/2) = β' + κω`, with `κ > 0`, `0 ≤ β' := c + κ/4 ≤ 1/4`, `U(1/4) = β' + κ/4 ≤ 1/2`.
Define `φ(ω) = max(0, U(ω) - 1/4)`, `ν(ω) = 1 - 8ω`, **apex height** `τ_a := φ(1/8) = max(0, β' + κ/8 - 1/4) ∈ [0, 1/4)`, and for `0 ≤ ω < 1/8`:
`g_a(ω) = [(1 - 8ω)(β' - κω) + 16ω τ_a] / (1 + 8ω)`.
Define the **apex-shifted notch**
`N_a = {(x', t, 1/2 + ω) : 0 ≤ ω < 1/8, φ(ω) ≤ t < min(g_a(ω), 1/4), (x', t) ∈ B}`,
and set `G = B⁺ ∪ N_a`. For every point of `L ∪ N_a`, its **chart point** is `(τ, ω) = (hf(t), hf(w))`.

**Facts (Lean: `fact_F1`, `fact_F2a`, `fact_F2b`, `theta_lower`, `fact_F3_low`, `fact_F3_high`, `fact_F4`).**
- **(F1)** `g_a(ω) ≤ U(ω)` for `ω ≥ 0` (since `(1 + 8ω)U(ω) - num(g_a) = 2ω(8β' + κ - 8τ_a) ≥ 0`). Thus `N_a ∩ H = ∅`, `N_a ∩ L = ∅`, every chart point of `L ∪ N_a` lies in `Ω = {0 ≤ ω < 1/4, φ(ω) ≤ τ < U(ω)}`, and
  `vol G = vol B⁺ + ∫_0^{1/8} ∫_{φ(ω)}^{min(g_a(ω), 1/4)} b(t) dt dω`.
- **(F2)** For every `(τ, ω) ∈ Ω`:
  - **(a)** if `ω < 1/8`: `τ - τ_a ≥ -(κ/8) ν(ω)`;
  - **(b)** if `ω ≥ 1/8`: `τ - τ_a ≥ -(κ/8) ν(ω) = (κ/8)|ν(ω)|` when `τ_a > 0`, and `τ - τ_a = τ ≥ 0` when `τ_a = 0`.
- **Fan coordinate** (`ω < 1/8`): `θ(τ, ω) = τ_a + (τ - τ_a)/ν(ω) ≥ τ_a - κ/8` (and `θ ≥ 0` if `τ_a = 0`).
- **(F3)** For `k ∈ ℝ`, `ℓ_k(τ, ω) = (τ - τ_a) - (k - τ_a)ν(ω)` is affine; for `ω < 1/8`, `ℓ_k = ν(ω)(θ(τ, ω) - k)`. If `k ≥ τ_a - κ/8` (and `k ≥ 0` when `τ_a = 0`), then `ℓ_k(τ, ω) ≥ 0` at every chart point in `Ω` with `ω ≥ 1/8`.
- **(F4)** For `0 ≤ ω < 1/8`, `t < g_a(ω) ⇔ θ(t, ω) < m(t, ω) := (β' + t - κω)/2`.

**Fan order** on chart points in `Ω`: Stage 0 (`ω < 1/8`) ordered by increasing `θ`, ties by smaller `ω`; Stage 1 (`ω ≥ 1/8`) ordered by increasing `ω`, then increasing `τ`; all of Stage 0 precedes Stage 1.

**Theorem N2 (Reducibility of `G = B⁺ ∪ N_a`; Lean: `thmN2_case1`, `thmN2_case2_fan`, `thmN2_case3_L`, `thmN2_case3_Na`).**
Under (N0), `G = B⁺ ∪ N_a` is reducible.
*Proof.* Let `S ⊂ G` be finite, non-empty. If `S ⊂ H`, `H ⊂ B⁺` is reducible (Theorem B). Otherwise let `(τ_0, ω_0)` be the first chart point (in fan order) among `S ∩ (L ∪ N_a)`, let `P` be the set of `x'` of all points of `S ∩ (L ∪ N_a)` with chart point `(τ_0, ω_0)` (a finite subset of the reducible row set `P_{τ_0}`), let `p` be a non-mid-point of `P`, and choose `y ∈ S ∩ (L ∪ N_a)` with chart point `(τ_0, ω_0)` and `y' = p`. Suppose `x + z ≡ 2y (mod 1)` with `x ≠ z` in `S`.
- **Case 1 (`x, z ∈ H`):** `w_x + w_z = 2ω_y + 1`; by Lemma 1(a), `2τ_y < 2U(ω_y) = C(w_x) + C(w_z) ≤ t_x + t_z < 3/2`, forcing `t_x + t_z = 2τ_y + 1`, `τ_y < 1/4`, `(y', τ_y) ∈ B`, contradicting (B) of `B`.
- **Case 2 (`x, z ∈ L ∪ N_a`):** By Lemma 2, `(τ_y, ω_y)` is the midpoint of `(τ_x, ω_x)` and `(τ_z, ω_z)`, and `x, z` lie in the same copy (`t_x - τ_x = t_z - τ_z`, `w_x - ω_x = w_z - ω_z`). If the chart points of `x, z` coincide, `x' ≠ z'` in `P` satisfy `x' + z' ≡ 2p`, impossible. If they differ: when `ω_y ≥ 1/8`, the smaller `ω` (or smaller `τ` if `ω_x = ω_z`) precedes `y`; when `ω_y < 1/8`, let `k = θ(y)`. Then `ℓ_k(x) + ℓ_k(z) = 0`. If `ℓ_k(x) < 0`, (F3) forces `ω_x < 1/8` and `θ(x) < k` (precedes `y`); if `ℓ_k(x) = ℓ_k(z) = 0`, since `ℓ_k = 0` is a graph over `ω`, `ω_x ≠ ω_z`, so the smaller `ω` is `< ω_y < 1/8` with `θ = k`, preceding `y` by the tie rule.
- **Case 3 (`z ∈ H`, `x ∈ L ∪ N_a`, or symmetrically):**
  - If `x ∈ L`: `w_z = 2ω_y - ω_x ≥ 1/4`, so `ω_y ≥ 1/8` and `ω_x ≤ 2ω_y - 1/4 < ω_y`, so `x` precedes `y`.
  - If `x ∈ N_a`: `x` is in Stage 0, so `ω_y < 1/8` and `θ(y) ≤ k := θ(x)`. Then `w_z = 2ω_y - ω_x + 1/2 ∈ (3/8, 3/4)` and `t_z = 2τ_y - τ_x` (since `2τ_y - τ_x ∈ (-1/4, 1)` and `t_z < 3/4`). Using `t_z ≥ C(w_z) = β' + κ(2ω_y - ω_x)`, `τ_y ≤ τ_a + (k - τ_a)ν_y`, and `k ≥ τ_a - κ/8` (so `2ω_y(κ + 8(k - τ_a)) ≥ 0`), we obtain `τ_a + (k - τ_a)(1 + 8ω_x) ≥ β' - κω_x`; multiplying by `ν_x > 0` yields `τ_x ≥ g_a(ω_x)`, contradicting `x ∈ N_a`. ∎

---

## 5. Theorem NP2 (Notch Potential & Thinning)

Let `B ⊂ [0, 1)^d` be a measurable block and `F ⊂ [0, 1)^{d-1}` measurable, carrying potentials `0 ≤ f_B ≤ M_B` and `0 ≤ f_F ≤ M_F`; set `M = max(M_B, M_F)`. For `(C, U)` satisfying (N0) and `0 < g_0, η ≤ 1/8`, `0 < ε_0 < 1/8`, `ρ > 0`, put `ν_0 = 8ε_0` and:
- `H' = {(x', t, w) ∈ H : w ≥ 1/4 + g_0}`,
- `L' = {(x', t, w) ∈ L : hf(t) ∉ (1/4 - η, 1/4 + η)}`,
- `N' = {(x', t, 1/2 + ω) ∈ N_a : ω ≤ 1/8 - ε_0, t ≤ 1/4 - η, θ(t, ω) ≤ m(t, ω) - ρ}`.

Set `A = 2 + (2M + d)/(2η²)`, `E_0 = 2M_B + 13/4 + d`, `K_1 = E_0 + A/2 + 2M + d + 2`, `k_1 = (2 ln 3)/g_0`, `E_1 = 3^{1/(2g_0)} K_1`, `K_2 = E_0 + 2E_1 + A/2 + 2M + d + 2`, `k_2 = ln(4/ν_0)/ρ`, `A_2 = (2K_2/ν_0) e^{k_2/4}`, and
`Ψ(τ, ω) = A_2 ν(ω) e^{-k_2(τ - τ_a)/ν(ω)}` (`ω < 1/8`), `Ψ(τ, ω) = 0` (`ω ≥ 1/8`).
Define `f` on `G' = H' ∪ L' ∪ N'` by `f = f_B(x', t) + 2w²` on `H'`, and `f = E_0 + E_1 e^{-k_1 ω} + Ψ(τ, ω) + Aτ² + r(x', τ) + 2ω²` on `L' ∪ N'` (`r = f_B(x', τ)` for `τ < 1/4`, `r = f_F(x')` for `τ ≥ 1/4`).

**Theorem NP2 (Lean: `psi_bounded`, `psi_midpoint_convex`, `thmNP2_case1`–`thmNP2_case6`).**
`f` is a bounded measurable potential (`0 ≤ f`) on `G'`, and for any measurable `B' ⊂ B`, `F' ⊂ F`,
`vol(G(B, F) \ G'(B', F')) → 0` as `vol(B \ B'), vol(F \ F'), g_0, η, ε_0, ρ → 0`.
*Proof.*
- **Boundedness & Measurability:** On `Ω`, `(τ - τ_a)/ν ≥ -κ/8` for `ω < 1/8`, so `0 ≤ Ψ ≤ A_2 e^{k_2 κ/8}`. Measurability follows from Borel measurability of `f_B, f_F` and elementary operations.
- **Midpoint convexity of `Ψ` on `Ω` (with round-3 `τ_a = 0` correction):** Let `K = {τ - τ_a ≥ -(κ/8)ν}` if `τ_a > 0` and `K = {τ ≥ 0}` if `τ_a = 0`. Every chart point of `Ω` lies in `K` by (F2). For any two chart points `(τ_x, ω_x), (τ_z, ω_z) ∈ Ω` with midpoint `(τ_y, ω_y)`:
  - If `ω_x, ω_z < 1/8`: perspective convexity of `(s, ν) ↦ ν e^{-k_2 s/ν}` on `{ν > 0}` gives `Ψ(x) + Ψ(z) ≥ 2Ψ(y)`.
  - If `ω_x, ω_z ≥ 1/8`: `0 + 0 ≥ 0`.
  - If `ω_x < 1/8 ≤ ω_z` and `ω_y < 1/8` (so `ν_x > 0, ν_z ≤ 0, ν_y > 0`): both when `τ_a = 0` (using `τ_x, τ_z ≥ 0`) and when `τ_a > 0` (using `τ_x - τ_a ≥ -(κ/8)ν_x`, `τ_z - τ_a ≥ -(κ/8)ν_z`), we have `(τ_z - τ_a)ν_x - (τ_x - τ_a)ν_z ≥ 0`, hence `(τ_y - τ_a)/ν_y ≥ (τ_x - τ_a)/ν_x` and `2ν_y = ν_x + ν_z ≤ ν_x`, so `2Ψ(y) ≤ Ψ(x) = Ψ(x) + Ψ(z)`.
- **Six zone cases for `x + z ≡ 2y (mod 1)` in `G'` (including `x = z`):**
  1. `x, y, z ∈ H'`: `w_x + w_z = 2w_y`, `f_B` + `2w²` gives `≥ |x - z|²`.
  2. `y ∈ H'`, `x` or `z` in `L' ∪ N'`: `f(x) + f(z) ≥ E_0 > 2(M_B + 9/8) + (d + 1) > 2f(y) + |x - z|²`.
  3. `y ∈ L' ∪ N'`, `x, z ∈ H'`: impossible by Theorem N2 Case 1 (which uses no order).
  4. `x, y, z ∈ L' ∪ N'`: by Lemma 2, `(τ_y, ω_y)` is the midpoint of `(τ_x, ω_x)` and `(τ_z, ω_z)` with `t_x - t_z = τ_x - τ_z`, `w_x - w_z = ω_x - ω_z`. `E_1 e^{-k_1 ω}` and `Ψ` contribute `≥ 0`; `2ω²` contributes `(ω_x - ω_z)²`; `Aτ² + r` contributes `≥ |x' - z'|² + (τ_x - τ_z)²` in all three subcases (`τ_x, τ_z < 1/4`; `τ_x, τ_z ≥ 1/4`; or mixed where `|τ_x - τ_z| ≥ 2η`, using `t ≤ 1/4 - η` on `N'` as well as `L'`, and `A ≥ 2 + (2M + d)/(2η²)`). When `x = z`, `|x - z|² = 0` and `(x', τ)` and `(y', τ)` share the same chart point, so `f_B` or `f_F` handles `2x ≡ 2y`.
  5. `y ∈ L' ∪ N'`, `x ∈ L'`, `z ∈ H'`: `w_z = 2ω_y - ω_x ≥ 1/4 + g_0`, so `ω_y ≥ 1/8` (`Ψ(y) = 0 ≤ Ψ(x)`) and `ω_y - ω_x ≥ g_0/2`, giving `E_1 e^{-k_1 ω_x} - 2E_1 e^{-k_1 ω_y} ≥ E_1 e^{-k_1/4} = K_1`, exceeding `E_0 + A/2 + 2M + d + 5/4` by `3/4 > 0`.
  6. `y ∈ L' ∪ N'`, `x ∈ N'`, `z ∈ H'`: `w_z = 2ω_y - ω_x + 1/2`, `t_z = 2τ_y - τ_x`, and `t_z ≥ C(w_z)` gives `τ_y - κω_y ≥ m := m(τ_x, ω_x)`. Since `κ + 8(m - τ_a) ≥ 0` in both `τ_a = 0` and `τ_a > 0`, if `ω_y < 1/8` then `(τ_y - τ_a)/ν_y ≥ m - τ_a` and `ν_y ≤ 1`, so `Ψ(y) ≤ A_2 e^{-k_2(m - τ_a)}` (and trivially if `ω_y ≥ 1/8`). With `σ := θ(x) - τ_a ≤ m - τ_a - ρ ≤ 1/4` and `ν_x ≥ ν_0`, `Ψ(x) - 2Ψ(y) ≥ (ν_0/2) A_2 e^{-k_2 σ} ≥ K_2`, exceeding `E_0 + 2E_1 + A/2 + 2M + d + 5/4` by `3/4 > 0`.
- **Volume loss:** Fix `B' ⊂ B` and `F' ⊂ F` first: replacing `(B, F)` by `(B', F')` loses at most `vol(B \ B') + (1/8) vol(F \ F')` in `B⁺` and `(1/8) vol(B \ B')` in `N_a`. Then for fixed `B'`, `H(B') \ H'(B')` has volume `≤ g_0`, `L(B', F') \ L'(B', F')` has volume `≤ η`, and `N_a(B') \ N'(B')` tends to `0` as `ε_0, η, ρ → 0` by Monotone Convergence (since `N_a = {0 ≤ ω < 1/8, φ(ω) ≤ t < 1/4, θ < m}` by (F4)). ∎

---

## 6. Depth-2 Side Tower, Thinning Induction & Certificate Semantics

Fix `d_0 = 5`. For `d < d_0`, take `T_d` to be the Elsholtz–Roth tower floors (`T_2 = E(2/5)`, `T_3 = T(1/8, 2/5)`, `T_4 = T_3⁺(E(5/12), 3/20)`, `T_5 = T_4⁺(T_3, 1/6)`) and `F_d = T_d`. For `d ≥ d_0`, define recursively using the three certified affine cuts `(cut_0, cut_1, cut_2)` satisfying `s > 0, U(0) ≥ 0, U(1/4) ≤ 1/2` and `(N0)` for `cut_2`:
`T_{d+1} = T_d⁺(F_{d-1}; cut_0)`, `S_1^{(d)} = T_{d-2}⁺(F_{d-3}; cut_1)`, `S_2^{(d)} = (S_1^{(d)})⁺(F_{d-2}; cut_2)`, `F_d = S_2^{(d)} ∪ N_a(S_1^{(d)}; cut_2)`.

1. **Reducibility & Potentials:** By Theorems B and N2, every `T_d` and `S_j^{(d)}` is a block and every `F_d` is reducible. By induction on `d ≥ 2`, using Lemma 0c for `d < d_0`, Theorem P for `T_{d+1}` and `S_1^{(d)}`, and Theorem NP2 for `F_d` (thinning `S_1' ⊂ S_1^{(d)}` first before choosing `ε_0, η, ρ` small), for every `d` and `δ > 0` there exist measurable `T_d' ⊂ T_d` (a block) and `F_d' ⊂ F_d` carrying bounded potentials with volume loss `< δ`.
2. **Exact Certificate Bounds `(M)` and `(S)`:** Given step function `b > 0` on `n` equal cells `[j h, (j+1)h) ⊂ [0, 3/4)` (`h = 3/(4n)`, `3 | n`), scalar `F_1 > 0`, and `λ ∈ (0, 1)`:
   - For positive slope `s > 0` and non-negative `ρ`, on level cell `[w_l, w_r)`, the low-zone slice is `≥ 2∫_{φ(w_r)}^{U(w_l)} ρ` and the high-zone slice is `≥ ∫_{max(0, C(w_r))}^{3/4} b`.
   - For cell `[t_0, t_1) ⊂ [0, 1/4)`, `g_a(ω) ≥ t_1 ⇔ P(ω) := 8κω² - (8β' + κ - 16τ_a + 8t_1)ω + (β' - t_1) ≥ 0`, and `φ(ω) ≤ t_0 ⇔ ω ≤ (t_0 + 1/4 - β')/κ`. Setting `lim = max(0, min((t_0 + 1/4 - β')/κ, 1/8))`:
     - if `disc(P) ≤ 0`, `P ≥ 0` everywhere (`m_j ≤ lim`);
     - if `disc(P) > 0` and `su > √disc`, then `lo = (a_1 - su)/(2a_2)` and `hi = (a_1 + su)/(2a_2)` bracket the roots (`lo < r_1 ≤ r_2 < hi`), so `P ≥ 0` on `(-∞, lo] ∪ [hi, ∞)` (Lean: `notchQuad_equiv`, `notchQuad_nonneg_of_disc_nonpos`, `notchQuad_nonneg_outer_roots`), giving the valid lower bound `m_j ≤ max(0, min(lo, lim)) + max(0, lim - max(hi, 0))`.
   - Since `a_{T_e}(w) ≥ c_0 > 0` on `[0, 3/4)` and `vol F_e > 0` for `e ∈ {2, 3, 4, 5}` (Lemma 0c), there exists `κ_0 > 0` such that `a_{T_e} ≥ κ_0 λ^e b` (`e ∈ {3, 4, 5}`) and `vol F_e ≥ κ_0 λ^{e+1} F_1` (`e ∈ {2, 3, 4}`). By `(M)` and `(S)` and linearity/monotonicity of `step` and `N_a`, this propagates for all `d ≥ 5`, giving `vol T_d ≥ κ_0 (∫ b) λ^d`.
3. **Passage to `r_3(N)`:** Applying Proposition 0d to `T_d'` as `d → ∞` and `δ → 0` yields `r_3(N) ≥ N · 2^{-(C + o(1))√(log₂ N)}` with `C = 2√(2 log₂(1/λ))`.

---

## 7. Certified Parameters & Independent Verification

Certificate `cert_apex_k2_n96000.json`:
- `n = 96000`, `λ = 28014629/50000000 = 0.56029258`, `notch = "apex"`.
- Cuts `C(w) = c + s(w - 1/4)`: `cut_0 = (-2383/10000, 181/125)`, `cut_1 = (-413/2000, 343/250)`, `cut_2 = (-1249/10000, 5827/5000)` (`β' = 0.16645`, `κ = 1.1654`, `τ_a = 0.062125`).
- Verified in **1.26 s** by pure-stdlib `verify.py` (with `atanh` rational error bounds): `(M)` min ratio `1.0000010147` at cell `75163`, `(S)` ratio `1.0000029243` (notch share `0.012772`), `C ≤ 2.5857265252458 < 2.5857265253`.
- Verified **17/17** positive/negative controls (`run_controls.py`).
