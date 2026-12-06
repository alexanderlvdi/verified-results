import Mathlib.Tactic
import Mathlib.Analysis.Convex.Function

/-!
# Behrend Constant `C ≤ 2.5857265253` — Core Algebraic, Order, and Reducibility Lemmas

Machine-checked formalization of the algebraic, order-theoretic, and quadratic-certificate
core of:
- `PROOF_AFFINE_POTENTIAL.md`: Lemma 1(a) (affine cut admissibility), Lemma 2 (chart midpoint),
  Theorem B (block admissibility step)
- `PROOF_NOTCH2.md`: Facts (F1)–(F4), Theorem N2 (Cases 1–3), quadratic `P(ω)` cellwise notch bound
- Foundation interval lemma (`lem:interval` of Elsholtz–Roth, arXiv:2611.40206)

Zero `sorry`, zero custom axioms.
-/

namespace BehrendNotch

noncomputable section

open Real

/-- Half-fractional representative in `[0, 1/2)` with `x - hf x ∈ (1/2) * ℤ`. -/
def hf (x : ℝ) : ℝ :=
  if x < 1 / 2 then x else x - 1 / 2

lemma hf_mem {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x < 1) : 0 ≤ hf x ∧ hf x < 1 / 2 := by
  unfold hf
  split_ifs with h <;> constructor <;> linarith

lemma hf_shift {x : ℝ} (_hx0 : 0 ≤ x) (_hx1 : x < 1) :
    x - hf x = 0 ∨ x - hf x = 1 / 2 := by
  unfold hf
  split_ifs with h
  · left; ring
  · right; ring

/-- `lem:interval` (Elsholtz–Roth): If `hf x, hf y, hf z ∈ [a, a + ℓ)` with `ℓ ≤ 1/4`
    and `[a, a + ℓ) ⊆ [0, 1/2)`, and `x + z - 2*y` is an integer, then `x` and `z` lie in
    the same half of `[0, 1)` (`x - hf x = z - hf z`) and `hf y = (hf x + hf z)/2`. -/
theorem lem_interval {x y z a ℓ : ℝ}
    (hx0 : 0 ≤ x) (hx1 : x < 1) (hy0 : 0 ≤ y) (hy1 : y < 1) (hz0 : 0 ≤ z) (hz1 : z < 1)
    (hℓ : ℓ ≤ 1 / 4)
    (hIx : a ≤ hf x ∧ hf x < a + ℓ)
    (hIy : a ≤ hf y ∧ hf y < a + ℓ)
    (hIz : a ≤ hf z ∧ hf z < a + ℓ)
    (hcong : ∃ k : ℤ, x + z - 2 * y = k) :
    (x - hf x = z - hf z) ∧ hf y = (hf x + hf z) / 2 := by
  rcases hcong with ⟨k, hk⟩
  have hDiff_lo : -(1 / 2 : ℝ) < hf x + hf z - 2 * hf y := by linarith
  have hDiff_hi : hf x + hf z - 2 * hf y < 1 / 2 := by linarith
  have int_in_half : ∀ (m : ℤ), -(1 / 2 : ℝ) < m → (m : ℝ) < 1 / 2 → m = 0 := by
    intro m h1 h2
    have h1' : (-1 : ℤ) < 2 * m := by exact_mod_cast (by push_cast; linarith : (-1 : ℝ) < ((2 * m : ℤ) : ℝ))
    have h2' : 2 * m < (1 : ℤ) := by exact_mod_cast (by push_cast; linarith : ((2 * m : ℤ) : ℝ) < 1)
    omega
  have half_not_in_half : ∀ (m : ℤ), ¬ (-(1 / 2 : ℝ) < (m : ℝ) + 1 / 2 ∧ (m : ℝ) + 1 / 2 < 1 / 2) := by
    intro m ⟨h1, h2⟩
    have h1' : (-1 : ℤ) < m := by exact_mod_cast (by linarith : (-1 : ℝ) < m)
    have h2' : m < (0 : ℤ) := by exact_mod_cast (by linarith : (m : ℝ) < 0)
    omega
  rcases hf_shift hx0 hx1 with hx_s | hx_s <;>
  rcases hf_shift hy0 hy1 with hy_s | hy_s <;>
  rcases hf_shift hz0 hz1 with hz_s | hz_s
  · have hm : hf x + hf z - 2 * hf y = ((k : ℤ) : ℝ) := by linarith
    have hk0 := int_in_half k (by linarith) (by linarith)
    subst hk0; simp at hm; constructor <;> linarith
  · exfalso; exact half_not_in_half (k - 1) ⟨by push_cast; linarith, by push_cast; linarith⟩
  · have hm : hf x + hf z - 2 * hf y = ((k + 1 : ℤ) : ℝ) := by push_cast; linarith
    have hk0 := int_in_half (k + 1) (by linarith) (by linarith)
    rw [hk0] at hm; simp at hm; constructor <;> linarith
  · exfalso; exact half_not_in_half k ⟨by linarith, by linarith⟩
  · exfalso; exact half_not_in_half (k - 1) ⟨by push_cast; linarith, by push_cast; linarith⟩
  · have hm : hf x + hf z - 2 * hf y = ((k - 1 : ℤ) : ℝ) := by push_cast; linarith
    have hk0 := int_in_half (k - 1) (by linarith) (by linarith)
    rw [hk0] at hm; simp at hm; constructor <;> linarith
  · exfalso; exact half_not_in_half k ⟨by linarith, by linarith⟩
  · have hm : hf x + hf z - 2 * hf y = ((k : ℤ) : ℝ) := by linarith
    have hk0 := int_in_half k (by linarith) (by linarith)
    subst hk0; simp at hm; constructor <;> linarith

/-! ## Affine Cuts: Lemma 1(a) and Lemma 2 -/

/-- Affine cut `C(w) = c + s*(w - 1/4)`. -/
def affineC (c s w : ℝ) : ℝ := c + s * (w - 1 / 4)

/-- Window top `U(ω) = C(ω + 1/2) = c + s*(ω + 1/4)`. -/
def affineU (c s ω : ℝ) : ℝ := c + s * (ω + 1 / 4)

/-- Window bottom `φ(ω) = max 0 (U(ω) - 1/4)`. -/
def phiCut (c s ω : ℝ) : ℝ := max 0 (affineU c s ω - 1 / 4)

/-- Lemma 1(a): Affine cuts satisfy (A1) with equality. -/
theorem lemma1a_A1 {c s wx wy wz : ℝ} (hw : wx + wz = 2 * wy + 1) :
    affineC c s wx + affineC c s wz = 2 * affineU c s wy := by
  unfold affineC affineU
  rw [show wx = 2 * wy + 1 - wz by linarith]
  ring

/-- Lemma 1(a): Positive-slope boundary checks `U(0) ≥ 0`, `U(1/4) ≤ 1/2` imply (A2) on `[0, 1/4)`. -/
theorem lemma1a_A2 {c s ω : ℝ} (hs : 0 < s)
    (hU0 : 0 ≤ affineU c s 0) (hU14 : affineU c s (1 / 4) ≤ 1 / 2)
    (hω0 : 0 ≤ ω) (hω14 : ω < 1 / 4) :
    0 ≤ affineU c s ω ∧ affineU c s ω ≤ 1 / 2 := by
  unfold affineU at *
  constructor <;> nlinarith

/-- Lemma 1(a): `φ(ω) = max 0 (U(ω) - 1/4)` satisfies (A3) (midpoint convexity). -/
theorem lemma1a_A3 {c s wx wy wz : ℝ} (hw : wx + wz = 2 * wy) :
    2 * phiCut c s wy ≤ phiCut c s wx + phiCut c s wz := by
  unfold phiCut affineU
  have hlin : 2 * (c + s * (wy + 1 / 4) - 1 / 4) =
      (c + s * (wx + 1 / 4) - 1 / 4) + (c + s * (wz + 1 / 4) - 1 / 4) := by
    rw [show wx = 2 * wy - wz by linarith]; ring
  rcases max_cases (0 : ℝ) (c + s * (wy + 1 / 4) - 1 / 4) with ⟨h1, _⟩ | ⟨h1, _⟩
  · rw [h1]
    have hx : 0 ≤ max 0 (c + s * (wx + 1 / 4) - 1 / 4) := le_max_left _ _
    have hz : 0 ≤ max 0 (c + s * (wz + 1 / 4) - 1 / 4) := le_max_left _ _
    linarith
  · rw [h1]
    have hx : c + s * (wx + 1 / 4) - 1 / 4 ≤ max 0 (c + s * (wx + 1 / 4) - 1 / 4) := le_max_right _ _
    have hz : c + s * (wz + 1 / 4) - 1 / 4 ≤ max 0 (c + s * (wz + 1 / 4) - 1 / 4) := le_max_right _ _
    linarith

/-- Lemma 2 (chart lemma for affine windows): If `(τ, ω) = (hf t, hf w)` for three points
    lie in `Ω = {ω < 1/4, φ(ω) ≤ τ < U(ω)}` and `w_x + w_z ≡ 2w_y`, `t_x + t_z ≡ 2t_y (mod 1)`,
    then `ω_x + ω_z = 2ω_y`, `τ_x + τ_z = 2τ_y` (`D = 0`), and `t_x - τ_x = t_z - τ_z`, `w_x - ω_x = w_z - ω_z`. -/
theorem lemma2_affine_chart {c s tx ty tz wx wy wz : ℝ}
    (htx0 : 0 ≤ tx) (htx1 : tx < 1) (hty0 : 0 ≤ ty) (hty1 : ty < 1) (htz0 : 0 ≤ tz) (htz1 : tz < 1)
    (hwx0 : 0 ≤ wx) (hwx1 : wx < 1) (hwy0 : 0 ≤ wy) (hwy1 : wy < 1) (hwz0 : 0 ≤ wz) (hwz1 : wz < 1)
    (hωx : hf wx < 1 / 4) (hωy : hf wy < 1 / 4) (hωz : hf wz < 1 / 4)
    (hτx_lo : phiCut c s (hf wx) ≤ hf tx) (hτx_hi : hf tx < affineU c s (hf wx))
    (hτy_lo : phiCut c s (hf wy) ≤ hf ty) (hτy_hi : hf ty < affineU c s (hf wy))
    (hτz_lo : phiCut c s (hf wz) ≤ hf tz) (hτz_hi : hf tz < affineU c s (hf wz))
    (hw_cong : ∃ kw : ℤ, wx + wz - 2 * wy = kw)
    (ht_cong : ∃ kt : ℤ, tx + tz - 2 * ty = kt) :
    hf wx + hf wz = 2 * hf wy ∧
    hf tx + hf tz = 2 * hf ty ∧
    (tx - hf tx = tz - hf tz) ∧
    (wx - hf wx = wz - hf wz) := by
  have hωx0 := (hf_mem hwx0 hwx1).1
  have hωy0 := (hf_mem hwy0 hwy1).1
  have hωz0 := (hf_mem hwz0 hwz1).1
  have hω_int : (wx - hf wx = wz - hf wz) ∧ hf wy = (hf wx + hf wz) / 2 :=
    lem_interval hwx0 hwx1 hwy0 hwy1 hwz0 hwz1 (le_refl (1 / 4))
      ⟨hωx0, by linarith⟩ ⟨hωy0, by linarith⟩ ⟨hωz0, by linarith⟩ hw_cong
  have hω_eq : hf wx + hf wz = 2 * hf wy := by linarith [hω_int.2]
  have hφ_conv : 2 * phiCut c s (hf wy) ≤ phiCut c s (hf wx) + phiCut c s (hf wz) :=
    lemma1a_A3 hω_eq
  have hU_aff : affineU c s (hf wx) + affineU c s (hf wz) = 2 * affineU c s (hf wy) := by
    unfold affineU; rw [show hf wx = 2 * hf wy - hf wz by linarith]; ring
  have hτx_mem := hf_mem htx0 htx1
  have hτy_mem := hf_mem hty0 hty1
  have hτz_mem := hf_mem htz0 htz1
  have hTD_lo : -(1 : ℝ) < hf tx + hf tz - 2 * hf ty := by linarith [hτx_mem.1, hτz_mem.1, hτy_mem.2]
  have hTD_hi : hf tx + hf tz - 2 * hf ty < 1 := by linarith [hτx_mem.2, hτz_mem.2, hτy_mem.1]
  rcases ht_cong with ⟨kt, hkt⟩
  have hphi_ge : affineU c s (hf wy) - 1 / 4 ≤ phiCut c s (hf wy) := le_max_right _ _
  have hD_not_neg : ¬ (hf tx + hf tz - 2 * hf ty = -(1 / 2)) := by
    intro hD; linarith
  have hD_not_pos : ¬ (hf tx + hf tz - 2 * hf ty = 1 / 2) := by
    intro hD; linarith
  have int_in_unit : ∀ (m : ℤ), -(1 : ℝ) < m → (m : ℝ) < 1 → m = 0 := by
    intro m h1 h2
    have h1' : (-1 : ℤ) < m := by exact_mod_cast h1
    have h2' : m < (1 : ℤ) := by exact_mod_cast h2
    omega
  have half_in_unit : ∀ (m : ℤ), -(1 : ℝ) < (m : ℝ) + 1 / 2 → (m : ℝ) + 1 / 2 < 1 →
      (m : ℝ) + 1 / 2 = -(1 / 2) ∨ (m : ℝ) + 1 / 2 = 1 / 2 := by
    intro m h1 h2
    have h1' : (-2 : ℤ) < m := by exact_mod_cast (by linarith : (-2 : ℝ) < m)
    have h2' : m < (1 : ℤ) := by exact_mod_cast (by linarith : (m : ℝ) < 1)
    have : m = -1 ∨ m = 0 := by omega
    rcases this with rfl | rfl <;> [left; right] <;> norm_num
  rcases hf_shift htx0 htx1 with htx_s | htx_s <;>
  rcases hf_shift hty0 hty1 with hty_s | hty_s <;>
  rcases hf_shift htz0 htz1 with htz_s | htz_s
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt : ℤ) : ℝ) := by linarith
    have hk0 := int_in_unit kt (by linarith) (by linarith)
    subst hk0; simp at hm; exact ⟨hω_eq, by linarith, by linarith, hω_int.1⟩
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt - 1 : ℤ) : ℝ) + 1 / 2 := by push_cast; linarith
    exfalso
    rcases half_in_unit (kt - 1) (by linarith) (by linarith) with h | h <;>
      [exact hD_not_neg (by linarith); exact hD_not_pos (by linarith)]
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt + 1 : ℤ) : ℝ) := by push_cast; linarith
    have hk0 := int_in_unit (kt + 1) (by linarith) (by linarith)
    rw [hk0] at hm; simp at hm; exact ⟨hω_eq, by linarith, by linarith, hω_int.1⟩
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt : ℤ) : ℝ) + 1 / 2 := by linarith
    exfalso
    rcases half_in_unit kt (by linarith) (by linarith) with h | h <;>
      [exact hD_not_neg (by linarith); exact hD_not_pos (by linarith)]
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt - 1 : ℤ) : ℝ) + 1 / 2 := by push_cast; linarith
    exfalso
    rcases half_in_unit (kt - 1) (by linarith) (by linarith) with h | h <;>
      [exact hD_not_neg (by linarith); exact hD_not_pos (by linarith)]
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt - 1 : ℤ) : ℝ) := by push_cast; linarith
    have hk0 := int_in_unit (kt - 1) (by linarith) (by linarith)
    rw [hk0] at hm; simp at hm; exact ⟨hω_eq, by linarith, by linarith, hω_int.1⟩
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt : ℤ) : ℝ) + 1 / 2 := by linarith
    exfalso
    rcases half_in_unit kt (by linarith) (by linarith) with h | h <;>
      [exact hD_not_neg (by linarith); exact hD_not_pos (by linarith)]
  · have hm : hf tx + hf tz - 2 * hf ty = ((kt : ℤ) : ℝ) := by linarith
    have hk0 := int_in_unit kt (by linarith) (by linarith)
    subst hk0; simp at hm; exact ⟨hω_eq, by linarith, by linarith, hω_int.1⟩

/-! ## Apex-Shifted Notch Definitions and Facts (F1)–(F4) (`PROOF_NOTCH2.md`) -/

/-- Notch side conditions (N0) for parameters `(β', κ)`:
    `κ > 0`, `0 ≤ β' ≤ 1/4`, `β' + κ/4 ≤ 1/2`. (Here `β' = c + κ/4`.) -/
structure NotchParams where
  β' : ℝ
  κ : ℝ
  hκ : 0 < κ
  hβ0 : 0 ≤ β'
  hβ14 : β' ≤ 1 / 4
  hU14 : β' + κ / 4 ≤ 1 / 2

namespace NotchParams

def U (p : NotchParams) (ω : ℝ) : ℝ := p.β' + p.κ * ω
def C (p : NotchParams) (w : ℝ) : ℝ := p.β' + p.κ * (w - 1 / 2)
def φ (p : NotchParams) (ω : ℝ) : ℝ := max 0 (p.U ω - 1 / 4)
def ν (ω : ℝ) : ℝ := 1 - 8 * ω
def τa (p : NotchParams) : ℝ := p.φ (1 / 8)
def g_a (p : NotchParams) (ω : ℝ) : ℝ :=
  ((1 - 8 * ω) * (p.β' - p.κ * ω) + 16 * ω * p.τa) / (1 + 8 * ω)
def θ (p : NotchParams) (τ ω : ℝ) : ℝ := p.τa + (τ - p.τa) / ν ω
def m_pt (p : NotchParams) (t ω : ℝ) : ℝ := (p.β' + t - p.κ * ω) / 2
def ℓ (p : NotchParams) (k τ ω : ℝ) : ℝ := (τ - p.τa) - (k - p.τa) * ν ω

lemma τa_nonneg (p : NotchParams) : 0 ≤ p.τa := le_max_left _ _

lemma τa_lt_quarter (p : NotchParams) : p.τa < 1 / 4 := by
  unfold τa φ U
  have h1 : p.β' + p.κ * (1 / 8) - 1 / 4 < 1 / 4 := by linarith [p.hκ, p.hU14]
  exact max_lt (by norm_num) h1

lemma τa_le_mid (p : NotchParams) : p.τa ≤ p.β' + p.κ / 8 := by
  unfold τa φ U
  have h1 : p.β' + p.κ * (1 / 8) - 1 / 4 ≤ p.β' + p.κ / 8 := by linarith
  exact max_le (by linarith [p.hβ0, p.hκ]) h1

/-- Fact (F1): `g_a(ω) ≤ U(ω)` for `0 ≤ ω`. -/
theorem fact_F1 (p : NotchParams) {ω : ℝ} (hω0 : 0 ≤ ω) :
    p.g_a ω ≤ p.U ω := by
  unfold g_a U
  have hden : 0 < 1 + 8 * ω := by linarith
  rw [div_le_iff₀ hden]
  have hτ : 8 * p.β' + p.κ - 8 * p.τa ≥ 0 := by linarith [p.τa_le_mid]
  nlinarith

/-- Fact (F2a): For any chart point `(τ, ω)` with `φ(ω) ≤ τ` and `ω < 1/8`:
    `τ - τ_a ≥ -(κ/8) * ν(ω)`. -/
theorem fact_F2a (p : NotchParams) {τ ω : ℝ} (hφ : p.φ ω ≤ τ) (hω : ω < 1 / 8) :
    -(p.κ / 8) * ν ω ≤ τ - p.τa := by
  unfold τa φ U ν at *
  rcases max_cases (0 : ℝ) (p.β' + p.κ * (1 / 8) - 1 / 4) with ⟨h1, _⟩ | ⟨h1, _⟩
  · rw [h1]
    have hτ0 : 0 ≤ τ := le_trans (le_max_left _ _) hφ
    have hν : 0 < 1 - 8 * ω := by linarith
    nlinarith [p.hκ]
  · rw [h1]
    have hU : p.β' + p.κ * ω - 1 / 4 ≤ τ := le_trans (le_max_right _ _) hφ
    linarith

/-- Fact (F2b): For `ω ≥ 1/8` and `φ(ω) ≤ τ`:
    if `τ_a > 0` then `τ - τ_a ≥ -(κ/8) * ν(ω)`; if `τ_a = 0` then `τ - τ_a = τ ≥ 0`. -/
theorem fact_F2b (p : NotchParams) {τ ω : ℝ} (hφ : p.φ ω ≤ τ) (_hω : 1 / 8 ≤ ω) :
    (0 < p.τa → -(p.κ / 8) * ν ω ≤ τ - p.τa) ∧ (p.τa = 0 → 0 ≤ τ - p.τa) := by
  unfold τa φ U ν at *
  constructor
  · intro hpos
    have hmax : p.β' + p.κ * (1 / 8) - 1 / 4 > 0 := by
      by_contra hle; push Not at hle
      have : max (0 : ℝ) (p.β' + p.κ * (1 / 8) - 1 / 4) = 0 := max_eq_left hle
      linarith
    rw [max_eq_right (le_of_lt hmax)]
    have hU : p.β' + p.κ * ω - 1 / 4 ≤ τ := le_trans (le_max_right _ _) hφ
    linarith
  · intro hz
    rw [hz]
    have hτ0 : 0 ≤ τ := le_trans (le_max_left _ _) hφ
    linarith

/-- Fan coordinate lower bound: for `ω < 1/8`, `θ(τ, ω) ≥ τ_a - κ/8`, and if `τ_a = 0` then `θ ≥ 0`. -/
theorem theta_lower (p : NotchParams) {τ ω : ℝ} (hφ : p.φ ω ≤ τ) (hω : ω < 1 / 8) :
    p.τa - p.κ / 8 ≤ p.θ τ ω ∧ (p.τa = 0 → 0 ≤ p.θ τ ω) := by
  unfold θ
  have hν : 0 < ν ω := by unfold ν; linarith
  have h2a := p.fact_F2a hφ hω
  constructor
  · have hdiv : -(p.κ / 8) ≤ (τ - p.τa) / ν ω := (le_div_iff₀ hν).mpr (by linarith)
    linarith
  · intro hz
    rw [hz, zero_add, sub_zero]
    have hτ0 : 0 ≤ τ := le_trans (le_max_left _ _) hφ
    exact div_nonneg hτ0 (le_of_lt hν)

/-- Fact (F3a): For `ω < 1/8`, `ℓ_k(τ, ω) = ν(ω) * (θ(τ, ω) - k)`. -/
theorem fact_F3_low (p : NotchParams) {k τ ω : ℝ} (hω : ω < 1 / 8) :
    p.ℓ k τ ω = ν ω * (p.θ τ ω - k) := by
  unfold ℓ θ
  have hν : ν ω ≠ 0 := by unfold ν; linarith
  field_simp
  ring

/-- Fact (F3b): If `k ≥ τ_a - κ/8` (and `k ≥ 0` when `τ_a = 0`), then `ℓ_k(τ, ω) ≥ 0`
    at every chart point with `ω ≥ 1/8` and `φ(ω) ≤ τ`. -/
theorem fact_F3_high (p : NotchParams) {k τ ω : ℝ} (hφ : p.φ ω ≤ τ) (hω : 1 / 8 ≤ ω)
    (hk1 : p.τa - p.κ / 8 ≤ k) (hk0 : p.τa = 0 → 0 ≤ k) :
    0 ≤ p.ℓ k τ ω := by
  unfold ℓ
  have hν : ν ω ≤ 0 := by unfold ν; linarith
  have h2b := p.fact_F2b hφ hω
  rcases eq_or_lt_of_le p.τa_nonneg with hz | hpos
  · have hτ := h2b.2 hz.symm
    have hk := hk0 hz.symm
    nlinarith
  · have hτ := h2b.1 hpos
    nlinarith

/-- Fact (F4): For `0 ≤ ω < 1/8`, `t < g_a(ω) ↔ θ(t, ω) < m(t, ω)`. -/
theorem fact_F4 (p : NotchParams) {t ω : ℝ} (hω0 : 0 ≤ ω) (hω18 : ω < 1 / 8) :
    t < p.g_a ω ↔ p.θ t ω < p.m_pt t ω := by
  unfold g_a θ m_pt ν
  have h1 : 0 < 1 + 8 * ω := by linarith
  have h2 : 0 < 1 - 8 * ω := by linarith
  rw [lt_div_iff₀ h1]
  have hequiv : p.τa + (t - p.τa) / (1 - 8 * ω) < (p.β' + t - p.κ * ω) / 2 ↔
      (t - p.τa) / (1 - 8 * ω) < (p.β' + t - p.κ * ω) / 2 - p.τa := by
    constructor <;> intro h <;> linarith
  rw [hequiv, div_lt_iff₀ h2]
  constructor <;> intro h <;> nlinarith

/-! ## Quadratic `P(ω)` Certificate Bound (`PROOF_NOTCH2.md` §4) -/

/-- `P(ω) = 8κω² - (8β' + κ - 16τ_a + 8t_1)ω + (β' - t_1)`. -/
def notchQuad (p : NotchParams) (t1 ω : ℝ) : ℝ :=
  8 * p.κ * ω ^ 2 - (8 * p.β' + p.κ - 16 * p.τa + 8 * t1) * ω + (p.β' - t1)

theorem notchQuad_equiv (p : NotchParams) {t1 ω : ℝ} (hω : 0 ≤ ω) :
    t1 ≤ p.g_a ω ↔ 0 ≤ p.notchQuad t1 ω := by
  unfold g_a notchQuad
  have hden : 0 < 1 + 8 * ω := by linarith
  rw [le_div_iff₀ hden]
  constructor <;> intro h <;> nlinarith

theorem notchQuad_nonneg_of_disc_nonpos (p : NotchParams) {t1 ω : ℝ}
    (hdisc : (8 * p.β' + p.κ - 16 * p.τa + 8 * t1) ^ 2 - 4 * (8 * p.κ) * (p.β' - t1) ≤ 0) :
    0 ≤ p.notchQuad t1 ω := by
  unfold notchQuad
  have hκ : 0 < 8 * p.κ := by linarith [p.hκ]
  have hsq : 0 ≤ (16 * p.κ * ω - (8 * p.β' + p.κ - 16 * p.τa + 8 * t1)) ^ 2 := sq_nonneg _
  nlinarith

theorem notchQuad_nonneg_outer_roots (p : NotchParams) {t1 lo hi su ω : ℝ}
    (_hdisc : 0 ≤ (8 * p.β' + p.κ - 16 * p.τa + 8 * t1) ^ 2 - 4 * (8 * p.κ) * (p.β' - t1))
    (hsu : (8 * p.β' + p.κ - 16 * p.τa + 8 * t1) ^ 2 - 4 * (8 * p.κ) * (p.β' - t1) ≤ su ^ 2)
    (hsu0 : 0 ≤ su)
    (hlo : lo = ((8 * p.β' + p.κ - 16 * p.τa + 8 * t1) - su) / (2 * (8 * p.κ)))
    (hhi : hi = ((8 * p.β' + p.κ - 16 * p.τa + 8 * t1) + su) / (2 * (8 * p.κ)))
    (hω : ω ≤ lo ∨ hi ≤ ω) :
    0 ≤ p.notchQuad t1 ω := by
  unfold notchQuad
  set a1 := 8 * p.β' + p.κ - 16 * p.τa + 8 * t1
  set a2 := 8 * p.κ
  have ha2 : 0 < a2 := by dsimp [a2]; linarith [p.hκ]
  have hprod : 0 ≤ (2 * a2 * ω - (a1 - su)) * (2 * a2 * ω - (a1 + su)) := by
    rcases hω with h1 | h2
    · have ha : ω * (2 * a2) ≤ a1 - su := (le_div_iff₀ (by linarith)).mp (hlo ▸ h1)
      exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith [hsu0])
    · have hb : a1 + su ≤ ω * (2 * a2) := (div_le_iff₀ (by linarith)).mp (hhi ▸ h2)
      exact mul_nonneg (by linarith [hsu0]) (by linarith)
  have hkey : (2 * a2 * ω - (a1 - su)) * (2 * a2 * ω - (a1 + su)) ≤
      4 * a2 * (a2 * ω ^ 2 - a1 * ω + (p.β' - t1)) := by
    nlinarith [hsu]
  nlinarith

/-! ## Theorem N2: Reducibility Cases 1, 2, 3 -/

/-- Theorem N2, Case 1: If `x, z ∈ H` (`w_x, w_z ∈ [1/4, 3/4)`, `t_x ≥ C(w_x)`, `t_z ≥ C(w_z)`, `t_x, t_z < 3/4`)
    and `y ∈ L ∪ N_a` (`τ_y < U(ω_y)`, `ω_y ∈ [0, 1/4)`) with `w_x + w_z ≡ 2w_y`, `t_x + t_z ≡ 2t_y (mod 1)`,
    then `t_x + t_z = 2*τ_y + 1` and `τ_y < 1/4`. -/
theorem thmN2_case1 (p : NotchParams) {wx wy wz tx ty tz : ℝ}
    (hwx0 : 1 / 4 ≤ wx) (hwx1 : wx < 3 / 4)
    (hwz0 : 1 / 4 ≤ wz) (hwz1 : wz < 3 / 4)
    (hwy0 : 0 ≤ wy) (hwy1 : wy < 1)
    (hωy_mem : 0 ≤ hf wy ∧ hf wy < 1 / 4)
    (htx1 : tx < 3 / 4) (htz1 : tz < 3 / 4)
    (hty0 : 0 ≤ ty) (hty1 : ty < 1)
    (hcutx : p.C wx ≤ tx) (hcutz : p.C wz ≤ tz)
    (hτy_hi : hf ty < p.U (hf wy))
    (hw_cong : ∃ kw : ℤ, wx + wz - 2 * wy = kw)
    (ht_cong : ∃ kt : ℤ, tx + tz - 2 * ty = kt) :
    tx + tz = 2 * hf ty + 1 ∧ hf ty < 1 / 4 := by
  rcases hw_cong with ⟨kw, hkw⟩
  have hCsum : ∀ (_ : wx + wz = 2 * hf wy + 1), p.C wx + p.C wz = 2 * p.U (hf wy) := by
    intro h; unfold C U; rw [show wx = 2 * hf wy + 1 - wz by linarith]; ring
  have h_finish : ∀ (hw_eq : wx + wz = 2 * hf wy + 1),
      tx + tz = 2 * hf ty + 1 ∧ hf ty < 1 / 4 := by
    intro hw_eq
    have hC := hCsum hw_eq
    have hτy0 : 0 ≤ hf ty := (hf_mem hty0 hty1).1
    rcases ht_cong with ⟨kt, hkt⟩
    rcases hf_shift hty0 hty1 with hty_s | hty_s
    · have hkt1 : tx + tz - 2 * hf ty = (kt : ℝ) := by linarith
      have ht_bounds : 0 < tx + tz - 2 * hf ty ∧ tx + tz - 2 * hf ty < 3 / 2 := by
        constructor <;> linarith
      have hkt_eq : kt = 1 := by
        have h1 : (0 : ℤ) < kt := by exact_mod_cast (by linarith : (0 : ℝ) < kt)
        have h2 : 2 * kt < (3 : ℤ) := by exact_mod_cast (by linarith : 2 * (kt : ℝ) < 3)
        omega
      subst hkt_eq; simp at hkt1; constructor <;> linarith
    · have hkt1 : tx + tz - 2 * hf ty = (kt : ℝ) + 1 := by linarith
      have ht_bounds : 0 < tx + tz - 2 * hf ty ∧ tx + tz - 2 * hf ty < 3 / 2 := by
        constructor <;> linarith
      have hkt_eq : kt = 0 := by
        have h1 : (-1 : ℤ) < kt := by exact_mod_cast (by linarith : (-1 : ℝ) < kt)
        have h2 : 2 * kt < (1 : ℤ) := by exact_mod_cast (by linarith : 2 * (kt : ℝ) < 1)
        omega
      subst hkt_eq; simp at hkt1; constructor <;> linarith
  rcases hf_shift hwy0 hwy1 with hwy_s | hwy_s
  · have hkw1 : wx + wz - 2 * hf wy = (kw : ℝ) := by linarith
    have hlt : (0 : ℝ) < kw ∧ (kw : ℝ) < 3 / 2 := by constructor <;> linarith [hωy_mem.1, hωy_mem.2]
    have hkw_eq : kw = 1 := by
      have h1 : (0 : ℤ) < kw := by exact_mod_cast hlt.1
      have h2 : 2 * kw < (3 : ℤ) := by exact_mod_cast (by linarith : 2 * (kw : ℝ) < 3)
      omega
    subst hkw_eq; simp at hkw1; exact h_finish (by linarith)
  · have hkw1 : wx + wz - 2 * hf wy = (kw : ℝ) + 1 := by linarith
    have hlt : (0 : ℝ) < (kw : ℝ) + 1 ∧ (kw : ℝ) + 1 < 3 / 2 := by
      constructor <;> linarith [hωy_mem.1, hωy_mem.2]
    have hkw_eq : kw = 0 := by
      have h1 : (-1 : ℤ) < kw := by exact_mod_cast (by linarith : (-1 : ℝ) < kw)
      have h2 : 2 * kw < (1 : ℤ) := by exact_mod_cast (by linarith : 2 * (kw : ℝ) < 1)
      omega
    subst hkw_eq; simp at hkw1; exact h_finish (by linarith)

/-- Fan order strictly-before relation on chart points `(τ, ω)` in `Ω`. -/
def fanLt (p : NotchParams) (τ1 ω1 τ2 ω2 : ℝ) : Prop :=
  (ω1 < 1 / 8 ∧ 1 / 8 ≤ ω2) ∨
  (ω1 < 1 / 8 ∧ ω2 < 1 / 8 ∧ (p.θ τ1 ω1 < p.θ τ2 ω2 ∨ (p.θ τ1 ω1 = p.θ τ2 ω2 ∧ ω1 < ω2))) ∨
  (1 / 8 ≤ ω1 ∧ 1 / 8 ≤ ω2 ∧ (ω1 < ω2 ∨ (ω1 = ω2 ∧ τ1 < τ2)))

/-- Theorem N2, Case 2 separation: If `(τ_x, ω_x) ≠ (τ_z, ω_z)` lie in `Ω` with midpoint `(τ_y, ω_y)`,
    then either `x` or `z` precedes `y` in the fan order. -/
theorem thmN2_case2_fan (p : NotchParams) {τx ωx τy ωy τz ωz : ℝ}
    (hφx : p.φ ωx ≤ τx) (hφy : p.φ ωy ≤ τy) (hφz : p.φ ωz ≤ τz)
    (hω_mid : ωx + ωz = 2 * ωy) (hτ_mid : τx + τz = 2 * τy)
    (hne : τx ≠ τz ∨ ωx ≠ ωz) :
    p.fanLt τx ωx τy ωy ∨ p.fanLt τz ωz τy ωy := by
  by_cases hy : ωy < 1 / 8
  · set k := p.θ τy ωy
    have hk1 : p.τa - p.κ / 8 ≤ k := (p.theta_lower hφy hy).1
    have hk0 : p.τa = 0 → 0 ≤ k := (p.theta_lower hφy hy).2
    have hℓy : p.ℓ k τy ωy = 0 := by
      rw [p.fact_F3_low hy]; simp [k]
    have hℓ_sum : p.ℓ k τx ωx + p.ℓ k τz ωz = 0 := by
      unfold ℓ ν at *
      rw [show ωx = 2 * ωy - ωz by linarith, show τx = 2 * τy - τz by linarith]
      linarith
    by_cases hneg : p.ℓ k τx ωx < 0
    · left
      have hx_lt : ωx < 1 / 8 := by
        by_contra hge; push Not at hge
        linarith [p.fact_F3_high hφx hge hk1 hk0]
      rw [p.fact_F3_low hx_lt] at hneg
      have hνx : 0 < ν ωx := by unfold ν; linarith
      have hθ : p.θ τx ωx < k := by nlinarith
      exact Or.inr (Or.inl ⟨hx_lt, hy, Or.inl hθ⟩)
    · push Not at hneg
      by_cases hpos : 0 < p.ℓ k τx ωx
      · right
        have hℓz : p.ℓ k τz ωz < 0 := by linarith
        have hz_lt : ωz < 1 / 8 := by
          by_contra hge; push Not at hge
          linarith [p.fact_F3_high hφz hge hk1 hk0]
        rw [p.fact_F3_low hz_lt] at hℓz
        have hνz : 0 < ν ωz := by unfold ν; linarith
        have hθ : p.θ τz ωz < k := by nlinarith
        exact Or.inr (Or.inl ⟨hz_lt, hy, Or.inl hθ⟩)
      · have hℓx0 : p.ℓ k τx ωx = 0 := by linarith
        have hℓz0 : p.ℓ k τz ωz = 0 := by linarith
        have hωne : ωx ≠ ωz := by
          intro heq
          have hτeq : τx = τz := by
            unfold ℓ ν at hℓx0 hℓz0
            rw [heq] at hℓx0
            linarith
          rcases hne with h | h <;> contradiction
        rcases lt_or_gt_of_ne hωne with hlt | hgt
        · left
          have hx_lt : ωx < 1 / 8 := by linarith
          rw [p.fact_F3_low hx_lt] at hℓx0
          have hνx : 0 < ν ωx := by unfold ν; linarith
          have hθ : p.θ τx ωx = k := by nlinarith
          exact Or.inr (Or.inl ⟨hx_lt, hy, Or.inr ⟨hθ, by linarith⟩⟩)
        · right
          have hz_lt : ωz < 1 / 8 := by linarith
          rw [p.fact_F3_low hz_lt] at hℓz0
          have hνz : 0 < ν ωz := by unfold ν; linarith
          have hθ : p.θ τz ωz = k := by nlinarith
          exact Or.inr (Or.inl ⟨hz_lt, hy, Or.inr ⟨hθ, by linarith⟩⟩)
  · push Not at hy
    by_cases hωne : ωx = ωz
    · have hωxy : ωx = ωy := by linarith
      have hωzy : ωz = ωy := by linarith
      have hτne : τx ≠ τz := by rcases hne with h | h; exact h; contradiction
      rcases lt_or_gt_of_ne hτne with hlt | hgt
      · left; exact Or.inr (Or.inr ⟨by linarith, hy, Or.inr ⟨hωxy, by linarith⟩⟩)
      · right; exact Or.inr (Or.inr ⟨by linarith, hy, Or.inr ⟨hωzy, by linarith⟩⟩)
    · rcases lt_or_gt_of_ne hωne with hlt | hgt
      · left
        have hx_lt : ωx < ωy := by linarith
        by_cases hx18 : ωx < 1 / 8
        · exact Or.inl ⟨hx18, hy⟩
        · push Not at hx18; exact Or.inr (Or.inr ⟨hx18, hy, Or.inl hx_lt⟩)
      · right
        have hz_lt : ωz < ωy := by linarith
        by_cases hz18 : ωz < 1 / 8
        · exact Or.inl ⟨hz18, hy⟩
        · push Not at hz18; exact Or.inr (Or.inr ⟨hz18, hy, Or.inl hz_lt⟩)

/-- Theorem N2, Case 3 (`x ∈ L`, `z ∈ H`): `x` precedes `y` in fan order. -/
theorem thmN2_case3_L {wx wy wz : ℝ}
    (hwx0 : 0 ≤ wx) (hwx14 : wx < 1 / 4)
    (hωy0 : 0 ≤ hf wy) (hωy14 : hf wy < 1 / 4)
    (hwy0 : 0 ≤ wy) (hwy1 : wy < 1)
    (hwz14 : 1 / 4 ≤ wz) (hwz34 : wz < 3 / 4)
    (hw_cong : ∃ kw : ℤ, wx + wz - 2 * wy = kw) :
    (wx < 1 / 8 ∧ 1 / 8 ≤ hf wy) ∨ (1 / 8 ≤ wx ∧ 1 / 8 ≤ hf wy ∧ wx < hf wy) := by
  rcases hw_cong with ⟨kw, hkw⟩
  rcases hf_shift hwy0 hwy1 with hwy_s | hwy_s
  · have heq : wz - (2 * hf wy - wx) = (kw : ℝ) := by linarith
    have hbounds : -(1 / 4 : ℝ) < 2 * hf wy - wx ∧ 2 * hf wy - wx < 1 / 2 := by constructor <;> linarith
    have hkw0 : kw = 0 := by
      have h1 : (-1 : ℤ) < kw := by exact_mod_cast (by linarith : (-1 : ℝ) < kw)
      have h2 : kw < (1 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 1)
      omega
    subst hkw0; simp at heq
    have hy18 : 1 / 8 ≤ hf wy := by linarith
    have hxy : wx < hf wy := by linarith
    by_cases hx18 : wx < 1 / 8
    · exact Or.inl ⟨hx18, hy18⟩
    · push Not at hx18; exact Or.inr ⟨hx18, hy18, hxy⟩
  · have heq : wz - (2 * hf wy - wx) = (kw : ℝ) + 1 := by linarith
    have hbounds : -(1 / 4 : ℝ) < 2 * hf wy - wx ∧ 2 * hf wy - wx < 1 / 2 := by constructor <;> linarith
    have hkw1 : kw = -1 := by
      have h1 : (-2 : ℤ) < kw := by exact_mod_cast (by linarith : (-2 : ℝ) < kw)
      have h2 : kw < (0 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 0)
      omega
    subst hkw1; simp at heq
    have hy18 : 1 / 8 ≤ hf wy := by linarith
    have hxy : wx < hf wy := by linarith
    by_cases hx18 : wx < 1 / 8
    · exact Or.inl ⟨hx18, hy18⟩
    · push Not at hx18; exact Or.inr ⟨hx18, hy18, hxy⟩

/-- Theorem N2, Case 3 (`x ∈ N_a`, `z ∈ H`):
    Under `ω_x, ω_y < 1/8` and `θ(y) ≤ θ(x)`, the cut `t_z ≥ C(w_z)` forces `τ_x ≥ g_a(ω_x)`,
    contradicting `τ_x < g_a(ω_x)`. -/
theorem thmN2_case3_Na (p : NotchParams) {ωx wy wz τx ty tz : ℝ}
    (hωx0 : 0 ≤ ωx) (hωx18 : ωx < 1 / 8)
    (hwy0 : 0 ≤ wy) (hwy1 : wy < 1)
    (hωy0 : 0 ≤ hf wy) (hωy18 : hf wy < 1 / 8)
    (hw_cong : ∃ kw : ℤ, (ωx + 1 / 2) + wz - 2 * wy = kw)
    (hwz14 : 1 / 4 ≤ wz) (hwz34 : wz < 3 / 4)
    (hτx0 : 0 ≤ τx) (hτx14 : τx < 1 / 4) (hφx : p.φ ωx ≤ τx)
    (hty0 : 0 ≤ ty) (hty1 : ty < 1)
    (htz0 : 0 ≤ tz) (htz34 : tz < 3 / 4)
    (ht_cong : ∃ kt : ℤ, τx + tz - 2 * ty = kt)
    (hcutz : p.C wz ≤ tz)
    (hfan : p.θ (hf ty) (hf wy) ≤ p.θ τx ωx) :
    p.g_a ωx ≤ τx := by
  set ωy := hf wy
  -- 1. `w_z = 2*ω_y - ω_x + 1/2`
  rcases hw_cong with ⟨kw, hkw⟩
  have hw_eq : wz = 2 * ωy - ωx + 1 / 2 := by
    rcases hf_shift hwy0 hwy1 with hwy_s | hwy_s
    · have heq : (ωx + 1 / 2) + wz - 2 * ωy = (kw : ℝ) := by linarith
      have h1 : (0 : ℤ) < kw := by exact_mod_cast (by linarith : (0 : ℝ) < kw)
      have h2 : kw < (2 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 2)
      have hkw1 : kw = 1 := by omega
      subst hkw1; linarith
    · have heq : (ωx + 1 / 2) + wz - 2 * ωy = (kw : ℝ) + 1 := by linarith
      have h1 : (-1 : ℤ) < kw := by exact_mod_cast (by linarith : (-1 : ℝ) < kw)
      have h2 : kw < (1 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 1)
      have hkw0 : kw = 0 := by omega
      subst hkw0; linarith
  -- 2. `t_z = 2*τ_y - τ_x` where `τ_y = hf ty`
  set τy := hf ty
  have hτy_mem := hf_mem hty0 hty1
  have ht_eq : tz = 2 * τy - τx := by
    rcases ht_cong with ⟨kt, hkt⟩
    rcases hf_shift hty0 hty1 with hty_s | hty_s
    · have heq : tz - (2 * τy - τx) = (kt : ℝ) := by linarith
      have h1 : (-1 : ℤ) < kt := by exact_mod_cast (by linarith : (-1 : ℝ) < kt)
      have h2 : kt < (1 : ℤ) := by exact_mod_cast (by linarith : (kt : ℝ) < 1)
      have hkt0 : kt = 0 := by omega
      subst hkt0; simp at heq; linarith
    · have heq : tz - (2 * τy - τx) = (kt : ℝ) + 1 := by linarith
      have h1 : (-2 : ℤ) < kt := by exact_mod_cast (by linarith : (-2 : ℝ) < kt)
      have h2 : kt < (0 : ℤ) := by exact_mod_cast (by linarith : (kt : ℝ) < 0)
      have hkt1 : kt = -1 := by omega
      subst hkt1; norm_num at heq; linarith
  -- 3. Algebraic elimination using `k = θ(τ_x, ω_x) ≥ τ_a - κ/8`
  set k := p.θ τx ωx
  have hk : p.τa - p.κ / 8 ≤ k := (p.theta_lower hφx hωx18).1
  have hνx : 0 < ν ωx := by unfold ν; linarith
  have hνy : 0 < ν ωy := by unfold ν; linarith
  have hτy_ub : τy ≤ p.τa + (k - p.τa) * ν ωy := by
    have h1 : (τy - p.τa) / ν ωy ≤ k - p.τa := by
      have : p.θ τy ωy ≤ k := hfan
      unfold θ at this; linarith
    have := (div_le_iff₀ hνy).mp h1
    linarith
  have hτx_eq : τx = p.τa + (k - p.τa) * ν ωx := by
    have hk_def : k = p.τa + (τx - p.τa) / ν ωx := rfl
    have h1 : k - p.τa = (τx - p.τa) / ν ωx := by linarith
    have h2 := (eq_div_iff (ne_of_gt hνx)).mp h1
    linarith
  have hcut_rew : p.β' + p.κ * (2 * ωy - ωx) ≤ 2 * τy - τx := by
    rw [← ht_eq]
    have : p.C wz = p.β' + p.κ * (2 * ωy - ωx) := by
      unfold C; rw [hw_eq]; ring
    linarith
  have h_elim : p.β' - p.κ * ωx + 2 * ωy * (p.κ + 8 * (k - p.τa)) ≤
      p.τa + (k - p.τa) * (1 + 8 * ωx) := by
    unfold ν at hτy_ub hτx_eq
    nlinarith
  have h_drop : 0 ≤ 2 * ωy * (p.κ + 8 * (k - p.τa)) := by
    apply mul_nonneg (by linarith)
    linarith
  have h_main : p.β' - p.κ * ωx ≤ p.τa + (k - p.τa) * (1 + 8 * ωx) := by linarith
  have h_mul : (p.β' - p.κ * ωx) * ν ωx ≤ (p.τa + (k - p.τa) * (1 + 8 * ωx)) * ν ωx :=
    mul_le_mul_of_nonneg_right h_main (le_of_lt hνx)
  have hk_mul : (k - p.τa) * ν ωx = τx - p.τa := by linarith
  have h_num : (1 - 8 * ωx) * (p.β' - p.κ * ωx) + 16 * ωx * p.τa ≤ τx * (1 + 8 * ωx) := by
    have hid : (p.τa + (k - p.τa) * (1 + 8 * ωx)) * ν ωx =
        p.τa * (1 - 8 * ωx) + ((k - p.τa) * ν ωx) * (1 + 8 * ωx) := by
      unfold ν; ring
    rw [hid, hk_mul] at h_mul
    unfold ν at h_mul
    linarith
  unfold g_a
  exact (div_le_iff₀ (by linarith)).mpr h_num

end NotchParams

end

end BehrendNotch
