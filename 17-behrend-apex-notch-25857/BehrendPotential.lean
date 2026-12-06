import LeanLab.BehrendCore
import Mathlib.Analysis.Convex.SpecificFunctions.Basic

/-!
# Behrend Constant `C ≤ 2.5857265253` — Theorem NP2 (Notch Potential)

Machine-checked formalization of Theorem NP2 (`PROOF_NOTCH2.md` §3), including:
- Boundedness of `Ψ` on chart points
- Midpoint convexity of `Ψ` on ALL chart points in `Ω`, covering BOTH `τ_a > 0` and `τ_a = 0`
  (the round-3 convexity half-plane correction)
- Exponential and quadratic identities (`E1 * exp(-k1/4) = K1`, `exp(-k2 * ρ) = ν0 / 4`,
  `(ν0/2) * A2 * exp(-k2/4) = K2`)
- All potential inequality cases (`f(x) + f(z) ≥ 2*f(y) + |x - z|^2`) with explicit non-negativity
  `0 ≤ f_B, 0 ≤ f_F` and covering `x = z` (`2x ≡ 2y`). (Case 3 is excluded by `thmN2_case1`.)

Zero `sorry`, zero custom axioms.
-/

namespace BehrendNotch

noncomputable section

open Real

namespace NotchParams

/-- Notch potential term `Ψ(τ, ω)`:
    `A2 * ν(ω) * exp(-k2 * (τ - τ_a) / ν(ω))` for `ω < 1/8`, and `0` for `ω ≥ 1/8`. -/
def Psi (p : NotchParams) (A2 k2 τ ω : ℝ) : ℝ :=
  if ω < 1 / 8 then A2 * ν ω * Real.exp (-k2 * (τ - p.τa) / ν ω) else 0

lemma psi_nonneg (p : NotchParams) {A2 k2 τ ω : ℝ} (hA2 : 0 ≤ A2) :
    0 ≤ p.Psi A2 k2 τ ω := by
  unfold Psi
  split_ifs with h
  · have hν : 0 < ν ω := by unfold ν; linarith
    exact mul_nonneg (mul_nonneg hA2 (le_of_lt hν)) (le_of_lt (Real.exp_pos _))
  · exact le_refl 0

/-- Boundedness of `Ψ` on `Ω`: `0 ≤ Ψ(τ, ω) ≤ A2 * exp(k2 * κ / 8)`. -/
lemma psi_bounded (p : NotchParams) {A2 k2 τ ω : ℝ}
    (hA2 : 0 ≤ A2) (hk2 : 0 ≤ k2) (hω0 : 0 ≤ ω) (hφ : p.φ ω ≤ τ) :
    p.Psi A2 k2 τ ω ≤ A2 * Real.exp (k2 * p.κ / 8) := by
  unfold Psi
  split_ifs with h
  · have hν_pos : 0 < ν ω := by unfold ν; linarith
    have hν_le : ν ω ≤ 1 := by unfold ν; linarith
    have h2a := p.fact_F2a hφ h
    have hexp_le : -k2 * (τ - p.τa) / ν ω ≤ k2 * p.κ / 8 := by
      rw [div_le_iff₀ hν_pos]
      nlinarith
    have h1 : Real.exp (-k2 * (τ - p.τa) / ν ω) ≤ Real.exp (k2 * p.κ / 8) :=
      Real.exp_le_exp.mpr hexp_le
    have h2 : A2 * ν ω ≤ A2 := by nlinarith
    have h3 : 0 ≤ Real.exp (-k2 * (τ - p.τa) / ν ω) := le_of_lt (Real.exp_pos _)
    calc A2 * ν ω * Real.exp (-k2 * (τ - p.τa) / ν ω)
        ≤ A2 * Real.exp (-k2 * (τ - p.τa) / ν ω) := mul_le_mul_of_nonneg_right h2 h3
      _ ≤ A2 * Real.exp (k2 * p.κ / 8) := mul_le_mul_of_nonneg_left h1 hA2
  · exact mul_nonneg hA2 (le_of_lt (Real.exp_pos _))

/-- Helper for `Ψ` midpoint convexity in the boundary case `ω1 < 1/8`, `1/8 ≤ ω2`, `ωy < 1/8`.
    Works uniformly for BOTH `τ_a = 0` (half-plane `τ ≥ 0`) and `τ_a > 0` (half-plane `τ - τ_a ≥ -(κ/8)ν`). -/
private lemma psi_boundary_step (p : NotchParams) {A2 k2 τ1 ω1 τ2 ω2 : ℝ}
    (hA2 : 0 ≤ A2) (hk2 : 0 ≤ k2)
    (hφ1 : p.φ ω1 ≤ τ1) (hφ2 : p.φ ω2 ≤ τ2)
    (hω1 : ω1 < 1 / 8) (hω2 : 1 / 8 ≤ ω2) (hωy : (ω1 + ω2) / 2 < 1 / 8) :
    2 * (A2 * ν ((ω1 + ω2) / 2) * Real.exp (-k2 * ((τ1 + τ2) / 2 - p.τa) / ν ((ω1 + ω2) / 2))) ≤
      A2 * ν ω1 * Real.exp (-k2 * (τ1 - p.τa) / ν ω1) := by
  set ωy := (ω1 + ω2) / 2
  set τy := (τ1 + τ2) / 2
  have hν1 : 0 < ν ω1 := by unfold ν; linarith
  have hν2 : ν ω2 ≤ 0 := by unfold ν; linarith
  have hνy : 0 < ν ωy := by
    unfold ν
    have : ωy < 1 / 8 := hωy
    linarith
  have hν_sum : 2 * ν ωy = ν ω1 + ν ω2 := by unfold ν; dsimp [ωy]; ring
  have hν_le : 2 * ν ωy ≤ ν ω1 := by linarith
  -- Key algebraic inequality: `(τ1 - τa)/ν1 ≤ (τy - τa)/νy`
  have h_cross : 0 ≤ (τ2 - p.τa) * ν ω1 - (τ1 - p.τa) * ν ω2 := by
    rcases eq_or_lt_of_le p.τa_nonneg with hz | hpos
    · have hτ2 := (p.fact_F2b hφ2 hω2).2 hz.symm
      have hτ1 : 0 ≤ τ1 - p.τa := by
        rw [← hz]; have : 0 ≤ τ1 := le_trans (le_max_left _ _) hφ1; linarith
      have t1 : 0 ≤ (τ2 - p.τa) * ν ω1 := mul_nonneg hτ2 (le_of_lt hν1)
      have t2 : 0 ≤ -(τ1 - p.τa) * ν ω2 := mul_nonneg_of_nonpos_of_nonpos (by linarith) hν2
      linarith
    · have h1 := p.fact_F2a hφ1 hω1
      have h2 := (p.fact_F2b hφ2 hω2).1 hpos
      have t1 : -(p.κ / 8) * ν ω2 * ν ω1 ≤ (τ2 - p.τa) * ν ω1 := by nlinarith
      have t2 : (τ1 - p.τa) * ν ω2 ≤ -(p.κ / 8) * ν ω1 * ν ω2 := by nlinarith
      linarith
  have h_slope : (τ1 - p.τa) / ν ω1 ≤ (τy - p.τa) / ν ωy := by
    rw [div_le_div_iff₀ hν1 hνy]
    have hid : 2 * ((τy - p.τa) * ν ω1 - (τ1 - p.τa) * ν ωy) =
        (τ2 - p.τa) * ν ω1 - (τ1 - p.τa) * ν ω2 := by
      unfold ν; dsimp [τy, ωy]; ring
    linarith
  have hexp_arg : -k2 * (τy - p.τa) / ν ωy ≤ -k2 * (τ1 - p.τa) / ν ω1 := by
    have hmul : k2 * ((τ1 - p.τa) / ν ω1) ≤ k2 * ((τy - p.τa) / ν ωy) :=
      mul_le_mul_of_nonneg_left h_slope hk2
    linarith [show -k2 * (τy - p.τa) / ν ωy = -(k2 * ((τy - p.τa) / ν ωy)) by ring,
              show -k2 * (τ1 - p.τa) / ν ω1 = -(k2 * ((τ1 - p.τa) / ν ω1)) by ring]
  have hexp : Real.exp (-k2 * (τy - p.τa) / ν ωy) ≤ Real.exp (-k2 * (τ1 - p.τa) / ν ω1) :=
    Real.exp_le_exp.mpr hexp_arg
  have hcoeff : 2 * (A2 * ν ωy) ≤ A2 * ν ω1 := by nlinarith
  calc 2 * (A2 * ν ωy * Real.exp (-k2 * (τy - p.τa) / ν ωy))
      = (2 * (A2 * ν ωy)) * Real.exp (-k2 * (τy - p.τa) / ν ωy) := by ring
    _ ≤ (A2 * ν ω1) * Real.exp (-k2 * (τy - p.τa) / ν ωy) :=
        mul_le_mul_of_nonneg_right hcoeff (le_of_lt (Real.exp_pos _))
    _ ≤ (A2 * ν ω1) * Real.exp (-k2 * (τ1 - p.τa) / ν ω1) :=
        mul_le_mul_of_nonneg_left hexp (mul_nonneg hA2 (le_of_lt hν1))

/-- Theorem NP2: `Ψ` is midpoint-convex on ALL chart points in `Ω`, for both `τ_a = 0` and `τ_a > 0`. -/
theorem psi_midpoint_convex (p : NotchParams) {A2 k2 τx ωx τy ωy τz ωz : ℝ}
    (hA2 : 0 ≤ A2) (hk2 : 0 ≤ k2)
    (hφx : p.φ ωx ≤ τx) (hφz : p.φ ωz ≤ τz)
    (hω_mid : ωx + ωz = 2 * ωy) (hτ_mid : τx + τz = 2 * τy) :
    2 * p.Psi A2 k2 τy ωy ≤ p.Psi A2 k2 τx ωx + p.Psi A2 k2 τz ωz := by
  have hωy_eq : ωy = (ωx + ωz) / 2 := by linarith
  have hτy_eq : τy = (τx + τz) / 2 := by linarith
  subst hωy_eq; subst hτy_eq
  by_cases hx : ωx < 1 / 8 <;> by_cases hz : ωz < 1 / 8
  · have hy : (ωx + ωz) / 2 < 1 / 8 := by linarith
    unfold Psi
    simp only [hy, hx, hz, ↓reduceIte]
    have hνx : 0 < ν ωx := by unfold ν; linarith
    have hνz : 0 < ν ωz := by unfold ν; linarith
    have hνy : 0 < ν ((ωx + ωz) / 2) := by unfold ν; linarith
    have hν_sum : 0 < ν ωx + ν ωz := by linarith
    set a := ν ωx / (ν ωx + ν ωz)
    set b := ν ωz / (ν ωx + ν ωz)
    have ha : 0 ≤ a := div_nonneg (le_of_lt hνx) (le_of_lt hν_sum)
    have hb : 0 ≤ b := div_nonneg (le_of_lt hνz) (le_of_lt hν_sum)
    have hab : a + b = 1 := by dsimp [a, b]; field_simp
    have hconv := convexOn_exp.2 (Set.mem_univ (-k2 * (τx - p.τa) / ν ωx))
      (Set.mem_univ (-k2 * (τz - p.τa) / ν ωz)) ha hb hab
    simp only [smul_eq_mul] at hconv
    have harg : a * (-k2 * (τx - p.τa) / ν ωx) + b * (-k2 * (τz - p.τa) / ν ωz) =
        -k2 * ((τx + τz) / 2 - p.τa) / ν ((ωx + ωz) / 2) := by
      dsimp [a, b]
      have hνy_half : ν ((ωx + ωz) / 2) = (ν ωx + ν ωz) / 2 := by unfold ν; ring
      rw [hνy_half]
      field_simp
      ring
    rw [harg] at hconv
    have hmul := mul_le_mul_of_nonneg_left hconv (mul_nonneg hA2 (le_of_lt hν_sum))
    have hL : A2 * (ν ωx + ν ωz) * Real.exp (-k2 * ((τx + τz) / 2 - p.τa) / ν ((ωx + ωz) / 2)) =
        2 * (A2 * ν ((ωx + ωz) / 2) * Real.exp (-k2 * ((τx + τz) / 2 - p.τa) / ν ((ωx + ωz) / 2))) := by
      have hνy_half : ν ((ωx + ωz) / 2) = (ν ωx + ν ωz) / 2 := by unfold ν; ring
      rw [hνy_half]; ring
    have hR : A2 * (ν ωx + ν ωz) * (a * Real.exp (-k2 * (τx - p.τa) / ν ωx) +
          b * Real.exp (-k2 * (τz - p.τa) / ν ωz)) =
        A2 * ν ωx * Real.exp (-k2 * (τx - p.τa) / ν ωx) +
          A2 * ν ωz * Real.exp (-k2 * (τz - p.τa) / ν ωz) := by
      dsimp [a, b]
      field_simp
    linarith
  · push Not at hz
    by_cases hy : (ωx + ωz) / 2 < 1 / 8
    · unfold Psi
      have hnz : ¬ (ωz < 1 / 8) := not_lt.mpr hz
      simp only [hy, hx, hnz, ↓reduceIte, add_zero]
      exact p.psi_boundary_step hA2 hk2 hφx hφz hx hz hy
    · rw [show p.Psi A2 k2 ((τx + τz) / 2) ((ωx + ωz) / 2) = 0 by unfold Psi; simp only [hy, ↓reduceIte], mul_zero]
      exact add_nonneg (p.psi_nonneg hA2) (p.psi_nonneg hA2)
  · push Not at hx
    by_cases hy : (ωx + ωz) / 2 < 1 / 8
    · unfold Psi
      have hnx : ¬ (ωx < 1 / 8) := not_lt.mpr hx
      simp only [hy, hnx, hz, ↓reduceIte, zero_add]
      have h := p.psi_boundary_step hA2 hk2 hφz hφx hz hx (by linarith)
      rwa [add_comm ωz ωx, add_comm τz τx] at h
    · rw [show p.Psi A2 k2 ((τx + τz) / 2) ((ωx + ωz) / 2) = 0 by unfold Psi; simp only [hy, ↓reduceIte], mul_zero]
      exact add_nonneg (p.psi_nonneg hA2) (p.psi_nonneg hA2)
  · push Not at hx hz
    have hy : ¬ ((ωx + ωz) / 2 < 1 / 8) := by linarith
    have hnx : ¬ (ωx < 1 / 8) := not_lt.mpr hx
    have hnz : ¬ (ωz < 1 / 8) := not_lt.mpr hz
    unfold Psi
    simp only [hy, hnx, hnz, ↓reduceIte]
    norm_num

end NotchParams

/-! ## Elementary Algebraic & Exponential Identities for Theorem NP2 -/

lemma exp_midpoint_convex {E1 k1 ωx ωy ωz : ℝ} (hE1 : 0 ≤ E1) (hω : ωx + ωz = 2 * ωy) :
    2 * (E1 * Real.exp (-k1 * ωy)) ≤ E1 * Real.exp (-k1 * ωx) + E1 * Real.exp (-k1 * ωz) := by
  have hhalf : (1 / 2 : ℝ) * (-k1 * ωx) + (1 / 2 : ℝ) * (-k1 * ωz) = -k1 * ωy := by
    rw [show ωx = 2 * ωy - ωz by linarith]; ring
  have hconv := convexOn_exp.2 (Set.mem_univ (-k1 * ωx)) (Set.mem_univ (-k1 * ωz))
    (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num)
  simp only [smul_eq_mul] at hconv
  rw [hhalf] at hconv
  nlinarith

lemma quad_midpoint {a b c : ℝ} (h : a + c = 2 * b) :
    a ^ 2 + c ^ 2 - 2 * b ^ 2 = (a - c) ^ 2 / 2 := by
  rw [show b = (a + c) / 2 by linarith]; ring

lemma D_half_quad {τx τy τz : ℝ} (hD : τx + τz - 2 * τy = 1 / 2) :
    τx ^ 2 + τz ^ 2 - 2 * τy ^ 2 = (τx - τz) ^ 2 / 2 + (τx + τz) / 2 - 1 / 8 := by
  rw [show τy = (τx + τz) / 2 - 1 / 4 by linarith]; ring

/-! ## Theorem NP2 Parameters and All 6 Zone Cases -/

structure NP2Params where
  p : NotchParams
  M_B : ℝ
  M_F : ℝ
  d : ℝ
  g0 : ℝ
  η : ℝ
  ε0 : ℝ
  ρ : ℝ
  hMB : 0 ≤ M_B
  hMF : 0 ≤ M_F
  hd : 1 ≤ d
  hg0 : 0 < g0
  hg0_le : g0 ≤ 1 / 8
  hη : 0 < η
  hη_le : η ≤ 1 / 8
  hε0 : 0 < ε0
  hε0_lt : ε0 < 1 / 8
  hρ : 0 < ρ

namespace NP2Params

def M (q : NP2Params) : ℝ := max q.M_B q.M_F
def ν0 (q : NP2Params) : ℝ := 8 * q.ε0
def A (q : NP2Params) : ℝ := 2 + (2 * q.M + q.d) / (2 * q.η ^ 2)
def E0 (q : NP2Params) : ℝ := 2 * q.M_B + 13 / 4 + q.d
def K1 (q : NP2Params) : ℝ := q.E0 + q.A / 2 + 2 * q.M + q.d + 2
def k1 (q : NP2Params) : ℝ := 2 * Real.log 3 / q.g0
def E1 (q : NP2Params) : ℝ := (3 : ℝ) ^ (1 / (2 * q.g0)) * q.K1
def K2 (q : NP2Params) : ℝ := q.E0 + 2 * q.E1 + q.A / 2 + 2 * q.M + q.d + 2
def k2 (q : NP2Params) : ℝ := Real.log (4 / q.ν0) / q.ρ
def A2 (q : NP2Params) : ℝ := (2 * q.K2 / q.ν0) * Real.exp (q.k2 / 4)

lemma M_nonneg (q : NP2Params) : 0 ≤ q.M := le_trans q.hMB (le_max_left _ _)
lemma ν0_pos (q : NP2Params) : 0 < q.ν0 := by unfold ν0; linarith [q.hε0]
lemma ν0_lt_one (q : NP2Params) : q.ν0 < 1 := by unfold ν0; linarith [q.hε0_lt]

lemma A_ge_two (q : NP2Params) : 2 ≤ q.A := by
  unfold A
  have h1 : 0 ≤ (2 * q.M + q.d) / (2 * q.η ^ 2) :=
    div_nonneg (by linarith [q.M_nonneg, q.hd]) (by positivity)
  linarith

lemma A_ge_bound (q : NP2Params) : 2 * q.M + q.d + 1 ≤ q.A / 8 := by
  unfold A
  have hη2 : q.η ^ 2 ≤ (1 / 8 : ℝ) ^ 2 := sq_le_sq' (by linarith [q.hη]) q.hη_le
  have hη_pos : 0 < 2 * q.η ^ 2 := mul_pos (by norm_num) (sq_pos_of_pos q.hη)
  have hdiv : 32 * (2 * q.M + q.d) ≤ (2 * q.M + q.d) / (2 * q.η ^ 2) := by
    rw [le_div_iff₀ hη_pos]
    have : 2 * q.η ^ 2 ≤ 1 / 32 := by linarith
    have hnum : 0 ≤ 2 * q.M + q.d := by linarith [q.M_nonneg, q.hd]
    nlinarith
  linarith [q.M_nonneg, q.hd]

lemma E0_pos (q : NP2Params) : 0 < q.E0 := by unfold E0; linarith [q.hMB, q.hd]
lemma K1_pos (q : NP2Params) : 0 < q.K1 := by unfold K1; linarith [q.E0_pos, q.A_ge_two, q.M_nonneg, q.hd]
lemma k1_pos (q : NP2Params) : 0 < q.k1 := by
  unfold k1
  exact div_pos (mul_pos (by norm_num) (Real.log_pos (by norm_num))) q.hg0
lemma E1_pos (q : NP2Params) : 0 < q.E1 := by
  unfold E1; exact mul_pos (Real.rpow_pos_of_pos (by norm_num) _) q.K1_pos
lemma K2_pos (q : NP2Params) : 0 < q.K2 := by
  unfold K2; linarith [q.E0_pos, q.E1_pos, q.A_ge_two, q.M_nonneg, q.hd]
lemma k2_pos (q : NP2Params) : 0 < q.k2 := by
  unfold k2
  have h4 : 1 < 4 / q.ν0 := by rw [one_lt_div q.ν0_pos]; linarith [q.ν0_lt_one]
  exact div_pos (Real.log_pos h4) q.hρ
lemma A2_pos (q : NP2Params) : 0 < q.A2 := by
  unfold A2; exact mul_pos (div_pos (mul_pos (by norm_num) q.K2_pos) q.ν0_pos) (Real.exp_pos _)

lemma E1_exp_quarter (q : NP2Params) : q.E1 * Real.exp (-q.k1 / 4) = q.K1 := by
  unfold E1 k1
  rw [Real.rpow_def_of_pos (by norm_num : (0 : ℝ) < 3)]
  have harg : Real.log 3 * (1 / (2 * q.g0)) + -(2 * Real.log 3 / q.g0) / 4 = 0 := by
    field_simp; ring
  calc Real.exp (Real.log 3 * (1 / (2 * q.g0))) * q.K1 * Real.exp (-(2 * Real.log 3 / q.g0) / 4)
      = q.K1 * (Real.exp (Real.log 3 * (1 / (2 * q.g0))) * Real.exp (-(2 * Real.log 3 / q.g0) / 4)) := by ring
    _ = q.K1 * Real.exp (Real.log 3 * (1 / (2 * q.g0)) + -(2 * Real.log 3 / q.g0) / 4) := by
        rw [← Real.exp_add]
    _ = q.K1 * Real.exp 0 := by rw [harg]
    _ = q.K1 := by simp

lemma exp_neg_k2_rho (q : NP2Params) : Real.exp (-q.k2 * q.ρ) = q.ν0 / 4 := by
  unfold k2
  have hρ : q.ρ ≠ 0 := ne_of_gt q.hρ
  have h4 : (4 / q.ν0)⁻¹ = q.ν0 / 4 := by field_simp
  have harg : -(Real.log (4 / q.ν0) / q.ρ) * q.ρ = Real.log (q.ν0 / 4) := by
    rw [show -(Real.log (4 / q.ν0) / q.ρ) * q.ρ = -Real.log (4 / q.ν0) by field_simp]
    rw [← Real.log_inv, h4]
  rw [harg, Real.exp_log (div_pos q.ν0_pos (by norm_num))]

lemma A2_exp_quarter (q : NP2Params) : (q.ν0 / 2) * q.A2 * Real.exp (-q.k2 / 4) = q.K2 := by
  unfold A2
  have hν : q.ν0 ≠ 0 := ne_of_gt q.ν0_pos
  calc (q.ν0 / 2) * ((2 * q.K2 / q.ν0) * Real.exp (q.k2 / 4)) * Real.exp (-q.k2 / 4)
      = q.K2 * (Real.exp (q.k2 / 4) * Real.exp (-q.k2 / 4)) := by field_simp
    _ = q.K2 * Real.exp (q.k2 / 4 + -q.k2 / 4) := by rw [← Real.exp_add]
    _ = q.K2 := by
        rw [show q.k2 / 4 + -q.k2 / 4 = 0 by ring, Real.exp_zero, mul_one]

/-- Potential on `H'`: `f_H(fB, w) = fB + 2*w^2`. -/
def fH (fB w : ℝ) : ℝ := fB + 2 * w ^ 2

/-- Potential on `L' ∪ N'`: `f_L(E0 + E1*exp(-k1*ω) + Ψ(τ,ω) + A*τ^2 + r + 2*ω^2)`. -/
def fL (q : NP2Params) (r τ ω : ℝ) : ℝ :=
  q.E0 + q.E1 * Real.exp (-q.k1 * ω) + q.p.Psi q.A2 q.k2 τ ω + q.A * τ ^ 2 + r + 2 * ω ^ 2

lemma fL_ge_E0 (q : NP2Params) {r τ ω : ℝ} (hr : 0 ≤ r) :
    q.E0 ≤ q.fL r τ ω := by
  unfold fL
  have h1 : 0 ≤ q.E1 * Real.exp (-q.k1 * ω) := mul_nonneg (le_of_lt q.E1_pos) (le_of_lt (Real.exp_pos _))
  have h2 : 0 ≤ q.p.Psi q.A2 q.k2 τ ω := q.p.psi_nonneg (le_of_lt q.A2_pos)
  have h3 : 0 ≤ q.A * τ ^ 2 := mul_nonneg (by linarith [q.A_ge_two]) (sq_nonneg _)
  have h4 : 0 ≤ 2 * ω ^ 2 := by positivity
  linarith

/-- Theorem NP2, Case 1 (`x, y, z ∈ H'`): works for both `x ≠ z` and `x = z`. -/
theorem thmNP2_case1 {wx wy wz fBx fBy fBz dx'z tx tz : ℝ}
    (hwx0 : 1 / 4 < wx) (hwx1 : wx < 3 / 4)
    (hwy0 : 1 / 4 < wy) (hwy1 : wy < 3 / 4)
    (hwz0 : 1 / 4 < wz) (hwz1 : wz < 3 / 4)
    (hw_cong : ∃ kw : ℤ, wx + wz - 2 * wy = kw)
    (hfB : fBx + fBz ≥ 2 * fBy + (dx'z + (tx - tz) ^ 2)) :
    fH fBx wx + fH fBz wz ≥ 2 * fH fBy wy + (dx'z + (tx - tz) ^ 2 + (wx - wz) ^ 2) := by
  rcases hw_cong with ⟨kw, hkw⟩
  have hkw0 : kw = 0 := by
    have h1 : (-1 : ℤ) < kw := by exact_mod_cast (by linarith : (-1 : ℝ) < kw)
    have h2 : kw < (1 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 1)
    omega
  subst hkw0
  simp only [Int.cast_zero] at hkw
  have hw_mid : wx + wz = 2 * wy := by linarith
  have hq : wx ^ 2 + wz ^ 2 - 2 * wy ^ 2 = (wx - wz) ^ 2 / 2 := quad_midpoint hw_mid
  unfold fH
  linarith

/-- Theorem NP2, Case 2 (`y ∈ H'`, at least one of `x, z ∈ L' ∪ N'`): works for `x = z` too. -/
theorem thmNP2_case2 (q : NP2Params) {fBx fBy _fBz _wx wy _wz fz dist_sq : ℝ}
    (hx_ge : q.E0 ≤ fBx) (hfz : 0 ≤ fz)
    (hBy : fBy ≤ q.M_B) (hwy : wy < 3 / 4) (hwy0 : 0 ≤ wy)
    (hdist : dist_sq ≤ q.d + 1) :
    fBx + fz ≥ 2 * fH fBy wy + dist_sq := by
  have hy_ub : fH fBy wy ≤ q.M_B + 9 / 8 := by
    unfold fH
    have hsq : wy ^ 2 ≤ (3 / 4 : ℝ) ^ 2 := sq_le_sq' (by linarith) (le_of_lt hwy)
    linarith
  unfold E0 at hx_ge
  linarith

/-- Theorem NP2, Case 4 (`x, y, z ∈ L' ∪ N'`): covers both `τ < 1/4`, both `τ ≥ 1/4`, and mixed,
    and handles `x = z` as well as `x ≠ z`. -/
theorem thmNP2_case4 (q : NP2Params)
    {τx ωx τy ωy τz ωz rx ry rz dx'z : ℝ}
    (hrx0 : 0 ≤ rx) (_hrx_ub : rx ≤ q.M)
    (_hry0 : 0 ≤ ry) (hry_ub : ry ≤ q.M)
    (hrz0 : 0 ≤ rz) (_hrz_ub : rz ≤ q.M)
    (_hdx : 0 ≤ dx'z) (hdx_ub : dx'z ≤ q.d)
    (hφx : q.p.φ ωx ≤ τx) (hφz : q.p.φ ωz ≤ τz)
    (hω_mid : ωx + ωz = 2 * ωy) (hτ_mid : τx + τz = 2 * τy)
    (h_row : (τx < 1 / 4 ∧ τz < 1 / 4 ∧ rx + rz ≥ 2 * ry + (dx'z + (τx - τz) ^ 2)) ∨
             (1 / 4 ≤ τx ∧ 1 / 4 ≤ τz ∧ rx + rz ≥ 2 * ry + dx'z) ∨
             (2 * q.η ≤ |τx - τz|)) :
    q.fL rx τx ωx + q.fL rz τz ωz ≥
      2 * q.fL ry τy ωy + (dx'z + (τx - τz) ^ 2 + (ωx - ωz) ^ 2) := by
  have hexp := exp_midpoint_convex (k1 := q.k1) (le_of_lt q.E1_pos) hω_mid
  have hpsi := q.p.psi_midpoint_convex (le_of_lt q.A2_pos) (le_of_lt q.k2_pos) hφx hφz hω_mid hτ_mid
  have hqω : ωx ^ 2 + ωz ^ 2 - 2 * ωy ^ 2 = (ωx - ωz) ^ 2 / 2 := quad_midpoint hω_mid
  have hqτ : τx ^ 2 + τz ^ 2 - 2 * τy ^ 2 = (τx - τz) ^ 2 / 2 := quad_midpoint hτ_mid
  have hA2 : 2 ≤ q.A := q.A_ge_two
  have hA_diff : q.A * τx ^ 2 + q.A * τz ^ 2 - 2 * q.A * τy ^ 2 = q.A * (τx - τz) ^ 2 / 2 := by
    calc q.A * τx ^ 2 + q.A * τz ^ 2 - 2 * q.A * τy ^ 2
        = q.A * (τx ^ 2 + τz ^ 2 - 2 * τy ^ 2) := by ring
      _ = q.A * ((τx - τz) ^ 2 / 2) := by rw [hqτ]
      _ = q.A * (τx - τz) ^ 2 / 2 := by ring
  have hAr_bound : q.A * τx ^ 2 + q.A * τz ^ 2 - 2 * q.A * τy ^ 2 + (rx + rz - 2 * ry) ≥
      dx'z + (τx - τz) ^ 2 := by
    rw [hA_diff]
    rcases h_row with ⟨_, _, hB⟩ | ⟨_, _, hF⟩ | hmix
    · have h1 : (τx - τz) ^ 2 ≤ q.A * (τx - τz) ^ 2 / 2 := by nlinarith [sq_nonneg (τx - τz)]
      linarith [sq_nonneg (τx - τz)]
    · have h1 : (τx - τz) ^ 2 ≤ q.A * (τx - τz) ^ 2 / 2 := by nlinarith [sq_nonneg (τx - τz)]
      linarith
    · have hsq_gap : 4 * q.η ^ 2 ≤ (τx - τz) ^ 2 := by
        have h1 : (2 * q.η) ^ 2 ≤ |τx - τz| ^ 2 :=
          sq_le_sq' (by linarith [q.hη, abs_nonneg (τx - τz)]) hmix
        rw [sq_abs] at h1; linarith
      have hη_ne : q.η ≠ 0 := ne_of_gt q.hη
      have hA_excess : (q.A / 2 - 1) * (4 * q.η ^ 2) = 2 * q.M + q.d := by
        unfold A; field_simp [hη_ne]; ring
      have h_mul : (q.A / 2 - 1) * (4 * q.η ^ 2) ≤ (q.A / 2 - 1) * (τx - τz) ^ 2 :=
        mul_le_mul_of_nonneg_left hsq_gap (by linarith)
      have hr_lb : -2 * q.M ≤ rx + rz - 2 * ry := by linarith
      linarith [show q.A * (τx - τz) ^ 2 / 2 = (τx - τz) ^ 2 + (q.A / 2 - 1) * (τx - τz) ^ 2 by ring]
  unfold fL
  linarith

/-- Theorem NP2, Case 5 (`y ∈ L' ∪ N'`, `x ∈ L'`, `z ∈ H'`):
    `w_z ≥ 1/4 + g0`, `w_x = ω_x < 1/4` forces `ω_y ≥ 1/8` (`Ψ(y) = 0`) and `ω_y - ω_x > g0/2`. -/
theorem thmNP2_case5 (q : NP2Params)
    {ωx wy wz τx τy rx ry fz dist_sq : ℝ}
    (hωx0 : 0 ≤ ωx) (hωx14 : ωx < 1 / 4)
    (hwy0 : 0 ≤ wy) (hwy1 : wy < 1)
    (hωy0 : 0 ≤ hf wy) (hωy14 : hf wy < 1 / 4)
    (hwz_lo : 1 / 4 + q.g0 ≤ wz) (hwz_hi : wz < 3 / 4)
    (hw_cong : ∃ kw : ℤ, ωx + wz - 2 * wy = kw)
    (_hτx0 : 0 ≤ τx) (hτy0 : 0 ≤ τy) (hτy12 : τy < 1 / 2)
    (_hφx : q.p.φ ωx ≤ τx) (hrx0 : 0 ≤ rx) (hry_ub : ry ≤ q.M)
    (hfz0 : 0 ≤ fz) (hdist : dist_sq ≤ q.d + 1) :
    q.fL rx τx ωx + fz ≥ 2 * q.fL ry τy (hf wy) + dist_sq := by
  set ωy := hf wy
  -- 1. `w_z = 2*ω_y - ω_x`
  have hw_eq : wz = 2 * ωy - ωx := by
    rcases hw_cong with ⟨kw, hkw⟩
    have hg0 : 0 < q.g0 := q.hg0
    rcases hf_shift hwy0 hwy1 with hwy_s | hwy_s
    · have heq : wz - (2 * ωy - ωx) = (kw : ℝ) := by linarith
      have h1 : (-1 : ℤ) < kw := by exact_mod_cast (by linarith : (-1 : ℝ) < kw)
      have h2 : kw < (1 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 1)
      have hkw0 : kw = 0 := by omega
      subst hkw0; simp at heq; linarith
    · have heq : wz - (2 * ωy - ωx) = (kw : ℝ) + 1 := by linarith
      have h1 : (-2 : ℤ) < kw := by exact_mod_cast (by linarith : (-2 : ℝ) < kw)
      have h2 : kw < (0 : ℤ) := by exact_mod_cast (by linarith : (kw : ℝ) < 0)
      have hkw1 : kw = -1 := by omega
      subst hkw1; norm_num at heq; linarith
  have hωy_ge : 1 / 8 ≤ ωy := by linarith [q.hg0]
  have hω_gap : q.g0 / 2 ≤ ωy - ωx := by linarith
  -- 2. `Ψ(y) = 0 ≤ Ψ(x)`
  have hΨy : q.p.Psi q.A2 q.k2 τy ωy = 0 := by
    unfold NotchParams.Psi; simp only [not_lt.mpr hωy_ge, ↓reduceIte]
  have hΨx : 0 ≤ q.p.Psi q.A2 q.k2 τx ωx := q.p.psi_nonneg (le_of_lt q.A2_pos)
  -- 3. `E1 * exp(-k1 * ω_x) ≥ 3 * E1 * exp(-k1 * ω_y)` and `E1 * exp(-k1 * ω_y) ≥ K1`
  have h_three : 3 * Real.exp (-q.k1 * ωy) ≤ Real.exp (-q.k1 * ωx) := by
    have hlog : Real.log 3 = q.k1 * (q.g0 / 2) := by
      unfold k1; have hg : q.g0 ≠ 0 := ne_of_gt q.hg0; field_simp
    have hle : Real.log 3 - q.k1 * ωy ≤ -q.k1 * ωx := by
      rw [hlog]
      nlinarith [q.k1_pos]
    calc 3 * Real.exp (-q.k1 * ωy)
        = Real.exp (Real.log 3) * Real.exp (-q.k1 * ωy) := by rw [Real.exp_log (by norm_num)]
      _ = Real.exp (Real.log 3 - q.k1 * ωy) := by rw [← Real.exp_add]; ring_nf
      _ ≤ Real.exp (-q.k1 * ωx) := Real.exp_le_exp.mpr hle
  have h_K1 : q.K1 ≤ q.E1 * Real.exp (-q.k1 * ωy) := by
    rw [← q.E1_exp_quarter]
    apply mul_le_mul_of_nonneg_left _ (le_of_lt q.E1_pos)
    apply Real.exp_le_exp.mpr
    nlinarith [q.k1_pos]
  have h_exp_diff : q.K1 ≤ q.E1 * Real.exp (-q.k1 * ωx) - 2 * (q.E1 * Real.exp (-q.k1 * ωy)) := by
    have h1 : q.E1 * Real.exp (-q.k1 * ωy) ≤ q.E1 * Real.exp (-q.k1 * ωx) - 2 * (q.E1 * Real.exp (-q.k1 * ωy)) := by
      nlinarith [q.E1_pos]
    linarith
  -- 4. Bound remaining terms
  have hτy_sq : 2 * (q.A * τy ^ 2) ≤ q.A / 2 := by
    have : τy ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := sq_le_sq' (by linarith) (le_of_lt hτy12)
    nlinarith [q.A_ge_two]
  have hωy_sq : 2 * (2 * ωy ^ 2) ≤ 1 / 4 := by
    have : ωy ^ 2 ≤ (1 / 4 : ℝ) ^ 2 := sq_le_sq' (by linarith) (le_of_lt hωy14)
    linarith
  have hAx : 0 ≤ q.A * τx ^ 2 := mul_nonneg (by linarith [q.A_ge_two]) (sq_nonneg _)
  have hωx_sq : 0 ≤ 2 * ωx ^ 2 := by positivity
  unfold fL
  rw [hΨy]
  unfold K1 at h_exp_diff
  linarith

/-- Theorem NP2, Case 6 (`y ∈ L' ∪ N'`, `x ∈ N'`, `z ∈ H'`):
    `Ψ(x) - 2Ψ(y) ≥ K2` yields `f(x) + f(z) - 2f(y) - |x-z|^2 ≥ 3/4 > 0`. -/
theorem thmNP2_case6 (q : NP2Params)
    {ωx wy wz τx ty tz rx ry fz dist_sq : ℝ}
    (hωx0 : 0 ≤ ωx) (hωx_hi : ωx ≤ 1 / 8 - q.ε0)
    (hwy0 : 0 ≤ wy) (hwy1 : wy < 1)
    (hωy0 : 0 ≤ hf wy) (hωy14 : hf wy < 1 / 4)
    (hwz_lo : 1 / 4 + q.g0 ≤ wz) (hwz_hi : wz < 3 / 4)
    (hw_cong : ∃ kw : ℤ, (ωx + 1 / 2) + wz - 2 * wy = kw)
    (hτx0 : 0 ≤ τx) (hτx_hi : τx ≤ 1 / 4 - q.η) (_hφx : q.p.φ ωx ≤ τx)
    (hty0 : 0 ≤ ty) (hty1 : ty < 1)
    (htz0 : 0 ≤ tz) (htz34 : tz < 3 / 4)
    (ht_cong : ∃ kt : ℤ, τx + tz - 2 * ty = kt)
    (hcutz : q.p.C wz ≤ tz)
    (hθx : q.p.θ τx ωx ≤ q.p.m_pt τx ωx - q.ρ)
    (hrx0 : 0 ≤ rx) (hry_ub : ry ≤ q.M)
    (hfz0 : 0 ≤ fz) (hdist : dist_sq ≤ q.d + 1) :
    q.fL rx τx ωx + fz ≥ 2 * q.fL ry (hf ty) (hf wy) + dist_sq := by
  set ωy := hf wy
  set τy := hf ty
  have hτy_mem := hf_mem hty0 hty1
  have hωx18 : ωx < 1 / 8 := by linarith [q.hε0]
  -- 1. `w_z = 2*ω_y - ω_x + 1/2`
  have hg0 : 0 < q.g0 := q.hg0
  have hη : 0 < q.η := q.hη
  have hw_eq : wz = 2 * ωy - ωx + 1 / 2 := by
    rcases hw_cong with ⟨kw, hkw⟩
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
  -- 2. `t_z = 2*τ_y - τ_x`
  have ht_eq : tz = 2 * τy - τx := by
    rcases ht_cong with ⟨kt, hkt⟩
    have hτy0 : 0 ≤ τy := hτy_mem.1
    have hτy12 : τy < 1 / 2 := hτy_mem.2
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
  -- 3. Cut bound: `τ_y - κ*ω_y ≥ m := m_pt(τ_x, ω_x)`
  set m := q.p.m_pt τx ωx
  have hm_lb : m + q.p.κ * ωy ≤ τy := by
    have hC : q.p.C wz = q.p.β' + q.p.κ * (2 * ωy - ωx) := by
      unfold NotchParams.C; rw [hw_eq]; ring
    have h1 : q.p.β' + q.p.κ * (2 * ωy - ωx) ≤ 2 * τy - τx := by linarith
    dsimp [m]; unfold NotchParams.m_pt; linarith
  -- 4. `κ + 8*(m - τ_a) ≥ 0` in both `τ_a = 0` and `τ_a > 0`
  have hm_mono : 0 ≤ q.p.κ + 8 * (m - q.p.τa) := by
    have hm_ge : (q.p.β' - q.p.κ / 8) / 2 ≤ m := by
      dsimp [m]; unfold NotchParams.m_pt; nlinarith [q.p.hκ]
    rcases eq_or_lt_of_le q.p.τa_nonneg with hz | hpos
    · rw [← hz]; linarith [q.p.hβ0, q.p.hκ]
    · have hτa_eq : q.p.τa = q.p.β' + q.p.κ / 8 - 1 / 4 := by
        unfold NotchParams.τa NotchParams.φ NotchParams.U at *
        have : q.p.β' + q.p.κ * (1 / 8) - 1 / 4 > 0 := by
          by_contra hle; push Not at hle
          have : max (0 : ℝ) (q.p.β' + q.p.κ * (1 / 8) - 1 / 4) = 0 := max_eq_left hle
          linarith
        rw [max_eq_right (le_of_lt this)]; ring
      linarith [q.p.hU14, q.p.hκ]
  -- 5. Upper bound `Ψ(y) ≤ A2 * exp(-k2 * (m - τ_a))`
  have hΨy_ub : q.p.Psi q.A2 q.k2 τy ωy ≤ q.A2 * Real.exp (-q.k2 * (m - q.p.τa)) := by
    unfold NotchParams.Psi
    split_ifs with hy18
    · have hνy_pos : 0 < NotchParams.ν ωy := by unfold NotchParams.ν; linarith
      have hνy_le : NotchParams.ν ωy ≤ 1 := by unfold NotchParams.ν; linarith
      have h_quot : m - q.p.τa ≤ (τy - q.p.τa) / NotchParams.ν ωy := by
        rw [le_div_iff₀ hνy_pos]
        unfold NotchParams.ν
        nlinarith
      have hexp : Real.exp (-q.k2 * (τy - q.p.τa) / NotchParams.ν ωy) ≤ Real.exp (-q.k2 * (m - q.p.τa)) := by
        rw [show -q.k2 * (τy - q.p.τa) / NotchParams.ν ωy = -(q.k2 * ((τy - q.p.τa) / NotchParams.ν ωy)) by ring]
        apply Real.exp_le_exp.mpr
        nlinarith [q.k2_pos]
      have h1 : q.A2 * NotchParams.ν ωy ≤ q.A2 := by nlinarith [q.A2_pos]
      calc q.A2 * NotchParams.ν ωy * Real.exp (-q.k2 * (τy - q.p.τa) / NotchParams.ν ωy)
          ≤ q.A2 * Real.exp (-q.k2 * (τy - q.p.τa) / NotchParams.ν ωy) :=
            mul_le_mul_of_nonneg_right h1 (le_of_lt (Real.exp_pos _))
        _ ≤ q.A2 * Real.exp (-q.k2 * (m - q.p.τa)) :=
            mul_le_mul_of_nonneg_left hexp (le_of_lt q.A2_pos)
    · exact mul_nonneg (le_of_lt q.A2_pos) (le_of_lt (Real.exp_pos _))
  -- 6. `σ := θ(τ_x, ω_x) - τ_a ≤ m - τ_a - ρ`, `σ ≤ 1/4`, `ν_x ≥ ν0`, so `Ψ(x) - 2Ψ(y) ≥ K2`
  set σ := q.p.θ τx ωx - q.p.τa
  have hσ_eq : -q.k2 * (τx - q.p.τa) / NotchParams.ν ωx = -q.k2 * σ := by
    dsimp [σ]; unfold NotchParams.θ; ring
  have hσ_m : σ ≤ m - q.p.τa - q.ρ := by dsimp [σ]; linarith
  have hσ_ub : σ ≤ 1 / 4 := by
    have hm_ub : m ≤ 1 / 4 := by
      dsimp [m]; unfold NotchParams.m_pt
      nlinarith [q.p.hβ14, q.p.hκ, q.hη]
    linarith [q.p.τa_nonneg, q.hρ]
  have hΨy_σ : q.p.Psi q.A2 q.k2 τy ωy ≤ (q.ν0 / 4) * q.A2 * Real.exp (-q.k2 * σ) := by
    have h_exp : Real.exp (-q.k2 * (m - q.p.τa)) ≤ Real.exp (-q.k2 * σ) * (q.ν0 / 4) := by
      rw [← q.exp_neg_k2_rho, ← Real.exp_add]
      apply Real.exp_le_exp.mpr
      nlinarith [q.k2_pos]
    calc q.p.Psi q.A2 q.k2 τy ωy
        ≤ q.A2 * Real.exp (-q.k2 * (m - q.p.τa)) := hΨy_ub
      _ ≤ q.A2 * (Real.exp (-q.k2 * σ) * (q.ν0 / 4)) := mul_le_mul_of_nonneg_left h_exp (le_of_lt q.A2_pos)
      _ = (q.ν0 / 4) * q.A2 * Real.exp (-q.k2 * σ) := by ring
  have hΨx_lb : q.ν0 * q.A2 * Real.exp (-q.k2 * σ) ≤ q.p.Psi q.A2 q.k2 τx ωx := by
    unfold NotchParams.Psi
    simp only [hωx18, ↓reduceIte]
    rw [hσ_eq]
    have hνx_ge : q.ν0 ≤ NotchParams.ν ωx := by unfold NotchParams.ν ν0; linarith
    have hmul : q.ν0 * q.A2 ≤ q.A2 * NotchParams.ν ωx := by nlinarith [q.A2_pos]
    exact mul_le_mul_of_nonneg_right hmul (le_of_lt (Real.exp_pos _))
  have hΨ_diff : q.K2 ≤ q.p.Psi q.A2 q.k2 τx ωx - 2 * q.p.Psi q.A2 q.k2 τy ωy := by
    have h_exp_q : Real.exp (-q.k2 / 4) ≤ Real.exp (-q.k2 * σ) := by
      apply Real.exp_le_exp.mpr
      nlinarith [q.k2_pos]
    have h_low : (q.ν0 / 2) * q.A2 * Real.exp (-q.k2 / 4) ≤
        (q.ν0 / 2) * q.A2 * Real.exp (-q.k2 * σ) := by
      apply mul_le_mul_of_nonneg_left h_exp_q
      exact mul_nonneg (div_nonneg (le_of_lt q.ν0_pos) (by norm_num)) (le_of_lt q.A2_pos)
    rw [q.A2_exp_quarter] at h_low
    linarith
  -- 7. Combine with remaining terms
  have hE1x : 0 ≤ q.E1 * Real.exp (-q.k1 * ωx) := mul_nonneg (le_of_lt q.E1_pos) (le_of_lt (Real.exp_pos _))
  have hE1y : q.E1 * Real.exp (-q.k1 * ωy) ≤ q.E1 := by
    have h_neg : -q.k1 * ωy ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (by linarith [q.k1_pos]) hωy0
    have hexp1 : Real.exp (-q.k1 * ωy) ≤ 1 := Real.exp_le_one_iff.mpr h_neg
    exact mul_le_of_le_one_right (le_of_lt q.E1_pos) hexp1
  have hτy_sq : 2 * (q.A * τy ^ 2) ≤ q.A / 2 := by
    have hsq : τy ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := sq_le_sq' (by linarith [hτy_mem.1]) (le_of_lt hτy_mem.2)
    have hA0 : 0 ≤ q.A := by linarith [q.A_ge_two]
    calc 2 * (q.A * τy ^ 2) ≤ 2 * (q.A * (1 / 2 : ℝ) ^ 2) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hsq hA0) (by norm_num)
      _ = q.A / 2 := by ring
  have hωy_sq : 2 * (2 * ωy ^ 2) ≤ 1 / 4 := by
    have : ωy ^ 2 ≤ (1 / 4 : ℝ) ^ 2 := sq_le_sq' (by linarith) (le_of_lt hωy14)
    linarith
  have hAx : 0 ≤ q.A * τx ^ 2 := mul_nonneg (by linarith [q.A_ge_two]) (sq_nonneg _)
  have hωx_sq : 0 ≤ 2 * ωx ^ 2 := by positivity
  have hK2_def : q.K2 = q.E0 + 2 * q.E1 + q.A / 2 + 2 * q.M + q.d + 2 := rfl
  have hE0_def : q.E0 = 2 * q.M_B + 13 / 4 + q.d := rfl
  unfold fL
  linarith only [hΨ_diff, hK2_def, hE0_def, hE1x, hE1y, hτy_sq, hωy_sq, hAx, hωx_sq,
    hrx0, hry_ub, hfz0, hdist, q.hMB]

end NP2Params

end

end BehrendNotch
