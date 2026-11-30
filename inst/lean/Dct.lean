/-
  crimlab: inst/lean/Dct.lean

  The DCT of mfccx() (src/sgnl.cpp, clab_mfccx): from J = nfilt log band
  energies E_0..E_(J−1) the code returns, for r = 1..ncep (ncep < J, checked
  in R and C), c_r = √(2/J) ∑_j E_j cos(π r (j + 1/2)/J): rows 1..J−1 of the
  orthonormal DCT-II.

    * tele: 2 sin θ ∑_{j<J} cos((2j+1)θ) = sin(2Jθ) (telescoping).
    * csum_zero: ∑_{j<J} cos(π m (j + 1/2)/J) = 0 for 0 < m < 2J.
    * cos_orth: for r, s < J the cosine rows are orthogonal, with squared
      length J (r = 0) or J/2 (r ≥ 1).
    * mfcc_orth: the code's rows √(2/J) cos(π r (j + 1/2)/J), 1 ≤ r, s < J,
      are orthonormal (so the code's map is a partial isometry).
    * dct_mul: with weight √(1/J) on row 0 the J × J matrix D satisfies
      D Dᵀ = 1 and Dᵀ D = 1: the inverse is the transpose.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Real

namespace Crimlab.Dct

/-- Telescoping: 2 sin θ ∑_{j<J} cos((2j+1)θ) = sin(2Jθ). -/
lemma tele (θ : ℝ) (J : ℕ) :
    2 * sin θ * ∑ j ∈ range J, cos ((2 * j + 1) * θ) = sin (2 * J * θ) := by
  induction J with
  | zero => simp
  | succ J ih =>
    rw [sum_range_succ, mul_add, ih]
    have h := Real.sin_sub_sin (2 * ((J : ℝ) + 1) * θ) (2 * J * θ)
    rw [show (2 * ((J : ℝ) + 1) * θ - 2 * J * θ) / 2 = θ by ring,
      show (2 * ((J : ℝ) + 1) * θ + 2 * J * θ) / 2 = (2 * J + 1) * θ by ring] at h
    push_cast
    linarith

/-- ∑_{j<J} cos(π m (j + 1/2)/J) = 0 for 0 < m < 2J. -/
lemma csum_zero {J m : ℕ} (h0 : 0 < m) (hm : m < 2 * J) :
    ∑ j ∈ range J, cos (π * m * (j + 1 / 2) / J) = 0 := by
  have hJ : (0 : ℝ) < J := by exact_mod_cast (show 0 < J by omega)
  set θ := π * m / (2 * J) with hθ
  have e : ∀ j : ℕ, π * m * (j + 1 / 2) / J = (2 * j + 1) * θ := by
    intro j; rw [hθ]; field_simp
  simp_rw [e]
  have hs : 0 < sin θ := by
    apply Real.sin_pos_of_pos_of_lt_pi
    · rw [hθ]; have : (0 : ℝ) < m := by exact_mod_cast h0
      positivity
    · rw [hθ, div_lt_iff₀ (by positivity)]
      have : (m : ℝ) < 2 * J := by exact_mod_cast hm
      nlinarith [Real.pi_pos]
  have ht := tele θ J
  rw [show 2 * (J : ℝ) * θ = m * π by rw [hθ]; field_simp, Real.sin_nat_mul_pi] at ht
  have h2 : 2 * sin θ ≠ 0 := by positivity
  exact (mul_eq_zero.1 ht).resolve_left h2

lemma cos_prod (a b : ℝ) : cos a * cos b = (cos (a - b) + cos (a + b)) / 2 := by
  rw [cos_sub, cos_add]; ring

lemma diff_zero {J r s : ℕ} (hr : r < J) (hs : s < J) (hne : r ≠ s) :
    ∑ j ∈ range J, cos (π * r * (j + 1 / 2) / J - π * s * (j + 1 / 2) / J) = 0 := by
  rcases lt_or_gt_of_ne hne with h | h
  · rw [← csum_zero (J := J) (m := s - r) (by omega) (by omega)]
    apply sum_congr rfl; intro j _
    rw [← cos_neg]; congr 1; push_cast [Nat.cast_sub h.le]; ring
  · rw [← csum_zero (J := J) (m := r - s) (by omega) (by omega)]
    apply sum_congr rfl; intro j _
    congr 1; push_cast [Nat.cast_sub h.le]; ring

lemma add_sum {J r s : ℕ} (hr : r < J) (hs : s < J) (h0 : 0 < r + s) :
    ∑ j ∈ range J, cos (π * r * (j + 1 / 2) / J + π * s * (j + 1 / 2) / J) = 0 := by
  rw [← csum_zero (J := J) (m := r + s) h0 (by omega)]
  apply sum_congr rfl; intro j _; congr 1; push_cast; ring

/-- DCT-II orthogonality: for r, s < J the rows cos(π r (j + 1/2)/J) are
orthogonal, with squared length J for r = 0 and J/2 for r ≥ 1. -/
theorem cos_orth {J r s : ℕ} (hr : r < J) (hs : s < J) :
    ∑ j ∈ range J, cos (π * r * (j + 1 / 2) / J) * cos (π * s * (j + 1 / 2) / J) =
      if r = s then (if r = 0 then (J : ℝ) else J / 2) else 0 := by
  simp_rw [cos_prod]
  rw [← sum_div, sum_add_distrib]
  by_cases hrs : r = s
  · subst hrs
    simp only [sub_self, cos_zero, sum_const, card_range, nsmul_eq_mul, mul_one, ↓reduceIte]
    by_cases h0 : r = 0
    · subst h0; simp
    · rw [add_sum hr hr (by omega)]; simp only [h0, ↓reduceIte]; ring
  · rw [diff_zero hr hs hrs, add_sum hr hs (by omega)]; simp only [hrs, ↓reduceIte]; ring

/-- mfccx(): the code's rows √(2/J) cos(π r (j + 1/2)/J), 1 ≤ r, s < J
(ncep < nfilt = J), are orthonormal. -/
theorem mfcc_orth {J r s : ℕ} (hr1 : 1 ≤ r) (hr : r < J) (hs : s < J) :
    ∑ j ∈ range J, (√(2 / J) * cos (π * r * (j + 1 / 2) / J)) *
      (√(2 / J) * cos (π * s * (j + 1 / 2) / J)) = if r = s then 1 else 0 := by
  have hJ : (0 : ℝ) < J := by exact_mod_cast (show 0 < J by omega)
  have e : ∀ j ∈ range J, (√(2 / J) * cos (π * r * (j + 1 / 2) / J)) *
      (√(2 / J) * cos (π * s * (j + 1 / 2) / J)) =
      (2 / J) * (cos (π * r * (j + 1 / 2) / J) * cos (π * s * (j + 1 / 2) / J)) := by
    intro j _
    rw [show √(2 / J) * cos (π * r * (j + 1 / 2) / J) * (√(2 / J) * cos (π * s * (j + 1 / 2) / J))
      = (√(2 / J) * √(2 / J)) * (cos (π * r * (j + 1 / 2) / J) * cos (π * s * (j + 1 / 2) / J)) by ring,
      Real.mul_self_sqrt (by positivity)]
  rw [sum_congr rfl e, ← mul_sum, cos_orth hr hs]
  split_ifs with h1 h2
  · omega
  · field_simp
  · simp

/-- The orthonormal DCT-II matrix: weight √(1/J) on row 0, √(2/J) on the
others (rows 1..J−1 are the code's). -/
def dmat (J : ℕ) : Matrix (Fin J) (Fin J) ℝ := fun r j =>
  (if (r : ℕ) = 0 then √(1 / J) else √(2 / J)) * cos (π * (r : ℕ) * ((j : ℕ) + 1 / 2) / J)

/-- D Dᵀ = 1 and Dᵀ D = 1: the orthonormal DCT-II is inverted by its transpose. -/
theorem dct_mul (J : ℕ) : dmat J * (dmat J).transpose = 1 ∧ (dmat J).transpose * dmat J = 1 := by
  have h : dmat J * (dmat J).transpose = 1 := by
    ext r s
    have hJ : (0 : ℝ) < J := by exact_mod_cast (show 0 < J by have := r.2; omega)
    rw [Matrix.mul_apply, Matrix.one_apply]
    simp only [Matrix.transpose_apply, dmat]
    have e : ∀ j : Fin J, (if (r : ℕ) = 0 then √(1 / J) else √(2 / J)) * cos (π * (r : ℕ) * ((j : ℕ) + 1 / 2) / J) *
        ((if (s : ℕ) = 0 then √(1 / J) else √(2 / J)) * cos (π * (s : ℕ) * ((j : ℕ) + 1 / 2) / J)) =
        ((if (r : ℕ) = 0 then √(1 / J) else √(2 / J)) * (if (s : ℕ) = 0 then √(1 / J) else √(2 / J))) *
        (cos (π * (r : ℕ) * ((j : ℕ) + 1 / 2) / J) * cos (π * (s : ℕ) * ((j : ℕ) + 1 / 2) / J)) := fun j => by ring
    simp_rw [e]
    rw [← mul_sum, Fin.sum_univ_eq_sum_range (fun j => cos (π * (r : ℕ) * (j + 1 / 2) / J) *
      cos (π * (s : ℕ) * (j + 1 / 2) / J)) J, cos_orth r.2 s.2]
    by_cases hrs : r = s
    · subst hrs
      by_cases h0 : (r : ℕ) = 0
      · simp only [h0, ↓reduceIte]; rw [Real.mul_self_sqrt (by positivity)]; field_simp
      · simp only [h0, ↓reduceIte]; rw [Real.mul_self_sqrt (by positivity)]; field_simp
    · have hv : (r : ℕ) ≠ s := fun e => hrs (Fin.ext e)
      simp only [hv, hrs, ↓reduceIte, mul_zero]
  exact ⟨h, mul_eq_one_comm.1 h⟩

end Crimlab.Dct
