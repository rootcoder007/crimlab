/-
  crimlab: inst/lean/Fml.lean

  Fairness and decomposition formulas, read from the code (gelbd(),
  medpth(), fdrep(), ladrbd()).

    * gelbd(): with y = Z b + X g + e and weighted normal equations
      Z' W e = 0, the base coefficient A Z' W y (A Z' W Z = I) is
      b + (A Z' W X) g: base minus full is the sum of Gamma_j gamma_j the
      code adds up, an exact identity, not an approximation.
    * medpth(): te = nde0 + nie1 = nde1 + nie0, int = nde1 - nde0 =
      nie1 - nie0, and the two proportions of te sum to 1.
    * fdrep(): the repaired value (1 - lambda) x + lambda t is x at
      lambda = 0, the group-free target t at lambda = 1, and its distance
      to t is (1 - lambda) |x - t|.
    * ladrbd(): an update, taken only when the loss l is below the best
      b by more than eta, rounds l to the eta grid and so lies below b:
      the reported best never rises.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Fml

/-- gelbd(): the Gelbach identity behind the decomposition. `M` is Z' W
and `A` the inverse of Z' W Z. -/
theorem gelbach {n p q : ℕ} (Z : Matrix (Fin n) (Fin p) ℝ) (X : Matrix (Fin n) (Fin q) ℝ)
    (M : Matrix (Fin p) (Fin n) ℝ) (A : Matrix (Fin p) (Fin p) ℝ) (b : Fin p → ℝ)
    (g : Fin q → ℝ) (e : Fin n → ℝ) (hA : A * (M * Z) = 1) (he : M.mulVec e = 0) :
    A.mulVec (M.mulVec (Z.mulVec b + X.mulVec g + e)) = b + (A * M * X).mulVec g := by
  rw [Matrix.mulVec_add, Matrix.mulVec_add, he, Matrix.mulVec_zero, add_zero,
    Matrix.mulVec_mulVec, Matrix.mulVec_add, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec,
    Matrix.mul_assoc A M Z, hA, Matrix.one_mulVec]

/-- medpth(): te = p11 - p00 splits as nde0 + nie1 and as nde1 + nie0. -/
theorem te_split (p00 p01 p10 p11 : ℝ) :
    p11 - p00 = (p10 - p00) + (p11 - p10) ∧ p11 - p00 = (p11 - p01) + (p01 - p00) :=
  ⟨by ring, by ring⟩

/-- medpth(): the interaction int = nde1 - nde0 equals nie1 - nie0. -/
theorem int_eq (p00 p01 p10 p11 : ℝ) :
    (p11 - p01) - (p10 - p00) = (p11 - p10) - (p01 - p00) := by ring

/-- medpth(): the proportions nde0 / te and nie1 / te sum to 1. -/
theorem pm_sum (p00 p10 p11 : ℝ) (h : p11 - p00 ≠ 0) :
    (p10 - p00) / (p11 - p00) + (p11 - p10) / (p11 - p00) = 1 := by
  rw [← add_div, show p10 - p00 + (p11 - p10) = p11 - p00 by ring, div_self h]

/-- fdrep(): no repair at lambda = 0 and the full target at lambda = 1. -/
theorem rep_ends (x t : ℝ) : (1 - 0) * x + 0 * t = x ∧ (1 - 1) * x + 1 * t = t :=
  ⟨by ring, by ring⟩

/-- fdrep(): the repaired value is (1 - lambda) |x - t| from the target. -/
theorem rep_dist (x t l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    |(1 - l) * x + l * t - t| = (1 - l) * |x - t| := by
  rw [show (1 - l) * x + l * t - t = (1 - l) * (x - t) by ring, abs_mul,
    abs_of_nonneg (by linarith : 0 ≤ 1 - l)]

/-- ladrbd(): an update taken when l < b - eta gives eta round(l / eta) < b. -/
theorem ladder_drop (l b eta : ℝ) (he : 0 < eta) (h : l < b - eta) :
    eta * (round (l / eta) : ℝ) < b := by
  have h1 : (round (l / eta) : ℝ) ≤ l / eta + 1 / 2 := by
    have := abs_sub_round (l / eta)
    rw [abs_le] at this
    linarith [this.1]
  have h2 : eta * (round (l / eta) : ℝ) ≤ l + eta / 2 := by
    calc eta * (round (l / eta) : ℝ) ≤ eta * (l / eta + 1 / 2) :=
          mul_le_mul_of_nonneg_left h1 he.le
      _ = l + eta / 2 := by field_simp
  linarith

end Crimlab.Fml
