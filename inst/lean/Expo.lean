/-
  crimlab: inst/lean/Expo.lean

  Exposure designs, read from the code (tailwd(), hetfx()).

    * tailwd(): the tailwind spd cos((dir + 180 - course) pi / 180) is at
      most the wind speed in size, equals the speed for a wind from
      straight behind (dir = course - 180) and is 0 for a crosswind.
    * hetfx(): the contrast matrix [I 0] - [0 I] of successive differences
      gives R b = 0 exactly when every effect is the same, the null
      hypothesis of the joint Wald test.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Expo

/-- tailwd(): the tailwind component of a wind of speed s from direction d
for a course c, in degrees. -/
def tail (s d c : ℝ) : ℝ := s * Real.cos ((d + 180 - c) * (Real.pi / 180))

/-- tailwd(): the component is at most the speed in size. -/
theorem tail_le (s d c : ℝ) : |tail s d c| ≤ |s| := by
  unfold tail
  rw [abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg s) (Real.abs_cos_le_one _)

/-- tailwd(): a wind from straight behind gives its whole speed. -/
theorem tail_behind (s c : ℝ) : tail s (c - 180) c = s := by
  unfold tail
  rw [show c - 180 + 180 - c = 0 by ring, zero_mul, Real.cos_zero, mul_one]

/-- tailwd(): a wind across the course (from c - 90 or c - 270) gives 0. -/
theorem tail_cross (s c : ℝ) : tail s (c - 90) c = 0 ∧ tail s (c - 270) c = 0 := by
  unfold tail
  constructor
  · rw [show (c - 90 + 180 - c) * (Real.pi / 180) = Real.pi / 2 by ring, Real.cos_pi_div_two,
      mul_zero]
  · rw [show (c - 270 + 180 - c) * (Real.pi / 180) = -(Real.pi / 2) by ring, Real.cos_neg,
      Real.cos_pi_div_two, mul_zero]

/-- hetfx(): the successive differences b_i - b_(i+1) of the k + 1 effects
are all 0 exactly when all the effects are equal. -/
theorem contrast_zero_iff {k : ℕ} (b : Fin (k + 1) → ℝ) :
    (∀ i : Fin k, b i.castSucc - b i.succ = 0) ↔ ∀ i j, b i = b j := by
  constructor
  · intro h
    have h0 : ∀ j : Fin (k + 1), b j = b 0 := by
      intro j
      induction j using Fin.induction with
      | zero => rfl
      | succ i ih => have := h i; linarith
    intro i j
    rw [h0 i, h0 j]
  · intro h i
    rw [h i.castSucc i.succ, sub_self]

end Crimlab.Expo
