/-
  crimlab: inst/lean/Trial.lean

  Designs of experiments (ltnsq(), fct2k(), blndix()).

    * The cyclic square L(i, j) = i + j mod k is Latin: no symbol repeats in
      a row or in a column. Paired with 2 i + j mod k every pair of symbols
      occurs at most once (so exactly once over the k^2 cells): the two
      squares are orthogonal; and for odd k the second square is Latin
      too.
    * A factorial effect (2 / N) sum x y for a column x of +1 and -1 is
      2 / N times the total response at +1 less that at -1: with half the
      runs at each level, the difference of the two means.
    * Blinding: Bang's index p_c - p_w lies in [-1, 1]; James's index
      (1 + P + (1 - P) kappa) / 2 lies in [P, 1] for kappa in [-1, 1].
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Trial

/-- No symbol repeats within a row of the cyclic square. -/
theorem cyclic_row (k : ℕ) (i : ZMod k) : Function.Injective fun j : ZMod k => i + j :=
  add_right_injective i

/-- No symbol repeats within a column of the cyclic square. -/
theorem cyclic_col (k : ℕ) (j : ZMod k) : Function.Injective fun i : ZMod k => i + j :=
  add_left_injective j

/-- The squares i + j and 2 i + j are orthogonal: a pair of symbols
determines its cell. -/
theorem graeco_pair (k : ℕ) :
    Function.Injective fun c : ZMod k × ZMod k => (c.1 + c.2, 2 * c.1 + c.2) := by
  rintro ⟨i, j⟩ ⟨i', j'⟩ h
  simp only [Prod.mk.injEq] at h
  obtain ⟨h1, h2⟩ := h
  have hi : i = i' := by linear_combination h2 - h1
  subst hi
  have hj : j = j' := by linear_combination h1
  rw [hj]

/-- When 2 is invertible mod k (k odd) no symbol repeats within a column
of the second square 2 i + j. -/
theorem second_col (k : ℕ) (j : ZMod k) (h : IsUnit (2 : ZMod k)) :
    Function.Injective fun i : ZMod k => 2 * i + j := by
  intro a b hab
  have : 2 * a = 2 * b := add_right_cancel hab
  exact h.mul_left_cancel this

/-- A factorial effect is 2 / N times the total response at +1 less the
total at -1. -/
theorem effect_contrast {N : ℕ} (x y : Fin N → ℝ) (hx : ∀ i, x i = 1 ∨ x i = -1) :
    2 / (N : ℝ) * ∑ i, x i * y i =
      2 / (N : ℝ) * (∑ i, (if x i = 1 then y i else 0) - ∑ i, (if x i = -1 then y i else 0)) := by
  congr 1
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rcases hx i with h | h
  · rw [h]
    norm_num
  · rw [h]
    norm_num

/-- Bang's blinding index lies in [-1, 1]. -/
theorem bang_mem (pc pw : ℝ) (c0 : 0 ≤ pc) (w0 : 0 ≤ pw) (h : pc + pw ≤ 1) :
    -1 ≤ pc - pw ∧ pc - pw ≤ 1 := by
  constructor <;> linarith

/-- James's blinding index lies between the share of "do not know" answers
and 1 when kappa lies in [-1, 1]. -/
theorem james_mem (P kappa : ℝ) (P1 : P ≤ 1) (k0 : -1 ≤ kappa) (k1 : kappa ≤ 1) :
    P ≤ (1 + P + (1 - P) * kappa) / 2 ∧ (1 + P + (1 - P) * kappa) / 2 ≤ 1 := by
  constructor <;> nlinarith

end Crimlab.Trial
