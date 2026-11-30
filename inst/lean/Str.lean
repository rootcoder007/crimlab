/-
  crimlab: inst/lean/Str.lean

  Stronger forms of round-4 facts.

    * jacknw() (R/jacknw.R): the code checks γ ≥ 0, R ≥ 0, row sums of R at
      most 1 and I − R non-singular, then solves λ = γ + λ R. Then λ ≥ 0
      (jk_nonneg) and λ ≥ γ (jk_ge2), with no assumption on λ: the negative
      part w = max(−λ, 0) satisfies w ≤ w R, the row sums force w = w R,
      and the non-singularity forces w = 0.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Matrix

namespace Crimlab.Str

variable {n : ℕ} (R : Matrix (Fin n) (Fin n) ℝ) (γ l : Fin n → ℝ)

/-- The negative part w = max(−λ, 0) satisfies w_j ≤ ∑_i w_i R_ij. -/
lemma neg_sub (hγ : ∀ j, 0 ≤ γ j) (hR : ∀ i j, 0 ≤ R i j) (h : l = γ + vecMul l R) (j : Fin n) :
    max (-l j) 0 ≤ ∑ i, max (-l i) 0 * R i j := by
  have hs : 0 ≤ ∑ i, max (-l i) 0 * R i j := sum_nonneg fun i _ => mul_nonneg (le_max_right _ _) (hR i j)
  refine max_le ?_ hs
  have e := congrFun h j
  simp only [Pi.add_apply, vecMul, dotProduct] at e
  have : -∑ i, l i * R i j ≤ ∑ i, max (-l i) 0 * R i j := by
    rw [← sum_neg_distrib]
    exact sum_le_sum fun i _ => by
      rw [← neg_mul]; exact mul_le_mul_of_nonneg_right (le_max_left _ _) (hR i j)
  linarith [hγ j]

/-- jacknw(): λ = γ + λ R with γ ≥ 0, R ≥ 0, row sums ≤ 1 and det(I − R) ≠ 0
(the code's checks) gives λ ≥ 0. -/
theorem jk_nonneg (hγ : ∀ j, 0 ≤ γ j) (hR : ∀ i j, 0 ≤ R i j) (hrow : ∀ i, ∑ j, R i j ≤ 1)
    (hdet : (1 - R).det ≠ 0) (h : l = γ + vecMul l R) (j : Fin n) : 0 ≤ l j := by
  set w : Fin n → ℝ := fun i => max (-l i) 0 with hwdef
  have hw0 : ∀ i, 0 ≤ w i := fun i => le_max_right _ _
  have hle : ∀ j, w j ≤ ∑ i, w i * R i j := neg_sub R γ l hγ hR h
  have htot : ∑ j, ∑ i, w i * R i j ≤ ∑ j, w j := by
    rw [sum_comm]
    exact sum_le_sum fun i _ => by
      rw [← mul_sum]; exact mul_le_of_le_one_right (hw0 i) (hrow i)
  have hz : ∀ j, ∑ i, w i * R i j - w j = 0 := by
    have hs : ∑ j, (∑ i, w i * R i j - w j) = 0 := by
      apply le_antisymm
      · rw [sum_sub_distrib]; linarith
      · exact sum_nonneg fun j _ => sub_nonneg.2 (hle j)
    intro j
    exact (sum_eq_zero_iff_of_nonneg fun j _ => sub_nonneg.2 (hle j)).1 hs j (mem_univ _)
  have hv : vecMul w (1 - R) = 0 := by
    funext j
    rw [vecMul_sub, vecMul_one, Pi.sub_apply, Pi.zero_apply]
    simp only [vecMul, dotProduct]
    linarith [hz j]
  have hw : w = 0 := eq_zero_of_vecMul_eq_zero hdet hv
  have := congrFun hw j
  simp only [hwdef, Pi.zero_apply] at this
  linarith [le_max_left (-l j) 0]

/-- jacknw(): under the code's checks λ ≥ γ, with no assumption on λ. -/
theorem jk_ge2 (hγ : ∀ j, 0 ≤ γ j) (hR : ∀ i j, 0 ≤ R i j) (hrow : ∀ i, ∑ j, R i j ≤ 1)
    (hdet : (1 - R).det ≠ 0) (h : l = γ + vecMul l R) (j : Fin n) : γ j ≤ l j := by
  have hs : 0 ≤ vecMul l R j := by
    simp only [vecMul, dotProduct]
    exact sum_nonneg fun i _ => mul_nonneg (jk_nonneg R γ l hγ hR hrow hdet h i) (hR i j)
  have e := congrFun h j
  simp only [Pi.add_apply] at e
  linarith

/-- The hypotheses are satisfiable: R = 0 (no routing), λ = γ. -/
example : (1 - (0 : Matrix (Fin 2) (Fin 2) ℝ)).det ≠ 0 := by simp

end Crimlab.Str
