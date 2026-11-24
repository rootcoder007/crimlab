/-
  crimlab: inst/lean/Svs.lean

  Scaling of votes, read from src/svt.cpp (votagr(), optcls(), ordocl(),
  procrs(), nrmvec()).

    * votagr(): the agreement of two legislators, the share of votes both
      cast that agree, lies in [0, 1] and is symmetric.
    * optcls(): the classification errors of the best cut are at most the
      minority side min(ny, n - ny) that the code starts from, so the
      proportional reduction in error (null - err) / null lies in [0, 1].
    * procrs(): the rotation Q with Q Q' = I keeps inner products, hence
      distances; the rotated configuration X_c Q + mean(T) of a centred X
      has the target's centroid.
    * nrmvec(): the normal vector b / |b| has length 1; R^2 = 1 - sr / st
      is at most 1.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Svs

open Finset

/-- votagr(): the share of the m votes on which x and y agree. -/
def agree {m : ℕ} (x y : Fin m → ℝ) : ℝ := ((univ.filter fun k => x k = y k).card : ℝ) / m

/-- votagr(): the agreement lies in [0, 1]. -/
theorem agree_mem {m : ℕ} (x y : Fin m → ℝ) : 0 ≤ agree x y ∧ agree x y ≤ 1 := by
  unfold agree
  refine ⟨by positivity, ?_⟩
  rcases Nat.eq_zero_or_pos m with h | h
  · subst h; simp
  · rw [div_le_one (by exact_mod_cast h)]
    have := card_filter_le (univ : Finset (Fin m)) fun k => x k = y k
    rw [card_univ, Fintype.card_fin] at this
    exact_mod_cast this

/-- votagr(): the agreement matrix is symmetric. -/
theorem agree_symm {m : ℕ} (x y : Fin m → ℝ) : agree x y = agree y x := by
  unfold agree
  congr 3
  ext k
  simp [eq_comm]

/-- optcls(): the best cut's errors, a minimum taken from the null errors
min(ny, n - ny), are at most the null errors. -/
theorem best_le_null (nul e : ℕ) : min nul e ≤ nul := min_le_left _ _

/-- optcls(): the proportional reduction in error lies in [0, 1]. -/
theorem apre_mem (nul e : ℝ) (h0 : 0 ≤ e) (h1 : e ≤ nul) (hn : 0 < nul) :
    0 ≤ (nul - e) / nul ∧ (nul - e) / nul ≤ 1 :=
  ⟨div_nonneg (by linarith) hn.le, (div_le_one hn).2 (by linarith)⟩

/-- procrs(): a rotation with Q Q' = I keeps the inner product of two rows,
so distances and angles of the configuration are unchanged. -/
theorem rot_dot {d : ℕ} (Q : Matrix (Fin d) (Fin d) ℝ) (hQ : Q * Q.transpose = 1)
    (x y : Fin d → ℝ) : Matrix.vecMul x Q ⬝ᵥ Matrix.vecMul y Q = x ⬝ᵥ y := by
  rw [← Matrix.mulVec_transpose, dotProduct_comm, Matrix.dotProduct_mulVec,
    Matrix.vecMul_vecMul, hQ, Matrix.vecMul_one, dotProduct_comm]

/-- procrs(): the rotated centred configuration has column sums 0, so after
adding the target means its centroid is the target's. -/
theorem rot_centroid {n d : ℕ} (X : Fin n → Fin d → ℝ) (Q : Fin d → Fin d → ℝ)
    (hX : ∀ k, ∑ i, X i k = 0) (j : Fin d) : ∑ i, ∑ k, X i k * Q k j = 0 := by
  rw [sum_comm]
  exact sum_eq_zero fun k _ => by rw [← sum_mul, hX k, zero_mul]

/-- nrmvec(): the normal vector b / |b| has length 1. -/
theorem unit_norm {d : ℕ} (b : Fin d → ℝ) (h : 0 < ∑ k, b k ^ 2) :
    ∑ k, (b k / Real.sqrt (∑ l, b l ^ 2)) ^ 2 = 1 := by
  simp_rw [div_pow, Real.sq_sqrt h.le]
  rw [← sum_div, div_self h.ne']

/-- nrmvec(): R^2 = 1 - sr / st is at most 1. -/
theorem r2_le_one (sr st : ℝ) (hr : 0 ≤ sr) (ht : 0 < st) : 1 - sr / st ≤ 1 := by
  have := div_nonneg hr ht.le
  linarith

end Crimlab.Svs
