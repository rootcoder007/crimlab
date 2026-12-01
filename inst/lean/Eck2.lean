/-
  crimlab: inst/lean/Eck2.lean

  corran() (R/corran.R): the Eckart-Young bound for products X Yᵀ with Y
  not orthonormal (Eck.lean has the orthonormal case).

    * eck_gen (projection form): for any r, any symmetric idempotent Q with
      tr Q ≤ r and any M with M Q = M, ‖M − P‖² ≥ ‖P‖² − (λ_1 + … + λ_r).
      Proof: (M − P)(M − P)ᵀ = (M − PQ)(M − PQ)ᵀ + P Pᵀ − P Q Pᵀ (split_id),
      tr(P Q Pᵀ) = ∑ λ_j W_jj with W = Vᵀ Q V symmetric idempotent, so
      0 ≤ W_jj ≤ 1 (idem_diag) and ∑ W_jj = tr Q ≤ r; λ ≥ 0 (eigenvalues of
      PᵀP) and the linear-programming step lp_le.
    * eck_full: every X Yᵀ with Yᵀ Y invertible (Y of full column rank r)
      satisfies the bound, with Q = Y (Yᵀ Y)⁻¹ Yᵀ (trace r).
    * Every M of rank at most r, Y of any column rank included: Eck3.lean
      builds the projector Q onto the row space of M (trace = rank M).
-/
import Eck

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Matrix

namespace Crimlab.Eck2

variable {N : ℕ}

/-- ∑ λ w ≤ λ_1 + … + λ_r for 0 ≤ w ≤ 1, ∑ w ≤ r, λ ≥ 0 non-increasing, for every r:
for r = 0 all w vanish, for r > N the bound holds term by term. -/
lemma lp_le (lam w : Fin N → ℝ) {r : ℕ} (hl0 : ∀ j, 0 ≤ lam j)
    (hanti : ∀ i j : Fin N, i ≤ j → lam j ≤ lam i) (hw0 : ∀ j, 0 ≤ w j) (hw1 : ∀ j, w j ≤ 1)
    (hs : ∑ j, w j ≤ r) :
    ∑ j, lam j * w j ≤ ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) := by
  rcases Nat.eq_zero_or_pos r with rfl | hr1
  · have hz := (Finset.sum_eq_zero_iff_of_nonneg fun j (_ : j ∈ univ) => hw0 j).1
      (le_antisymm (by simpa using hs) (sum_nonneg fun j _ => hw0 j))
    simp [hz]
  by_cases hr : r ≤ N
  swap
  · refine sum_le_sum fun j _ => ?_
    have := j.isLt
    rw [ite_eq_left (by omega)]
    exact mul_le_mul_of_nonneg_left (hw1 j) (hl0 j)
  set t := lam ⟨r - 1, by omega⟩
  have h : ∀ j : Fin N, lam j * (w j - if (j : ℕ) < r then 1 else 0) ≤
      t * (w j - if (j : ℕ) < r then 1 else 0) := by
    intro j
    by_cases hj : (j : ℕ) < r
    · rw [ite_eq_left hj]
      have : t ≤ lam j := hanti j _ (by rw [Fin.le_def]; simp; omega)
      nlinarith [hw1 j]
    · rw [ite_eq_right hj]
      have : lam j ≤ t := hanti _ j (by rw [Fin.le_def]; simp; omega)
      nlinarith [hw0 j]
  have hsum := Finset.sum_le_sum fun j (_ : j ∈ univ) => h j
  simp only [mul_sub, ← Finset.mul_sum, Finset.sum_sub_distrib] at hsum
  rw [Crimlab.Eck.ind_sum hr] at hsum
  have ht : 0 ≤ t := hl0 _
  nlinarith

/-- A symmetric idempotent W has diagonal entries in [0, 1]: W_jj = ∑_i W_ij² ≥ W_jj². -/
lemma idem_diag (W : Matrix (Fin N) (Fin N) ℝ) (hs : Wᵀ = W) (hi : W * W = W) (j : Fin N) :
    0 ≤ W j j ∧ W j j ≤ 1 := by
  have e : W j j = ∑ i, W i j ^ 2 := by
    conv_lhs => rw [← hi]
    rw [mul_apply]
    refine sum_congr rfl fun i _ => ?_
    have : W j i = W i j := by rw [← transpose_apply W i j, hs]
    rw [this]; ring
  have h0 : 0 ≤ W j j := by rw [e]; exact sum_nonneg fun i _ => sq_nonneg _
  have h2 := single_le_sum (f := fun i => W i j ^ 2) (fun i _ => sq_nonneg _) (mem_univ j)
  rw [← e] at h2
  exact ⟨h0, by nlinarith⟩

/-- With M Q = M for a symmetric idempotent Q:
(M − P)(M − P)ᵀ = (M − P Q)(M − P Q)ᵀ + P Pᵀ − P Q Pᵀ. -/
lemma split_id {n : ℕ} (P M : Matrix (Fin n) (Fin N) ℝ) (Q : Matrix (Fin N) (Fin N) ℝ)
    (hQs : Qᵀ = Q) (hQi : Q * Q = Q) (hM : M * Q = M) :
    (M - P) * (M - P)ᵀ = (M - P * Q) * (M - P * Q)ᵀ + (P * Pᵀ - P * Q * Pᵀ) := by
  have hMt : Q * Mᵀ = Mᵀ := by rw [← hQs, ← transpose_mul, hM]
  have hPQ : P * Q * Q = P * Q := by rw [Matrix.mul_assoc, hQi]
  simp only [transpose_sub, transpose_mul, hQs, Matrix.sub_mul, Matrix.mul_sub]
  rw [← Matrix.mul_assoc M Q, hM, Matrix.mul_assoc P Q Mᵀ, hMt, ← Matrix.mul_assoc (P * Q) Q, hPQ]
  abel

lemma tr_sq_nonneg {n : ℕ} (A : Matrix (Fin n) (Fin N) ℝ) : 0 ≤ trace (A * Aᵀ) := by
  simp only [trace, Matrix.diag, mul_apply, transpose_apply]
  exact sum_nonneg fun i _ => sum_nonneg fun j _ => mul_self_nonneg _

/-- corran(): the Eckart-Young lower bound in projection form. For any symmetric
idempotent Q with tr Q ≤ r and any M with M Q = M (the rows of M lie in the range
of Q), ‖M − P‖² ≥ ‖P‖² − (λ_1 + … + λ_r), λ the eigenvalues of PᵀP in
non-increasing order. -/
theorem eck_gen {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV' : V * Vᵀ = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ)
    (hanti : ∀ i j : Fin N, i ≤ j → lam j ≤ lam i)
    (Q : Matrix (Fin N) (Fin N) ℝ) (hQs : Qᵀ = Q) (hQi : Q * Q = Q) (htr : trace Q ≤ r)
    (M : Matrix (Fin n) (Fin N) ℝ) (hM : M * Q = M) :
    trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) ≤
      trace ((M - P)ᵀ * (M - P)) := by
  have hVt : Vᵀ * V = 1 := mul_eq_one_comm.mp hV'
  have hD : (P * V)ᵀ * (P * V) = diagonal lam := by
    rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Pᵀ, hG]
    simp only [Matrix.mul_assoc]
    rw [hVt, Matrix.mul_one, ← Matrix.mul_assoc Vᵀ V, hVt, Matrix.one_mul]
  have hl0 : ∀ j, 0 ≤ lam j := by
    intro j
    have e : lam j = ((P * V)ᵀ * (P * V)) j j := by rw [hD, diagonal_apply_eq]
    rw [e, mul_apply]
    exact sum_nonneg fun i _ => by rw [transpose_apply]; exact mul_self_nonneg _
  set W := Vᵀ * Q * V with hW
  have hWs : Wᵀ = W := by
    rw [hW, transpose_mul, transpose_mul, hQs, transpose_transpose, Matrix.mul_assoc]
  have hWi : W * W = W := by
    rw [hW]; simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc V Vᵀ, hV', Matrix.one_mul, ← Matrix.mul_assoc Q Q, hQi]
  have htrW : trace W = trace Q := by
    rw [hW, trace_mul_comm, ← Matrix.mul_assoc, hV', Matrix.one_mul]
  have tQ : trace (P * Q * Pᵀ) = ∑ j, lam j * W j j := by
    rw [trace_mul_comm, ← Matrix.mul_assoc, hG]
    simp only [Matrix.mul_assoc]
    rw [trace_mul_comm V, hW]
    simp only [trace, Matrix.diag, diagonal_mul, Matrix.mul_assoc]
  have h1 : trace ((M - P)ᵀ * (M - P)) =
      trace ((M - P * Q) * (M - P * Q)ᵀ) + trace (Pᵀ * P) - trace (P * Q * Pᵀ) := by
    rw [trace_mul_comm, split_id P M Q hQs hQi hM, trace_add, trace_sub, trace_mul_comm P Pᵀ]
    ring
  have hw := idem_diag W hWs hWi
  have hsum : ∑ j, W j j ≤ r := by
    have : trace W = ∑ j, W j j := rfl
    linarith
  have hlp := lp_le lam (fun j => W j j) hl0 hanti (fun j => (hw j).1) (fun j => (hw j).2) hsum
  linarith [tr_sq_nonneg (M - P * Q)]

/-- corran(): every product X Yᵀ with Yᵀ Y invertible (Y of full column rank r) is
no better than the code's rank-r answer: the projection Q = Y (Yᵀ Y)⁻¹ Yᵀ has
trace r and X Yᵀ Q = X Yᵀ. -/
theorem eck_full {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV' : V * Vᵀ = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ)
    (hanti : ∀ i j : Fin N, i ≤ j → lam j ≤ lam i)
    (X : Matrix (Fin n) (Fin r) ℝ) (Y : Matrix (Fin N) (Fin r) ℝ) (hY : IsUnit (Yᵀ * Y).det) :
    trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) ≤
      trace ((X * Yᵀ - P)ᵀ * (X * Yᵀ - P)) := by
  have hGs : (Yᵀ * Y)ᵀ = Yᵀ * Y := by rw [transpose_mul, transpose_transpose]
  have hr' : (Yᵀ * Y) * (Yᵀ * Y)⁻¹ = 1 := mul_nonsing_inv _ hY
  refine eck_gen P V hV' lam hG hanti (Y * (Yᵀ * Y)⁻¹ * Yᵀ) ?_ ?_ ?_ (X * Yᵀ) ?_
  · rw [transpose_mul, transpose_mul, transpose_transpose, transpose_nonsing_inv, hGs,
      Matrix.mul_assoc]
  · simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Yᵀ Y, ← Matrix.mul_assoc (Yᵀ * Y) (Yᵀ * Y)⁻¹, hr', Matrix.one_mul]
  · rw [trace_mul_comm, ← Matrix.mul_assoc, hr', trace_one, Fintype.card_fin]
  · simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Yᵀ Y, ← Matrix.mul_assoc (Yᵀ * Y) (Yᵀ * Y)⁻¹, hr', Matrix.one_mul]

end Crimlab.Eck2
