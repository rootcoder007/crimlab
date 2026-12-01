/-
  crimlab: inst/lean/Eck.lean

  The Eckart-Young step of corran() (internal vector model, R/corran.R):
  minimise L(X; Y) = ‖X Yᵀ − P‖_F² with P = K Λ Lᵀ; the code returns
  Y = the first r columns of L (orthonormal) and X = P Y.

    * lp_top: for weights 0 ≤ w ≤ 1 with ∑ w = ∑ c (c the indicator of the
      first r indices) and λ at least t on those indices and at most t
      after, ∑ λ w ≤ ∑ λ c.
    * proj_diag: a matrix Z with Zᵀ Z = 1 has (Z Zᵀ)_jj in [0, 1].
    * ky_fan: for G = V diag(λ) Vᵀ (V orthogonal, λ non-increasing) and
      any Y with orthonormal columns, tr(Yᵀ G Y) ≤ λ_1 + … + λ_r.
    * ls_split: for Yᵀ Y = 1, L(X; Y) = ‖X − P Y‖² + ‖P‖² − tr(Yᵀ PᵀP Y).
    * eck_opt: hence over all X and all Y with orthonormal columns
      L(X; Y) ≥ ‖P‖² − (λ_1 + … + λ_r), λ the eigenvalues of PᵀP, and the
      code's (P L_r, L_r) attains it. Products X Yᵀ with any Y, and every
      M of rank at most r: Eck2.lean and Eck3.lean (eck_young).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Matrix

namespace Crimlab.Eck

variable {N : ℕ}

/-- ∑ λ w ≤ ∑ λ c for 0 ≤ w ≤ 1, ∑ w = ∑ c, c ∈ {0, 1}, λ ≥ t where c = 1 and
λ ≤ t where c = 0 (the linear-programming step of Ky Fan's inequality). -/
lemma lp_top (lam w c : Fin N → ℝ) (t : ℝ) (hw0 : ∀ j, 0 ≤ w j) (hw1 : ∀ j, w j ≤ 1)
    (hc : ∀ j, c j = 0 ∨ c j = 1) (hsum : ∑ j, w j = ∑ j, c j)
    (hhi : ∀ j, c j = 1 → t ≤ lam j) (hlo : ∀ j, c j = 0 → lam j ≤ t) :
    ∑ j, lam j * w j ≤ ∑ j, lam j * c j := by
  have h : ∀ j, lam j * (w j - c j) ≤ t * (w j - c j) := by
    intro j
    rcases hc j with h0 | h1
    · rw [h0, sub_zero]; exact mul_le_mul_of_nonneg_right (hlo j h0) (hw0 j)
    · rw [h1]; exact mul_le_mul_of_nonpos_right (hhi j h1) (by linarith [hw1 j])
  have hs := sum_le_sum fun j (_ : j ∈ univ) => h j
  rw [← mul_sum, sum_sub_distrib, hsum, sub_self, mul_zero] at hs
  simp only [mul_sub, sum_sub_distrib] at hs
  linarith

/-- A matrix with orthonormal columns (Zᵀ Z = 1) has 0 ≤ (Z Zᵀ)_jj ≤ 1. -/
lemma proj_diag {r : ℕ} (Z : Matrix (Fin N) (Fin r) ℝ) (hZ : Zᵀ * Z = 1) (j : Fin N) :
    0 ≤ (Z * Zᵀ) j j ∧ (Z * Zᵀ) j j ≤ 1 := by
  have hH : Z * Zᵀ * (Z * Zᵀ) = Z * Zᵀ := by
    rw [Matrix.mul_assoc, ← Matrix.mul_assoc Zᵀ, hZ, Matrix.one_mul]
  have h0 : 0 ≤ (Z * Zᵀ) j j := by
    simp only [mul_apply, transpose_apply]; exact sum_nonneg fun k _ => mul_self_nonneg _
  have hsq : ((Z * Zᵀ) j j) ^ 2 ≤ (Z * Zᵀ) j j := by
    have e := congrFun (congrFun hH j) j
    rw [mul_apply] at e
    have hs : ∀ l, (Z * Zᵀ) l j = (Z * Zᵀ) j l := fun l => by
      simp only [mul_apply, transpose_apply, mul_comm]
    have hle : (Z * Zᵀ) j j * (Z * Zᵀ) j j ≤ ∑ l, (Z * Zᵀ) j l * (Z * Zᵀ) l j := by
      simp only [hs]
      exact single_le_sum (f := fun l => (Z * Zᵀ) j l * (Z * Zᵀ) j l) (fun l _ => mul_self_nonneg _) (mem_univ j)
    rw [e] at hle; nlinarith
  exact ⟨h0, by nlinarith⟩

/-- Ky Fan: for G = V diag(λ) Vᵀ (V orthogonal) and Y with orthonormal columns,
tr(Yᵀ G Y) ≤ ∑ λ c under the pivot conditions of lp_top with ∑ c = r. -/
theorem ky_fan {r : ℕ} (V : Matrix (Fin N) (Fin N) ℝ) (hV' : V * Vᵀ = 1) (lam c : Fin N → ℝ)
    (t : ℝ) (Y : Matrix (Fin N) (Fin r) ℝ) (hY : Yᵀ * Y = 1) (hc : ∀ j, c j = 0 ∨ c j = 1)
    (hcs : ∑ j, c j = r) (hhi : ∀ j, c j = 1 → t ≤ lam j) (hlo : ∀ j, c j = 0 → lam j ≤ t) :
    trace (Yᵀ * (V * diagonal lam * Vᵀ) * Y) ≤ ∑ j, lam j * c j := by
  set Z := Vᵀ * Y with hZd
  have hZ : Zᵀ * Z = 1 := by
    rw [hZd, transpose_mul, transpose_transpose, Matrix.mul_assoc, ← Matrix.mul_assoc V, hV',
      Matrix.one_mul, hY]
  have e : trace (Yᵀ * (V * diagonal lam * Vᵀ) * Y) = ∑ j, lam j * (Z * Zᵀ) j j := by
    have : Yᵀ * (V * diagonal lam * Vᵀ) * Y = Zᵀ * (diagonal lam * Z) := by
      rw [hZd, transpose_mul, transpose_transpose]; simp only [Matrix.mul_assoc]
    rw [this, trace_mul_comm, Matrix.mul_assoc]
    simp only [trace, Matrix.diag, diagonal_mul]
  have hw : ∑ j, (Z * Zᵀ) j j = ∑ j, c j := by
    rw [hcs]
    have := trace_mul_comm Z Zᵀ
    simp only [trace, Matrix.diag] at this
    rw [this, hZ]; simp
  rw [e]
  exact lp_top lam _ c t (fun j => (proj_diag Z hZ j).1) (fun j => (proj_diag Z hZ j).2) hc hw hhi hlo

/-- For Yᵀ Y = 1: ‖X Yᵀ − P‖² = ‖X − P Y‖² + ‖P‖² − tr(Yᵀ PᵀP Y). -/
lemma ls_split {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (X : Matrix (Fin n) (Fin r) ℝ)
    (Y : Matrix (Fin N) (Fin r) ℝ) (hY : Yᵀ * Y = 1) :
    trace ((X * Yᵀ - P)ᵀ * (X * Yᵀ - P)) =
      trace ((X - P * Y)ᵀ * (X - P * Y)) + trace (Pᵀ * P) - trace (Yᵀ * (Pᵀ * P) * Y) := by
  have a : trace ((X * Yᵀ)ᵀ * (X * Yᵀ)) = trace (Xᵀ * X) := by
    rw [transpose_mul, transpose_transpose,
      show Y * Xᵀ * (X * Yᵀ) = Y * (Xᵀ * X * Yᵀ) by simp only [Matrix.mul_assoc],
      trace_mul_comm, Matrix.mul_assoc, hY, Matrix.mul_one]
  have b : trace ((X * Yᵀ)ᵀ * P) = trace (Xᵀ * (P * Y)) := by
    rw [transpose_mul, transpose_transpose, Matrix.mul_assoc, trace_mul_comm, Matrix.mul_assoc]
  have c : trace (Pᵀ * (X * Yᵀ)) = trace (Xᵀ * (P * Y)) := by
    rw [← trace_transpose, transpose_mul, transpose_transpose, b]
  have d : trace ((P * Y)ᵀ * X) = trace (Xᵀ * (P * Y)) := by
    rw [← trace_transpose, transpose_mul, transpose_transpose]
  have e : trace ((P * Y)ᵀ * (P * Y)) = trace (Yᵀ * (Pᵀ * P) * Y) := by
    rw [transpose_mul]; simp only [Matrix.mul_assoc]
  simp only [transpose_sub, Matrix.sub_mul, Matrix.mul_sub, trace_sub]
  rw [a, b, c, d, e]; ring

lemma ind_sum {r : ℕ} (hr : r ≤ N) :
    ∑ j : Fin N, (if (j : ℕ) < r then (1 : ℝ) else 0) = r := by
  rw [Fin.sum_univ_eq_sum_range (fun i => if i < r then (1 : ℝ) else 0) N,
    ← Finset.sum_range_add_sum_Ico _ hr]
  rw [sum_congr rfl (fun i hi => show (if i < r then (1 : ℝ) else 0) = 1 by simp [mem_range.1 hi]),
    sum_congr rfl (fun i hi => show (if i < r then (1 : ℝ) else 0) = 0 by
      rw [mem_Ico] at hi; simp only [ite_eq_right_iff]; omega)]
  simp

/-- corran(): for P with PᵀP = V diag(λ) Vᵀ (V orthogonal, λ non-increasing,
the code's eigen-decomposition) and 1 ≤ r ≤ N, every X and every Y with
orthonormal columns give ‖X Yᵀ − P‖² ≥ ‖P‖² − (λ_1 + … + λ_r). -/
theorem eck_lower {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV' : V * Vᵀ = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ)
    (hanti : ∀ i j : Fin N, i ≤ j → lam j ≤ lam i) (hr1 : 1 ≤ r) (hr : r ≤ N)
    (X : Matrix (Fin n) (Fin r) ℝ) (Y : Matrix (Fin N) (Fin r) ℝ) (hY : Yᵀ * Y = 1) :
    trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) ≤
      trace ((X * Yᵀ - P)ᵀ * (X * Yᵀ - P)) := by
  rw [ls_split P X Y hY]
  have h0 : 0 ≤ trace ((X - P * Y)ᵀ * (X - P * Y)) := by
    simp only [trace, Matrix.diag, mul_apply, transpose_apply]
    exact sum_nonneg fun _ _ => sum_nonneg fun _ _ => mul_self_nonneg _
  set k : Fin N := ⟨r - 1, by omega⟩
  have hk := ky_fan V hV' lam (fun j => if (j : ℕ) < r then 1 else 0) (lam k) Y hY
    (fun j => by by_cases h : (j : ℕ) < r <;> simp [h]) (ind_sum hr)
    (fun j hj => hanti j k (by
      by_cases h : (j : ℕ) < r
      · rw [Fin.le_iff_val_le_val]; simp only [k]; omega
      · simp [h] at hj))
    (fun j hj => hanti k j (by
      by_cases h : (j : ℕ) < r
      · simp [h] at hj
      · rw [Fin.le_iff_val_le_val]; simp only [k]; omega))
  rw [← hG] at hk
  linarith

/-- The selection of the first r columns. -/
def sel (N r : ℕ) : Matrix (Fin N) (Fin r) ℝ := fun i j => if (i : ℕ) = j then 1 else 0

lemma sel_orth {r : ℕ} (hr : r ≤ N) : (sel N r)ᵀ * sel N r = 1 := by
  ext a b
  simp only [mul_apply, transpose_apply, sel, one_apply]
  rw [sum_eq_single (Fin.castLE hr a)]
  · by_cases h : a = b
    · subst h; simp
    · simp [h, Fin.val_ne_of_ne h]
  · intro i _ hi
    have : (i : ℕ) ≠ a := fun e => hi (Fin.ext (by simp [e]))
    simp [this]
  · simp

lemma sel_diag {r : ℕ} (j : Fin N) :
    (sel N r * (sel N r)ᵀ) j j = if (j : ℕ) < r then 1 else 0 := by
  simp only [mul_apply, transpose_apply, sel]
  by_cases h : (j : ℕ) < r
  · rw [sum_eq_single ⟨j, h⟩]
    · simp [h]
    · intro b _ hb
      have : (j : ℕ) ≠ b := fun e => hb (Fin.ext e.symm)
      simp [this]
    · simp
  · simp only [h, ↓reduceIte]
    exact sum_eq_zero fun b _ => by
      have : (j : ℕ) ≠ b := by omega
      simp [this]

/-- corran(): the code's solution Y = first r columns of V, X = P Y attains
the bound of eck_lower: ‖X Yᵀ − P‖² = ‖P‖² − (λ_1 + … + λ_r). -/
theorem eck_attain {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV : Vᵀ * V = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ) (hr : r ≤ N) :
    trace ((P * (V * sel N r) * (V * sel N r)ᵀ - P)ᵀ * (P * (V * sel N r) * (V * sel N r)ᵀ - P)) =
      trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) := by
  have hY : (V * sel N r)ᵀ * (V * sel N r) = 1 := by
    rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Vᵀ, hV, Matrix.one_mul, sel_orth hr]
  have e : (V * sel N r)ᵀ * (Pᵀ * P) * (V * sel N r) = (sel N r)ᵀ * (diagonal lam * sel N r) := by
    rw [hG, transpose_mul]; simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Vᵀ V, hV, Matrix.one_mul, ← Matrix.mul_assoc Vᵀ V, hV, Matrix.one_mul]
  have ht : trace ((V * sel N r)ᵀ * (Pᵀ * P) * (V * sel N r)) =
      ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) := by
    rw [e, trace_mul_comm (sel N r)ᵀ, Matrix.mul_assoc]
    simp only [trace, Matrix.diag, diagonal_mul, sel_diag]
  rw [ls_split P (P * (V * sel N r)) (V * sel N r) hY, sub_self, ht]
  simp

end Crimlab.Eck
