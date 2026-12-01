/-
  crimlab: inst/lean/Proc.lean

  Orthogonal Procrustes as mdsbt() codes it (R/mdsbt.R, src/mdsbt.cpp): with
  the SVD Xᵀ Y = A Φ Cᵀ (A, C orthogonal, Φ = diag(φ), φ ≥ 0) the rotation
  T = C Aᵀ minimises ‖Y Q − X‖_F² over all orthogonal Q (proc_opt), with
  ‖Z‖_F² = tr(Zᵀ Z) = ∑ z_ij² (frob_sum). No rectangular SVD is built: the
  SVD is the code's input, and the bound is elementary.

    * orth_entry: entries of an orthogonal matrix lie in [−1, 1].
    * diag_tr: tr(diag(φ) O) ≤ ∑ φ for φ ≥ 0 and O orthogonal (the form of
      von Neumann's trace inequality needed here).
    * frob_rot: ‖Y Q − X‖² = ‖Y‖² + ‖X‖² − 2 tr(Xᵀ Y Q) for Q Qᵀ = 1.

  Source: P. H. Schönemann, A generalized solution of the orthogonal
  Procrustes problem, Psychometrika 31(1) (1966), 1-10,
  doi:10.1007/BF02289451: the problem (1.1)-(1.3), p. 1, with A = Y, B = X,
  T = Q; S = A'B (1.9), p. 2; the solution T = WV' (1.17), p. 3; its
  sufficiency, section 2, pp. 3-4 ((2.1)-(2.5): maximise tr(T'S)). With
  S = Yᵀ X = C diag(φ) Aᵀ, W = C and V = A, so T = C Aᵀ (proc_opt).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Matrix

namespace Crimlab.Proc

variable {m : ℕ}

/-- Entries of an orthogonal matrix (Oᵀ O = 1) are at most 1 in absolute value. -/
lemma orth_entry {O : Matrix (Fin m) (Fin m) ℝ} (hO : Oᵀ * O = 1) (i j : Fin m) : |O i j| ≤ 1 := by
  have h := congrFun (congrFun hO j) j
  simp only [mul_apply, transpose_apply, one_apply_eq] at h
  have hle : O i j * O i j ≤ ∑ k, O k j * O k j :=
    single_le_sum (f := fun k => O k j * O k j) (fun k _ => mul_self_nonneg _) (mem_univ i)
  rw [h] at hle
  rw [← sq_le_one_iff_abs_le_one, sq]; exact hle

/-- tr(diag(φ) O) ≤ ∑ φ for φ ≥ 0 and O orthogonal. -/
lemma diag_tr {O : Matrix (Fin m) (Fin m) ℝ} (hO : Oᵀ * O = 1) (φ : Fin m → ℝ) (hφ : ∀ i, 0 ≤ φ i) :
    trace (diagonal φ * O) ≤ ∑ i, φ i := by
  simp only [trace, Matrix.diag, diagonal_mul]
  exact sum_le_sum fun i _ => by
    have := (abs_le.1 (orth_entry hO i i)).2
    nlinarith [hφ i]

variable {n : ℕ}

/-- ‖Y Q − X‖² = ‖Y‖² + ‖X‖² − 2 tr(Xᵀ Y Q) when Q Qᵀ = 1 (‖Z‖² = tr(Zᵀ Z)). -/
theorem frob_rot (X Y : Matrix (Fin n) (Fin m) ℝ) {Q : Matrix (Fin m) (Fin m) ℝ} (hQ : Q * Qᵀ = 1) :
    trace ((Y * Q - X)ᵀ * (Y * Q - X)) = trace (Yᵀ * Y) + trace (Xᵀ * X) - 2 * trace (Xᵀ * Y * Q) := by
  have h1 : trace ((Y * Q)ᵀ * (Y * Q)) = trace (Yᵀ * Y) := by
    rw [transpose_mul, show Qᵀ * Yᵀ * (Y * Q) = Qᵀ * (Yᵀ * Y * Q) by simp only [Matrix.mul_assoc],
      trace_mul_comm, Matrix.mul_assoc, hQ, Matrix.mul_one]
  have h2 : trace ((Y * Q)ᵀ * X) = trace (Xᵀ * Y * Q) := by
    rw [← trace_transpose, transpose_mul, transpose_transpose, Matrix.mul_assoc]
  have h3 : trace (Xᵀ * (Y * Q)) = trace (Xᵀ * Y * Q) := by rw [Matrix.mul_assoc]
  rw [transpose_sub, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub, trace_sub, trace_sub, trace_sub, h1, h2, h3]
  ring

/-- ‖Z‖² = tr(Zᵀ Z) is the sum of the squared entries. -/
lemma frob_sum (Z : Matrix (Fin n) (Fin m) ℝ) : trace (Zᵀ * Z) = ∑ i, ∑ j, Z i j ^ 2 := by
  simp only [trace, Matrix.diag, mul_apply, transpose_apply, sq]
  exact sum_comm

/-- mdsbt(): with Xᵀ Y = A diag(φ) Cᵀ (A, C orthogonal, φ ≥ 0, the code's
SVD), T = C Aᵀ minimises ‖Y Q − X‖_F² over all orthogonal Q (Schönemann
1966, (1.17), p. 3, and section 2, pp. 3-4). -/
theorem proc_opt (X Y : Matrix (Fin n) (Fin m) ℝ) (A C : Matrix (Fin m) (Fin m) ℝ) (φ : Fin m → ℝ)
    (hA : Aᵀ * A = 1) (hC : Cᵀ * C = 1) (hC' : C * Cᵀ = 1) (hφ : ∀ i, 0 ≤ φ i)
    (hM : Xᵀ * Y = A * diagonal φ * Cᵀ) (Q : Matrix (Fin m) (Fin m) ℝ) (hQ : Qᵀ * Q = 1)
    (hQ' : Q * Qᵀ = 1) :
    trace ((Y * (C * Aᵀ) - X)ᵀ * (Y * (C * Aᵀ) - X)) ≤ trace ((Y * Q - X)ᵀ * (Y * Q - X)) := by
  have hT : (C * Aᵀ) * (C * Aᵀ)ᵀ = 1 := by
    rw [transpose_mul, transpose_transpose, Matrix.mul_assoc, ← Matrix.mul_assoc Aᵀ, hA,
      Matrix.one_mul, hC']
  rw [frob_rot X Y hT, frob_rot X Y hQ']
  have e1 : trace (Xᵀ * Y * (C * Aᵀ)) = ∑ i, φ i := by
    have : A * diagonal φ * Cᵀ * (C * Aᵀ) = A * (diagonal φ * Aᵀ) := by
      rw [Matrix.mul_assoc (A * diagonal φ), ← Matrix.mul_assoc Cᵀ, hC, Matrix.one_mul, Matrix.mul_assoc]
    rw [hM, this, trace_mul_comm, Matrix.mul_assoc, hA, Matrix.mul_one, trace_diagonal]
  have hO : (Cᵀ * Q * A)ᵀ * (Cᵀ * Q * A) = 1 := by
    rw [transpose_mul, transpose_mul, transpose_transpose]
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc C Cᵀ, hC', Matrix.one_mul, ← Matrix.mul_assoc Qᵀ Q, hQ, Matrix.one_mul, hA]
  have e2 : trace (Xᵀ * Y * Q) ≤ ∑ i, φ i := by
    rw [hM, show A * diagonal φ * Cᵀ * Q = A * (diagonal φ * (Cᵀ * Q)) by simp only [Matrix.mul_assoc],
      trace_mul_comm, Matrix.mul_assoc]
    exact diag_tr hO φ hφ
  linarith

end Crimlab.Proc
