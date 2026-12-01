/-
  crimlab: inst/lean/Eck3.lean

  corran() (R/corran.R): the Eckart-Young theorem for every real matrix,
  rank-deficient ones included. With PᵀP = V diag(λ) Vᵀ (V orthogonal,
  λ_1 ≥ … ≥ λ_N ≥ 0, the squared singular values of P):

    * spec: the spectral theorem for a real symmetric matrix in the form
      A = U diag(μ) Uᵀ, U Uᵀ = 1 (Mathlib's eigenvectorUnitary over ℝ).
    * eig_sorted: such a decomposition exists with μ non-increasing.
    * row_proj: every real M has a symmetric idempotent Q with tr Q = rank M
      and M Q = M (Q = U diag(1[μ ≠ 0]) Uᵀ from MᵀM = U diag(μ) Uᵀ; the
      complementary projector K has (M K)ᵀ (M K) = 0, so M K = 0).
    * eck_rank: for every r and every M of rank at most r,
      ‖M − P‖² ≥ ‖P‖² − (λ_1 + … + λ_r) (Eck2.eck_gen with that Q).
    * eck_prod: the same for every product X Yᵀ with r columns, whatever the
      rank of X or Y.
    * eck_young: for r ≤ N the truncated decomposition P V_r V_rᵀ has rank at
      most r and error λ_{r+1} + … + λ_N, and no M of rank at most r does
      better: the best rank-r approximation exists for every P.
-/
import Eck2

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Matrix

namespace Crimlab.Eck3

variable {N : ℕ}

/-- A real matrix with Aᵀ = A is Hermitian. -/
lemma herm_of_symm {A : Matrix (Fin N) (Fin N) ℝ} (hA : Aᵀ = A) : A.IsHermitian := by
  rw [IsHermitian, conjTranspose_eq_transpose_of_trivial, hA]

/-- The spectral theorem over ℝ: a Hermitian (symmetric) real A is U diag(μ) Uᵀ with
U the matrix of an orthonormal eigenbasis (U Uᵀ = 1) and μ its eigenvalues. -/
lemma spec (A : Matrix (Fin N) (Fin N) ℝ) (hA : A.IsHermitian) :
    (hA.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ) * (hA.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ)ᵀ = 1 ∧
      A = (hA.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ) * diagonal hA.eigenvalues *
        (hA.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ)ᵀ := by
  have hs : star (hA.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ) =
      (hA.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ)ᵀ := by
    rw [star_eq_conjTranspose, conjTranspose_eq_transpose_of_trivial]
  refine ⟨?_, ?_⟩
  · rw [← hs]; exact mem_unitaryGroup_iff.1 hA.eigenvectorUnitary.2
  · conv_lhs => rw [hA.spectral_theorem, Unitary.conjStarAlgAut_apply]
    rw [hs]
    congr 2

/-- U diag(f) Uᵀ has (a, b) entry ∑_k U_ak f_k U_bk. -/
lemma conj_apply (U : Matrix (Fin N) (Fin N) ℝ) (f : Fin N → ℝ) (a b : Fin N) :
    (U * diagonal f * Uᵀ) a b = ∑ k, U a k * f k * U b k := by
  rw [mul_apply]
  simp only [mul_diagonal, transpose_apply]

/-- Every real symmetric matrix has an eigen-decomposition A = V diag(λ) Vᵀ with V
orthogonal and the eigenvalues in non-increasing order (the columns of Mathlib's
eigenbasis permuted by a sorting permutation). -/
theorem eig_sorted (A : Matrix (Fin N) (Fin N) ℝ) (hA : Aᵀ = A) :
    ∃ (V : Matrix (Fin N) (Fin N) ℝ) (lam : Fin N → ℝ),
      V * Vᵀ = 1 ∧ A = V * diagonal lam * Vᵀ ∧ Antitone lam := by
  obtain ⟨hU, hG⟩ := spec A (herm_of_symm hA)
  set U : Matrix (Fin N) (Fin N) ℝ := ((herm_of_symm hA).eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ)
  set μ := (herm_of_symm hA).eigenvalues
  set σ := Tuple.sort (fun i => -μ i)
  have hmono := Tuple.monotone_sort (fun i => -μ i)
  refine ⟨U.submatrix id σ, μ ∘ σ, ?_, ?_, ?_⟩
  · ext a b
    have e := congrFun (congrFun hU a) b
    simp only [mul_apply, transpose_apply, submatrix_apply, id] at e ⊢
    rw [← e]
    exact Equiv.sum_comp σ (fun k => U a k * U b k)
  · ext a b
    have e := congrFun (congrFun hG a) b
    rw [e, conj_apply, conj_apply]
    simp only [submatrix_apply, id, Function.comp_apply]
    exact (Equiv.sum_comp σ (fun k => U a k * μ k * U b k)).symm
  · intro i j hij
    have := hmono hij
    simp only [Function.comp_apply] at this ⊢
    linarith

/-- The orthogonal projector onto the row space of any real matrix M: a symmetric
idempotent Q with tr Q = rank M and M Q = M. Built from MᵀM = U diag(μ) Uᵀ as
Q = U diag(1[μ ≠ 0]) Uᵀ; the complement K = U diag(1[μ = 0]) Uᵀ has
(M K)ᵀ (M K) = K MᵀM K = 0, hence M K = 0. -/
theorem row_proj {n : ℕ} (M : Matrix (Fin n) (Fin N) ℝ) :
    ∃ Q : Matrix (Fin N) (Fin N) ℝ, Qᵀ = Q ∧ Q * Q = Q ∧ trace Q = M.rank ∧ M * Q = M := by
  have hsym : (Mᵀ * M)ᵀ = Mᵀ * M := by rw [transpose_mul, transpose_transpose]
  have hH := herm_of_symm hsym
  obtain ⟨hU, hG⟩ := spec _ hH
  set U : Matrix (Fin N) (Fin N) ℝ := (hH.eigenvectorUnitary : Matrix (Fin N) (Fin N) ℝ)
  set μ := hH.eigenvalues
  have hUt : Uᵀ * U = 1 := mul_eq_one_comm.mp hU
  set d : Fin N → ℝ := fun i => if μ i = 0 then 0 else 1 with hd
  set e : Fin N → ℝ := fun i => if μ i = 0 then 1 else 0 with he
  have proj : ∀ f : Fin N → ℝ, (U * diagonal f * Uᵀ) * (U * diagonal f * Uᵀ) =
      U * diagonal (f * f) * Uᵀ := by
    intro f
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Uᵀ U, hUt, Matrix.one_mul, ← Matrix.mul_assoc (diagonal f),
      diagonal_mul_diagonal]
    rfl
  refine ⟨U * diagonal d * Uᵀ, ?_, ?_, ?_, ?_⟩
  · rw [transpose_mul, transpose_mul, diagonal_transpose, transpose_transpose, Matrix.mul_assoc]
  · rw [proj, show d * d = d from funext fun i => by by_cases h : μ i = 0 <;> simp [hd, h]]
  · rw [trace_mul_comm, ← Matrix.mul_assoc, hUt, Matrix.one_mul, trace_diagonal,
      ← rank_transpose_mul_self M, hH.rank_eq_card_non_zero_eigs, Fintype.card_subtype]
    rw [show (fun i => d i) = fun i => if μ i ≠ 0 then (1 : ℝ) else 0 from by
      ext i; by_cases h : μ i = 0 <;> simp [hd, h]]
    rw [sum_boole]
  · have hK : M * (U * diagonal e * Uᵀ) = 0 := by
      rw [← conjTranspose_mul_self_eq_zero, conjTranspose_eq_transpose_of_trivial,
        transpose_mul]
      have hKt : (U * diagonal e * Uᵀ)ᵀ = U * diagonal e * Uᵀ := by
        rw [transpose_mul, transpose_mul, diagonal_transpose, transpose_transpose, Matrix.mul_assoc]
      rw [hKt, show U * diagonal e * Uᵀ * Mᵀ * (M * (U * diagonal e * Uᵀ)) =
          U * diagonal e * Uᵀ * (Mᵀ * M) * (U * diagonal e * Uᵀ) by simp only [Matrix.mul_assoc],
        hG]
      simp only [Matrix.mul_assoc]
      rw [← Matrix.mul_assoc Uᵀ U, hUt, Matrix.one_mul, ← Matrix.mul_assoc Uᵀ U, hUt,
        Matrix.one_mul, ← Matrix.mul_assoc (diagonal μ), diagonal_mul_diagonal,
        ← Matrix.mul_assoc (diagonal e), diagonal_mul_diagonal]
      have hz : (fun i => e i * (μ i * e i)) = 0 := by
        ext i; by_cases h : μ i = 0 <;> simp [he, h]
      rw [hz]; simp
    have hsum : U * diagonal d * Uᵀ + U * diagonal e * Uᵀ = 1 := by
      rw [← Matrix.add_mul, ← Matrix.mul_add, diagonal_add]
      have : (fun i => d i + e i) = fun _ => (1 : ℝ) := by
        ext i; by_cases h : μ i = 0 <;> simp [hd, he, h]
      rw [this, diagonal_one, Matrix.mul_one, hU]
    calc M * (U * diagonal d * Uᵀ) = M * (U * diagonal d * Uᵀ) + M * (U * diagonal e * Uᵀ) := by
          rw [hK, add_zero]
      _ = M := by rw [← Matrix.mul_add, hsum, Matrix.mul_one]

/-- corran(), Eckart-Young lower bound for every matrix of rank at most r: with
PᵀP = V diag(λ) Vᵀ (V orthogonal, λ non-increasing), every real M with rank M ≤ r
has ‖M − P‖² ≥ ‖P‖² − (λ_1 + … + λ_r), for every r (no rank condition on P or M
beyond rank M ≤ r). -/
theorem eck_rank {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV' : V * Vᵀ = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ)
    (hanti : Antitone lam) (M : Matrix (Fin n) (Fin N) ℝ) (hM : M.rank ≤ r) :
    trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) ≤
      trace ((M - P)ᵀ * (M - P)) := by
  obtain ⟨Q, hs, hi, ht, hMQ⟩ := row_proj M
  exact Eck2.eck_gen P V hV' lam hG (fun _ _ h => hanti h) Q hs hi
    (by rw [ht]; exact_mod_cast hM) M hMQ

/-- corran(): every product X Yᵀ with X n×k, Y N×k and k ≤ r, whatever the ranks of X
and Y, satisfies ‖X Yᵀ − P‖² ≥ ‖P‖² − (λ_1 + … + λ_r). -/
theorem eck_prod {n k r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV' : V * Vᵀ = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ)
    (hanti : Antitone lam) (hk : k ≤ r) (X : Matrix (Fin n) (Fin k) ℝ)
    (Y : Matrix (Fin N) (Fin k) ℝ) :
    trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) ≤
      trace ((X * Yᵀ - P)ᵀ * (X * Yᵀ - P)) :=
  eck_rank P V hV' lam hG hanti (X * Yᵀ)
    (((rank_mul_le_left X Yᵀ).trans (rank_le_width X)).trans hk)

/-- tr(PᵀP) = λ_1 + … + λ_N when PᵀP = V diag(λ) Vᵀ with V orthogonal. -/
lemma tr_eig {n : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV : Vᵀ * V = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ) :
    trace (Pᵀ * P) = ∑ j, lam j := by
  rw [hG, trace_mul_comm, ← Matrix.mul_assoc, hV, Matrix.one_mul, trace_diagonal]

/-- The eigenvalues of PᵀP are ≥ 0 (they are the squared singular values of P). -/
lemma eig_nonneg {n : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (V : Matrix (Fin N) (Fin N) ℝ)
    (hV : Vᵀ * V = 1) (lam : Fin N → ℝ) (hG : Pᵀ * P = V * diagonal lam * Vᵀ) (j : Fin N) :
    0 ≤ lam j := by
  have hD : (P * V)ᵀ * (P * V) = diagonal lam := by
    rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Pᵀ, hG]
    simp only [Matrix.mul_assoc]
    rw [hV, Matrix.mul_one, ← Matrix.mul_assoc Vᵀ V, hV, Matrix.one_mul]
  have e : lam j = ((P * V)ᵀ * (P * V)) j j := by rw [hD, diagonal_apply_eq]
  rw [e, mul_apply]
  exact sum_nonneg fun i _ => by rw [transpose_apply]; exact mul_self_nonneg _

/-- corran(), the Eckart-Young theorem for every real n×N matrix P and every r ≤ N:
there are V orthogonal and λ_1 ≥ … ≥ λ_N ≥ 0 with PᵀP = V diag(λ) Vᵀ, the truncation
M₀ = P V_r V_rᵀ (V_r the first r columns of V, the code's answer) has rank at most r
and error ‖M₀ − P‖² = λ_{r+1} + … + λ_N, and every M of rank at most r has
‖M − P‖² ≥ ‖M₀ − P‖². No rank condition on P. -/
theorem eck_young {n r : ℕ} (P : Matrix (Fin n) (Fin N) ℝ) (hr : r ≤ N) :
    ∃ (V : Matrix (Fin N) (Fin N) ℝ) (lam : Fin N → ℝ),
      V * Vᵀ = 1 ∧ Pᵀ * P = V * diagonal lam * Vᵀ ∧ Antitone lam ∧ (∀ j, 0 ≤ lam j) ∧
      (P * (V * Eck.sel N r) * (V * Eck.sel N r)ᵀ).rank ≤ r ∧
      trace ((P * (V * Eck.sel N r) * (V * Eck.sel N r)ᵀ - P)ᵀ *
          (P * (V * Eck.sel N r) * (V * Eck.sel N r)ᵀ - P)) =
        ∑ j, lam j * (if r ≤ (j : ℕ) then 1 else 0) ∧
      ∀ M : Matrix (Fin n) (Fin N) ℝ, M.rank ≤ r →
        trace ((P * (V * Eck.sel N r) * (V * Eck.sel N r)ᵀ - P)ᵀ *
            (P * (V * Eck.sel N r) * (V * Eck.sel N r)ᵀ - P)) ≤
          trace ((M - P)ᵀ * (M - P)) := by
  have hsym : (Pᵀ * P)ᵀ = Pᵀ * P := by rw [transpose_mul, transpose_transpose]
  obtain ⟨V, lam, hV', hG, hanti⟩ := eig_sorted _ hsym
  have hV : Vᵀ * V = 1 := mul_eq_one_comm.mp hV'
  have hatt := Eck.eck_attain P V hV lam hG hr
  have hsplit : trace (Pᵀ * P) - ∑ j, lam j * (if (j : ℕ) < r then 1 else 0) =
      ∑ j, lam j * (if r ≤ (j : ℕ) then 1 else 0) := by
    rw [tr_eig P V hV lam hG, sub_eq_iff_eq_add, ← sum_add_distrib]
    refine sum_congr rfl fun j _ => ?_
    by_cases h : (j : ℕ) < r
    · simp [h, Nat.not_le.2 h]
    · simp [h, Nat.not_lt.1 h]
  refine ⟨V, lam, hV', hG, hanti, eig_nonneg P V hV lam hG, ?_, ?_, ?_⟩
  · exact (rank_mul_le_left _ _).trans (rank_le_width _)
  · rw [hatt, hsplit]
  · intro M hM
    rw [hatt]
    exact eck_rank P V hV' lam hG hanti M hM

end Crimlab.Eck3
