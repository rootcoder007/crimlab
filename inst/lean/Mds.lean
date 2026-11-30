/-
  crimlab: inst/lean/Mds.lean

  Scaling functions of the book packages: asymds(), gproc(), mdsbt(),
  corran(), webip(), smunf(), smacf(), as coded.

    * asymds(): with M = (P + Pᵀ)/2 and N = (P − Pᵀ)/2, ∑ p² = ∑ m² + ∑ n²
      (asym_split).
    * gproc(): ∑_k ∑_l ‖F_k − F_l‖² = 2K ∑_k ‖F_k − Z‖², Z the mean
      configuration, i.e. eq. 21.6 over unordered pairs (gp_pairs).
    * mdsbt() Procrustes: T = C Aᵀ with A, C orthogonal is orthogonal
      (proc_orth).
    * corran(): the entries of S = D_r^−½ (P − r cᵀ) D_c^−½ have squares
      summing to Pearson's χ²/n (ca_frob); the reported chisq n ∑ φ² then
      equals χ² by ∑ φ² = ‖S‖²_F (general SVD fact, not formalised).
    * webip(): at a stationary point ∑ r r δ d = ∑ r r d², hence
      ∑ r r δ² = ∑ r r d² + ∑ r r (δ − d)² (web_pyth).
    * smunf(pen =): ∑ (b g − d)² / ∑ (b g)² ≥ 1 − (g'd)²/(g'g d'd), with
      equality at the code's b = d'd / g'd (smu_min).
    * stress: zero exactly when every weighted distance is reproduced
      (stress_zero; Scale.stress_nonneg for the sign).

  Not proved here: the Hölder and supporting-hyperplane majorisations of
  smacf(p =), the cone minimum of udscl(), Gower's rank-2 skew
  approximation, Cailliez's additive constant, Procrustes optimality, the
  scale step of gproc(), Eckart-Young for vecunf().
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Mds

open Matrix

/-- asymds(): ∑_ij p_ij² = ∑ m_ij² + ∑ n_ij² for the symmetric and skew parts
(the cross term ∑ m n vanishes); not the decomposition's fit. -/
theorem asym_split {n : ℕ} (P : Fin n → Fin n → ℝ) :
    ∑ i, ∑ j, P i j ^ 2 =
      ∑ i, ∑ j, ((P i j + P j i) / 2) ^ 2 + ∑ i, ∑ j, ((P i j - P j i) / 2) ^ 2 := by
  have hc : ∑ i, ∑ j, P i j * P j i = ∑ i, ∑ j, P j i * P i j := by
    rw [sum_comm]
  have hs : ∑ i, ∑ j, P j i ^ 2 = ∑ i, ∑ j, P i j ^ 2 := sum_comm
  have e : ∀ i j, ((P i j + P j i) / 2) ^ 2 + ((P i j - P j i) / 2) ^ 2 =
      (P i j ^ 2 + P j i ^ 2) / 2 := fun i j => by ring
  rw [← sum_add_distrib]
  simp_rw [← sum_add_distrib, e, ← sum_div, sum_add_distrib, hs]
  ring

/-- gproc(): ∑_k ∑_l ∑_s (F_ks − F_ls)² = 2K ∑_k ∑_s (F_ks − Z_s)², Z the mean
of the K configurations (entries s); not the rotation steps. -/
theorem gp_pairs {K d : ℕ} (F : Fin K → Fin d → ℝ) :
    ∑ k, ∑ l, ∑ s, (F k s - F l s) ^ 2 =
      2 * K * ∑ k, ∑ s, (F k s - (∑ k', F k' s) / K) ^ 2 := by
  rcases Nat.eq_zero_or_pos K with h | hK
  · subst h; simp
  have hK' : (K : ℝ) ≠ 0 := by positivity
  have L : ∑ k, ∑ l, ∑ s, (F k s - F l s) ^ 2 = ∑ s, ∑ k, ∑ l, (F k s - F l s) ^ 2 :=
    (sum_congr rfl fun k _ => sum_comm).trans sum_comm
  rw [L, sum_comm (f := fun k s => (F k s - (∑ k', F k' s) / K) ^ 2), mul_sum]
  apply sum_congr rfl; intro s _
  set a := fun k => F k s
  have h1 : ∑ k, ∑ l, (a k - a l) ^ 2 = 2 * K * ∑ k, a k ^ 2 - 2 * (∑ k, a k) ^ 2 := by
    simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, card_univ, Fintype.card_fin,
      nsmul_eq_mul, ← mul_sum, ← sum_mul]
    ring
  have h2 : ∑ k, (a k - (∑ k', a k') / K) ^ 2 = ∑ k, a k ^ 2 - (∑ k, a k) ^ 2 / K := by
    simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, card_univ, Fintype.card_fin,
      nsmul_eq_mul, ← mul_sum, ← sum_mul]
    field_simp; ring
  simp only [a] at h1 h2
  rw [h1, h2]; field_simp

/-- mdsbt() Procrustes: with A, C orthogonal (from X̃'Ỹ = A Φ C'), T = C A' is
orthogonal; not that it minimises the criterion. -/
theorem proc_orth {m : ℕ} (A C : Matrix (Fin m) (Fin m) ℝ) (hA : Aᵀ * A = 1) (hC : Cᵀ * C = 1) :
    (C * Aᵀ)ᵀ * (C * Aᵀ) = 1 := by
  rw [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc, ← Matrix.mul_assoc Cᵀ,
    hC, Matrix.one_mul]
  exact mul_eq_one_comm.mp hA

/-- corran(): for a table N with total n > 0 and positive margins r_i, c_j
(shares), the squared standardised residuals ((N/n − r c)/√(r c))² sum to
Pearson's χ²/n, χ² = ∑ (N − n r c)²/(n r c); not the SVD step. -/
theorem ca_frob {I J : ℕ} (N : Fin I → Fin J → ℝ) (r : Fin I → ℝ) (c : Fin J → ℝ) (n : ℝ)
    (hn : 0 < n) (hr : ∀ i, 0 < r i) (hc : ∀ j, 0 < c j) :
    ∑ i, ∑ j, ((N i j / n - r i * c j) / Real.sqrt (r i * c j)) ^ 2 =
      (∑ i, ∑ j, (N i j - n * r i * c j) ^ 2 / (n * r i * c j)) / n := by
  rw [sum_div]; apply sum_congr rfl; intro i _
  rw [sum_div]; apply sum_congr rfl; intro j _
  have hrc : 0 < r i * c j := mul_pos (hr i) (hc j)
  rw [div_pow, Real.sq_sqrt hrc.le]
  have := hr i; have := hc j
  field_simp

/-- webip(): if ∑ w δ d = ∑ w d² (the stationarity condition, w = r_i r_j),
then ∑ w δ² = ∑ w d² + ∑ w (δ − d)²; not the stationarity itself. -/
theorem web_pyth {m : ℕ} (w δ d : Fin m → ℝ) (h : ∑ p, w p * δ p * d p = ∑ p, w p * d p ^ 2) :
    ∑ p, w p * δ p ^ 2 = ∑ p, w p * d p ^ 2 + ∑ p, w p * (δ p - d p) ^ 2 := by
  have e : ∑ p, w p * (δ p - d p) ^ 2 =
      ∑ p, w p * δ p ^ 2 - 2 * ∑ p, w p * δ p * d p + ∑ p, w p * d p ^ 2 := by
    rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]; apply sum_congr rfl; intro p _; ring
  rw [e, h]; ring

/-- smunf(pen =): for b ≠ 0, g'g > 0, d'd > 0, the normalised stress
∑ (b g − d)²/∑ (b g)² is at least 1 − (g'd)²/(g'g d'd), the code's sn, with
equality at b = d'd/g'd (g'd ≠ 0); not the penalty factor. -/
theorem smu_min {m : ℕ} (g d : Fin m → ℝ) (b : ℝ) (hb : b ≠ 0) (hg : 0 < ∑ s, g s ^ 2)
    (hd : 0 < ∑ s, d s ^ 2) :
    1 - (∑ s, g s * d s) ^ 2 / ((∑ s, g s ^ 2) * ∑ s, d s ^ 2) ≤
        (∑ s, (b * g s - d s) ^ 2) / ∑ s, (b * g s) ^ 2 ∧
      ((∑ s, g s * d s) ≠ 0 → b = (∑ s, d s ^ 2) / ∑ s, g s * d s →
        (∑ s, (b * g s - d s) ^ 2) / ∑ s, (b * g s) ^ 2 =
          1 - (∑ s, g s * d s) ^ 2 / ((∑ s, g s ^ 2) * ∑ s, d s ^ 2)) := by
  set gg := ∑ s, g s ^ 2; set dd := ∑ s, d s ^ 2; set gd := ∑ s, g s * d s
  have e1 : ∑ s, (b * g s - d s) ^ 2 = b ^ 2 * gg - 2 * b * gd + dd := by
    simp only [gg, dd, gd, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl; intro s _; ring
  have e2 : ∑ s, (b * g s) ^ 2 = b ^ 2 * gg := by
    simp only [gg, mul_sum]; apply sum_congr rfl; intro s _; ring
  have hb2 : 0 < b ^ 2 := by positivity
  have key : (b ^ 2 * gg - 2 * b * gd + dd) / (b ^ 2 * gg) - (1 - gd ^ 2 / (gg * dd)) =
      (dd - b * gd) ^ 2 / (b ^ 2 * gg * dd) := by
    field_simp; ring
  rw [e1, e2]
  refine ⟨?_, fun hgd hbe => ?_⟩
  · have : 0 ≤ (dd - b * gd) ^ 2 / (b ^ 2 * gg * dd) := by positivity
    linarith
  · have h0 : dd - b * gd = 0 := by rw [hbe, div_mul_cancel₀ _ hgd]; ring
    rw [h0] at key; simp at key; linarith

/-- Stress ∑ w (d̂ − δ)² with positive weights is 0 exactly when every
d̂_p = δ_p (Scale.stress_nonneg gives the sign); not the algorithms' descent. -/
theorem stress_zero {m : ℕ} (w dh δ : Fin m → ℝ) (hw : ∀ p, 0 < w p) :
    ∑ p, w p * (dh p - δ p) ^ 2 = 0 ↔ ∀ p, dh p = δ p := by
  rw [sum_eq_zero_iff_of_nonneg fun p _ => mul_nonneg (hw p).le (sq_nonneg _)]
  simp only [mem_univ, true_implies, mul_eq_zero, (hw _).ne', false_or, pow_eq_zero_iff two_ne_zero,
    sub_eq_zero]

end Crimlab.Mds
