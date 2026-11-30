/-
  crimlab: inst/lean/Lft2.lean

  Round 4, more facts left from round 3: bdq(), pldalr(), ivtrn(), as coded.

    * bdq(), infinite source and no limit: the tail beyond N0 has mass
      p_N0 · g, g = ρ/(1 − ρ) (bd_g), and mean contribution
      p_N0 (N0 g + g2), g2 = ρ/(1 − ρ)² (bd_mean), the closed sums the code adds
      before normalising.
    * pldalr(): the joint covariance J of (v_q, v_k) is unchanged by the block
      swap P, so the quadratic form of J⁻¹ is too and the LR is symmetric in
      (v_q, v_k) (pl_swap).
    * ivtrn(): T ↦ T Q with φ ↦ Q⁻¹ φ leaves T φ and its covariance T Σ T'
      unchanged (iv_reparam).
    * erlcost(): for a convex cost sequence the first grid point where the
      cost stops falling is a global minimum (disc_min).
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Lft2

open Matrix

/-- bdq(): ∑_{k ≥ 0} ρ^k = 1 + ρ/(1 − ρ): the tail k ≥ 1 beyond N0 has mass
ρ/(1 − ρ) times p_N0 (0 ≤ ρ < 1). -/
theorem bd_g (ρ : ℝ) (h0 : 0 ≤ ρ) (h1 : ρ < 1) : ∑' k : ℕ, ρ ^ k = 1 + ρ / (1 - ρ) := by
  rw [tsum_geometric_of_lt_one h0 h1]
  have : 1 - ρ ≠ 0 := by linarith
  field_simp; ring

/-- bdq(): ∑_{k ≥ 0} (N0 + k) ρ^k = N0 + (N0 ρ/(1 − ρ) + ρ/(1 − ρ)²): the tail
states N0 + k, k ≥ 1, add p_N0 (N0 g + g2) to the mean, as coded. -/
theorem bd_mean (ρ N0 : ℝ) (h0 : 0 ≤ ρ) (h1 : ρ < 1) :
    ∑' k : ℕ, (N0 + k) * ρ ^ k = N0 + (N0 * (ρ / (1 - ρ)) + ρ / (1 - ρ) ^ 2) := by
  have hn : ‖ρ‖ < 1 := by rw [Real.norm_eq_abs, abs_of_nonneg h0]; exact h1
  have s1 := summable_geometric_of_lt_one h0 h1
  have s2 : Summable fun k : ℕ => (k : ℝ) * ρ ^ k := summable_pow_mul_geometric_of_norm_lt_one 1 hn |>.congr fun k => by simp
  simp only [add_mul]
  rw [s1.mul_left N0 |>.tsum_add s2, s1.tsum_mul_left, tsum_geometric_of_lt_one h0 h1,
    tsum_coe_mul_geometric_of_norm_lt_one hn]
  have : 1 - ρ ≠ 0 := by linarith
  field_simp; ring

/-- pldalr(): if the block swap P (P' = P, P P = 1) leaves the joint covariance
J invariant (P J P = J, J = [[T, S_b], [S_b, T]]) and J is invertible, then
(P y)' J⁻¹ (P y) = y' J⁻¹ y; with the two marginal terms symmetric, the
log LR is symmetric in (v_q, v_k); not its Gaussian-integral form. -/
theorem pl_swap {k : ℕ} (J P : Matrix (Fin k) (Fin k) ℝ) (hP : P * P = 1) (hPt : P.transpose = P)
    (hJ : P * J * P = J) (y : Fin k → ℝ) :
    (P.mulVec y) ⬝ᵥ (J⁻¹.mulVec (P.mulVec y)) = y ⬝ᵥ (J⁻¹.mulVec y) := by
  have hPi : P⁻¹ = P := Matrix.inv_eq_left_inv hP
  have hJi : P * J⁻¹ * P = J⁻¹ := by
    conv_rhs => rw [← hJ]
    rw [Matrix.mul_inv_rev, Matrix.mul_inv_rev, hPi, Matrix.mul_assoc]
  rw [dotProduct_comm, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hPt, dotProduct_comm]
  congr 1
  rw [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, hJi]

/-- ivtrn(): with Q invertible, (T Q)(Q⁻¹ φ) = T φ and
(T Q)(Q⁻¹ Σ Q⁻¹')(T Q)' = T Σ T': the minimum-divergence step T ↦ T Q with
φ ↦ Q⁻¹ φ leaves the supervector and its covariance unchanged. -/
theorem iv_reparam {d r : ℕ} (T : Matrix (Fin d) (Fin r) ℝ) (Q S : Matrix (Fin r) (Fin r) ℝ)
    (hQ : IsUnit Q.det) (φ : Fin r → ℝ) :
    (T * Q).mulVec (Q⁻¹.mulVec φ) = T.mulVec φ ∧
      (T * Q) * (Q⁻¹ * S * Q⁻¹ᵀ) * (T * Q)ᵀ = T * S * Tᵀ := by
  constructor
  · rw [Matrix.mulVec_mulVec, Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hQ, Matrix.mul_one]
  · rw [Matrix.transpose_mul]
    have h1 : Q * Q⁻¹ = 1 := Matrix.mul_nonsing_inv _ hQ
    have h2 : Q⁻¹ᵀ * Qᵀ = 1 := by rw [← Matrix.transpose_mul, h1, Matrix.transpose_one]
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Q Q⁻¹, h1, Matrix.one_mul, ← Matrix.mul_assoc Q⁻¹ᵀ Qᵀ, h2, Matrix.one_mul]

/-- erlcost(): for a cost sequence with non-decreasing increments (convex in
c), the first c where the cost stops falling, f(k) ≤ f(k + 1) with
f(i + 1) < f(i) before it, is a global minimum on the whole grid; the
convexity of the M/M/c mean queue in c itself (Dyer and Proll 1977) is
assumed, not proved. -/
theorem disc_min (f : ℕ → ℝ) (hc : ∀ n, f (n + 1) - f n ≤ f (n + 2) - f (n + 1)) (k : ℕ)
    (hk : f k ≤ f (k + 1)) (hb : ∀ i < k, f (i + 1) < f i) (j : ℕ) : f k ≤ f j := by
  have hinc : ∀ m, 0 ≤ f (k + m + 1) - f (k + m) := by
    intro m
    induction m with
    | zero => simpa using hk
    | succ m ih => have := hc (k + m); rw [show k + (m + 1) = k + m + 1 by ring]; linarith
  rcases le_or_gt k j with h | h
  · obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le h
    induction m with
    | zero => simp
    | succ m ih => have := hinc m; rw [show k + (m + 1) = k + m + 1 by ring]; linarith [ih (by omega)]
  · have hd : ∀ d, d ≤ k → f k ≤ f (k - d) := by
      intro d
      induction d with
      | zero => intro _; simp
      | succ d ih =>
        intro hdk
        have h1 := hb (k - (d + 1)) (by omega)
        rw [show k - (d + 1) + 1 = k - d by omega] at h1
        linarith [ih (by omega)]
    have := hd (k - j) (by omega)
    rwa [show k - (k - j) = j by omega] at this

end Crimlab.Lft2
