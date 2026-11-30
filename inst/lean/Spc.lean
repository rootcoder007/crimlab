/-
  crimlab: inst/lean/Spc.lean

  Spatial functions of the book packages: spcorr(), grvty(), clgt(),
  mgwreg(), as coded.

    * spcorr(cum = TRUE): when the last band holds every pair with binary
      weights, Moran's I = (n / S0) ∑_{i≠j} z_i z_j / ∑ z_i², S0 = n(n − 1),
      is exactly −1/(n − 1), the reported expectation (moran_full).
    * grvty(cons = "origin"): T_ij = O_i A_i D_j^τ I_ij, A_i = 1/∑_j D_j^τ I_ij,
      has row sums O_i (grv_orig).
    * grvty(cons = "both"): at a fixed point of the Furness map the row sums
      are O_i and the column sums D*_j (grv_both).
    * clgt(): at b = 0 the log likelihood is −∑_n log |C_n| (clgt_ll0).
    * mgwreg(): tr(∑_j R_j) = ∑_j tr R_j (mgw_trace); with one covariate
      equal to 1 the local fit is the weighted mean (Base.mean_minimises).

  Not proved here: convergence and uniqueness of the Furness iteration,
  concavity of the conditional-logit likelihood, kdsurf2() integrals,
  lnnidx() and grfsim().
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Spc

/-- spcorr(stat = "moran", cum = TRUE, last limit ≥ the largest distance):
with every ordered pair i ≠ j weighted 1 (S0 = n(n − 1)) and z centred,
Moran's I = (n/S0) ∑_{i≠j} z_i z_j / ∑ z_i² = −1/(n − 1) = E(I); not the
randomisation z value. -/
theorem moran_full {n : ℕ} (hn : 2 ≤ n) (z : Fin n → ℝ) (hz : ∑ i, z i = 0)
    (h2 : ∑ i, z i ^ 2 ≠ 0) :
    (n : ℝ) / (n * (n - 1)) * (∑ i, ∑ j, if i = j then 0 else z i * z j) / ∑ i, z i ^ 2 =
      -1 / (n - 1) := by
  have hoff : (∑ i, ∑ j, if i = j then 0 else z i * z j) = -∑ i, z i ^ 2 := by
    have : ∀ i, (∑ j, if i = j then 0 else z i * z j) = z i * (∑ j, z j) - z i ^ 2 := by
      intro i
      rw [mul_sum, ← sum_erase_add _ _ (mem_univ i), ← sum_erase_add _ _ (mem_univ i)]
      simp only [ite_true, sq]
      rw [sum_congr rfl fun j hj => (ite_eq_right_iff.mpr fun h => absurd h (Ne.symm (ne_of_mem_erase hj)) : (if i = j then (0:ℝ) else z i * z j) = z i * z j)]; ring
    simp only [this, hz, mul_zero, zero_sub, sum_neg_distrib]
  have hn1 : (n : ℝ) - 1 ≠ 0 := by
    have : (2 : ℝ) ≤ n := by exact_mod_cast hn
    linarith
  have hn0 : (n : ℝ) ≠ 0 := by positivity
  rw [hoff]; field_simp

/-- grvty(cons = "origin"): with s_i = ∑_j g_ij ≠ 0 (g = D^τ I), the flows
O_i (1/s_i) g_ij sum over j to O_i; not the calibration of τ. -/
theorem grv_orig {J : ℕ} (O : ℝ) (g : Fin J → ℝ) (hs : ∑ j, g j ≠ 0) :
    ∑ j, O * (1 / ∑ j', g j') * g j = O := by
  rw [← mul_sum, mul_assoc, one_div, inv_mul_cancel₀ hs, mul_one]

/-- grvty(cons = "both"): if A_i = 1/∑_j B_j D_j I_ij and B_j = 1/∑_i A_i O_i I_ij
(a Furness fixed point, positive sums), T_ij = A_i O_i B_j D_j I_ij has row
sums O_i and column sums D_j; not convergence or uniqueness. -/
theorem grv_both {I J : ℕ} (O A : Fin I → ℝ) (D B : Fin J → ℝ) (K : Fin I → Fin J → ℝ)
    (hA : ∀ i, A i * ∑ j, B j * D j * K i j = 1) (hB : ∀ j, B j * ∑ i, A i * O i * K i j = 1) :
    (∀ i, ∑ j, A i * O i * B j * D j * K i j = O i) ∧
      ∀ j, ∑ i, A i * O i * B j * D j * K i j = D j := by
  constructor
  · intro i
    calc ∑ j, A i * O i * B j * D j * K i j = O i * (A i * ∑ j, B j * D j * K i j) := by
          rw [mul_sum, mul_sum]; apply sum_congr rfl; intro j _; ring
      _ = O i := by rw [hA, mul_one]
  · intro j
    calc ∑ i, A i * O i * B j * D j * K i j = D j * (B j * ∑ i, A i * O i * K i j) := by
          rw [mul_sum, mul_sum]; apply sum_congr rfl; intro i _; ring
      _ = D j := by rw [hB, mul_one]

/-- clgt(): at b = 0 each choice has probability 1/|C_n|, so the log
likelihood ∑_n (0 − log ∑_{c ∈ C_n} e⁰) is −∑_n log |C_n|; not concavity. -/
theorem clgt_ll0 {N : ℕ} (C : Fin N → Finset ℕ) :
    ∑ n, ((0 : ℝ) - Real.log (∑ _c ∈ C n, Real.exp 0)) = -∑ n, Real.log (C n).card := by
  simp [Real.exp_zero, sum_const, nsmul_eq_mul, mul_one]

/-- mgwreg(): the trace of the hat matrix S = ∑_j R_j is the sum of the
per-covariate effective numbers of parameters tr R_j; not the back-fitting. -/
theorem mgw_trace {n p : ℕ} (R : Fin p → Matrix (Fin n) (Fin n) ℝ) :
    Matrix.trace (∑ j, R j) = ∑ j, Matrix.trace (R j) :=
  Matrix.trace_sum _ _

end Crimlab.Spc
