/-
  crimlab: inst/lean/Policy.lean

  Policies and heterogeneous effects from doubly robust scores (polval(),
  ratetc(), poltr(), catcal(), blproj(), itsreg(), olsdx()).

    * The value of a policy is linear in the policy: the difference of two
      policies' values is the mean of (pi - pi') (G1 - G0).
    * The TOC curve, the mean of the first i scores less the mean of all,
      does not change when a constant is added to every score, and is 0
      for constant scores.
    * A split never lowers the value of the best policy: max(a1, a0) +
      max(b1, b0) >= max(a1 + b1, a0 + b0), the best single action over
      both leaves; the depth-0 optimum is the larger of treat-all and
      treat-none.
    * Calibration: an outcome residual equal to tau (W - e) is fitted
      exactly by coefficients 1 and 1 on tbar (W - e) and (tau - tbar)
      (W - e).
    * Least squares on one regressor leaves residuals orthogonal to it;
      the meat of a heteroskedasticity-robust variance, sum e^2 x x', has
      quadratic forms that are not negative.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Policy

variable {n : ℕ}

/-- The difference of two policies' values is the mean of the difference
of their probabilities of treating times the score difference. -/
theorem value_diff (pi pi' g1 g0 : Fin n → ℝ) :
    (∑ i, (pi i * g1 i + (1 - pi i) * g0 i)) / n - (∑ i, (pi' i * g1 i + (1 - pi' i) * g0 i)) / n =
      (∑ i, (pi i - pi' i) * (g1 i - g0 i)) / n := by
  rw [← sub_div, ← Finset.sum_sub_distrib]
  congr 1
  exact Finset.sum_congr rfl fun i _ => by ring

/-- Treating everyone has the value of the mean treated score. -/
theorem value_all (g1 g0 : Fin n → ℝ) :
    (∑ i, ((1 : ℝ) * g1 i + (1 - 1) * g0 i)) / n = (∑ i, g1 i) / n := by
  simp

/-- The TOC at a set of rows does not change when a constant is added to
every score. -/
theorem toc_shift (g : Fin n → ℝ) (s : Finset (Fin n)) (c : ℝ) (hs : 0 < s.card) (hn : 0 < n) :
    (∑ i ∈ s, (g i + c)) / s.card - (∑ i, (g i + c)) / n =
      (∑ i ∈ s, g i) / s.card - (∑ i, g i) / n := by
  have h1 : (s.card : ℝ) ≠ 0 := by positivity
  have h2 : (n : ℝ) ≠ 0 := by positivity
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
  simp
  field_simp
  ring

/-- At the whole sample the TOC is 0. -/
theorem toc_end (g : Fin n → ℝ) :
    (∑ i ∈ (Finset.univ : Finset (Fin n)), g i) / n - (∑ i, g i) / n = 0 :=
  sub_self _

/-- A split never lowers the best attainable total: choosing the action
leaf by leaf is at least as good as one action for both. -/
theorem split_value_ge (a1 a0 b1 b0 : ℝ) :
    max (a1 + b1) (a0 + b0) ≤ max a1 a0 + max b1 b0 :=
  max_le (add_le_add (le_max_left _ _) (le_max_left _ _))
    (add_le_add (le_max_right _ _) (le_max_right _ _))

/-- The depth-0 optimum is at least the value of treating all and of
treating none. -/
theorem depth0 (t1 t0 : ℝ) : t1 ≤ max t1 t0 ∧ t0 ≤ max t1 t0 :=
  ⟨le_max_left _ _, le_max_right _ _⟩

/-- A residual tau (W - e) is fitted exactly with both calibration
coefficients equal to 1. -/
theorem calib_exact (tau tbar w e : ℝ) :
    tau * (w - e) = 1 * (tbar * (w - e)) + 1 * ((tau - tbar) * (w - e)) := by
  ring

/-- Least squares on one regressor: the residuals are orthogonal to it. -/
theorem ols_orth (x y : Fin n → ℝ) (h : ∑ i, x i ^ 2 ≠ 0) :
    ∑ i, x i * (y i - (∑ j, x j * y j) / (∑ j, x j ^ 2) * x i) = 0 := by
  have e : ∀ i, x i * (y i - (∑ j, x j * y j) / (∑ j, x j ^ 2) * x i) =
      x i * y i - (∑ j, x j * y j) / (∑ j, x j ^ 2) * x i ^ 2 := fun i => by ring
  simp_rw [e, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [div_mul_cancel₀ _ h, sub_self]

/-- The meat of a robust variance, sum e^2 x x', is positive semidefinite:
its quadratic forms are sums of squares. -/
theorem hc_meat_psd {p : ℕ} (x : Fin n → Fin p → ℝ) (e : Fin n → ℝ) (c : Fin p → ℝ) :
    0 ≤ ∑ j, ∑ k, c j * c k * ∑ i, e i ^ 2 * x i j * x i k := by
  have h : ∑ j, ∑ k, c j * c k * ∑ i, e i ^ 2 * x i j * x i k =
      ∑ i, (e i * ∑ j, c j * x i j) ^ 2 := by
    symm
    simp_rw [mul_pow, sq (∑ j, c j * x _ j), Finset.sum_mul_sum, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ => by ring
  rw [h]
  exact Finset.sum_nonneg fun _ _ => sq_nonneg _

end Crimlab.Policy
