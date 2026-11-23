/-
  crimlab: inst/lean/Digits.lean

  Benford's law as bdig(), bnft(), nigtst() and rsfac() use it.

    * The logarithms log(1 + 1 / d) over d = a, ..., b - 1 telescope to
      log(b / a). So the Benford probabilities log10(1 + 1 / d) of the
      prefixes of nd digits, d from 10^(nd-1) to 10^nd - 1, sum to 1: the
      expected counts m P(d) of bnft() add up to the m digits used.
    * The second-digit probabilities sum over k = 1..9 of log10(1 + 1 /
      (10 k + d)), d = 0..9, sum to 1 (the mean absolute deviation of
      nigtst()).
    * A number x with 10^k <= x < 10^(k+1) has a leading digit
      floor(x / 10^k) from 1 to 9.
    * The relative size factor, largest over next largest, is at least 1.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Digits

/-- The logarithms log(1 + 1 / d) over d = a, ..., b - 1 sum to
log b - log a. -/
theorem log_telescope (a b : ℕ) (ha : 0 < a) (hab : a ≤ b) :
    ∑ d ∈ Finset.Ico a b, Real.log (1 + 1 / (d : ℝ)) = Real.log b - Real.log a := by
  induction b, hab using Nat.le_induction with
  | base => simp
  | succ n hn ih =>
    have hn0 : (n : ℝ) ≠ 0 := by
      have : 0 < n := lt_of_lt_of_le ha hn
      positivity
    rw [Finset.sum_Ico_succ_top hn, ih]
    have e : 1 + 1 / (n : ℝ) = ((n + 1 : ℕ) : ℝ) / n := by
      push_cast
      field_simp
    rw [e, Real.log_div (by positivity) hn0]
    ring

/-- The Benford probabilities of the prefixes of k + 1 digits sum to 1. -/
theorem benford_sum (k : ℕ) :
    ∑ d ∈ Finset.Ico (10 ^ k : ℕ) (10 ^ (k + 1)), Real.logb 10 (1 + 1 / (d : ℝ)) = 1 := by
  have h10 : Real.log 10 ≠ 0 := by
    have : (0 : ℝ) < Real.log 10 := Real.log_pos (by norm_num)
    exact this.ne'
  simp_rw [Real.logb, ← Finset.sum_div]
  rw [log_telescope (10 ^ k) (10 ^ (k + 1)) (by positivity)
    (Nat.pow_le_pow_right (by norm_num) (Nat.le_succ k))]
  push_cast
  rw [pow_succ, Real.log_mul (by positivity) (by norm_num)]
  field_simp
  ring

/-- Each Benford probability is positive. -/
theorem benford_pos (d : ℕ) (hd : 0 < d) : 0 < Real.logb 10 (1 + 1 / (d : ℝ)) := by
  have : (0 : ℝ) < d := by exact_mod_cast hd
  apply Real.logb_pos (by norm_num)
  have : 0 < 1 / (d : ℝ) := by positivity
  linarith

/-- The second-digit probabilities sum to 1. -/
theorem second_digit_sum :
    ∑ d ∈ Finset.range 10, ∑ k ∈ Finset.Ico 1 10,
      Real.logb 10 (1 + 1 / ((10 * k + d : ℕ) : ℝ)) = 1 := by
  have h10 : Real.log 10 ≠ 0 := by
    have : (0 : ℝ) < Real.log 10 := Real.log_pos (by norm_num)
    exact this.ne'
  rw [Finset.sum_comm]
  have inner : ∀ k ∈ Finset.Ico 1 10, ∑ d ∈ Finset.range 10,
      Real.logb 10 (1 + 1 / ((10 * k + d : ℕ) : ℝ)) =
      (Real.log (k + 1 : ℕ) - Real.log k) / Real.log 10 := by
    intro k hk
    have hk1 : 1 ≤ k := (Finset.mem_Ico.mp hk).1
    have hk0 : (k : ℝ) ≠ 0 := by positivity
    have h := log_telescope (10 * k) (10 * k + 10) (by omega) (by omega)
    rw [Finset.sum_Ico_eq_sum_range] at h
    simp only [Nat.add_sub_cancel_left] at h
    simp_rw [Real.logb, ← Finset.sum_div]
    rw [h]
    congr 1
    have e1 : ((10 * k + 10 : ℕ) : ℝ) = 10 * ((k + 1 : ℕ) : ℝ) := by push_cast; ring
    have e2 : ((10 * k : ℕ) : ℝ) = 10 * (k : ℝ) := by push_cast; ring
    rw [e1, e2, Real.log_mul (by norm_num) (by positivity), Real.log_mul (by norm_num) hk0]
    ring
  rw [Finset.sum_congr rfl inner, ← Finset.sum_div]
  have t : ∑ k ∈ Finset.Ico 1 10, (Real.log (k + 1 : ℕ) - Real.log k) = Real.log 10 := by
    rw [Finset.sum_Ico_eq_sum_range]
    simp only [Finset.sum_range_succ, Finset.sum_range_zero]
    norm_num
  rw [t, div_self h10]

/-- A number between 10^k and 10^(k+1) has a leading digit from 1 to 9. -/
theorem lead_digit (x : ℝ) (k : ℕ) (h1 : (10 : ℝ) ^ k ≤ x) (h2 : x < (10 : ℝ) ^ (k + 1)) :
    1 ≤ ⌊x / 10 ^ k⌋₊ ∧ ⌊x / 10 ^ k⌋₊ ≤ 9 := by
  have hp : (0 : ℝ) < 10 ^ k := by positivity
  constructor
  · apply Nat.le_floor
    rw [Nat.cast_one, le_div_iff₀ hp]
    linarith
  · have : x / 10 ^ k < 10 := by
      rw [div_lt_iff₀ hp]
      rw [pow_succ] at h2
      linarith
    have hx : 0 ≤ x / 10 ^ k := div_nonneg (hp.le.trans h1) hp.le
    have h3 : ⌊x / 10 ^ k⌋₊ < 10 := by
      rw [Nat.floor_lt hx]
      exact_mod_cast this
    omega

/-- The relative size factor, largest over next largest, is at least 1. -/
theorem rsf_ge_one (x1 x2 : ℝ) (h2 : 0 < x2) (h : x2 ≤ x1) : 1 ≤ x1 / x2 := by
  rw [le_div_iff₀ h2]
  linarith

end Crimlab.Digits
