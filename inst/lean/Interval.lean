/-
  crimlab: inst/lean/Interval.lean

  Intervals for a proportion, as smlci(), shrs() and svypci() compute them.

  Wilson's score interval for p = x / n at normal quantile z has the centre
  (p + z^2 / (2n)) / (1 + z^2 / n) and the half-width z sqrt(p (1 - p) / n
  + z^2 / (4 n^2)) / (1 + z^2 / n). For p in [0, 1] it contains p and lies
  in [0, 1] before any clipping, so the clip in the code removes rounding
  only. Its centre is the Agresti-Coull estimate (x + z^2 / 2) / (n + z^2).

  svypci() runs the same interval at the effective sample size ne = p (1 -
  p) / s^2, the size at which a simple random sample has the variance s^2;
  its logit interval expit(logit(p) - h), expit(logit(p) + h) contains p and lies inside (0,
  1). Shares of a complete grouping (shrs()) sum to 100.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Interval

/-- The quantity under the root of Wilson's interval. -/
def wd (p n z : ℝ) : ℝ := p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)

/-- The lower end of Wilson's interval. -/
def wlo (p n z : ℝ) : ℝ := (p + z ^ 2 / (2 * n) - z * Real.sqrt (wd p n z)) / (1 + z ^ 2 / n)

/-- The upper end of Wilson's interval. -/
def whi (p n z : ℝ) : ℝ := (p + z ^ 2 / (2 * n) + z * Real.sqrt (wd p n z)) / (1 + z ^ 2 / n)

theorem wd_nonneg (p n z : ℝ) (hn : 0 < n) (h0 : 0 ≤ p) (h1 : p ≤ 1) : 0 ≤ wd p n z := by
  unfold wd
  have : 0 ≤ p * (1 - p) := mul_nonneg h0 (by linarith)
  positivity

/-- z times the root, squared, written out: the algebra every bound below
rests on. -/
theorem zr_sq (p n z : ℝ) (hn : 0 < n) (h0 : 0 ≤ p) (h1 : p ≤ 1) :
    (z * Real.sqrt (wd p n z)) ^ 2 = z ^ 2 * p * (1 - p) / n + (z ^ 2 / (2 * n)) ^ 2 := by
  rw [mul_pow, Real.sq_sqrt (wd_nonneg p n z hn h0 h1)]
  unfold wd
  field_simp
  ring

/-- Wilson's interval contains the estimate. -/
theorem wilson_contains (p n z : ℝ) (hn : 0 < n) (hz : 0 ≤ z) (h0 : 0 ≤ p) (h1 : p ≤ 1) :
    wlo p n z ≤ p ∧ p ≤ whi p n z := by
  have hq := zr_sq p n z hn h0 h1
  have hr : 0 ≤ z * Real.sqrt (wd p n z) := mul_nonneg hz (Real.sqrt_nonneg _)
  have hu : 0 ≤ z ^ 2 / n := by positivity
  have hd : 0 < 1 + z ^ 2 / n := by linarith
  have hpp : 0 ≤ z ^ 2 * p * (1 - p) / n := by
    have : 0 ≤ p * (1 - p) := mul_nonneg h0 (by linarith)
    rw [mul_assoc]
    positivity
  have e : z ^ 2 / (2 * n) = z ^ 2 / n / 2 := by field_simp
  have key : (z ^ 2 / n * (p - 1 / 2)) ^ 2 ≤ (z * Real.sqrt (wd p n z)) ^ 2 := by
    rw [hq, e]
    nlinarith [mul_nonneg hu hu, mul_nonneg (mul_nonneg hu hu) (mul_nonneg h0 (sub_nonneg.mpr h1))]
  obtain ⟨k1, k2⟩ := abs_le_of_sq_le_sq' key hr
  unfold wlo whi
  rw [div_le_iff₀ hd, le_div_iff₀ hd, e]
  constructor <;> nlinarith

/-- The lower end of Wilson's interval is not below 0. -/
theorem wilson_lo_nonneg (p n z : ℝ) (hn : 0 < n) (h0 : 0 ≤ p) (h1 : p ≤ 1) :
    0 ≤ wlo p n z := by
  have hq := zr_sq p n z hn h0 h1
  have hu : 0 ≤ z ^ 2 / n := by positivity
  have hd : 0 < 1 + z ^ 2 / n := by linarith
  have e : z ^ 2 / (2 * n) = z ^ 2 / n / 2 := by field_simp
  have e2 : z ^ 2 * p * (1 - p) / n = z ^ 2 / n * (p * (1 - p)) := by field_simp
  have hb : 0 ≤ p + z ^ 2 / (2 * n) := by rw [e]; linarith
  have key : (z * Real.sqrt (wd p n z)) ^ 2 ≤ (p + z ^ 2 / (2 * n)) ^ 2 := by
    rw [hq, e2, e]
    nlinarith [mul_nonneg hu (mul_nonneg h0 h0), mul_nonneg h0 h0]
  have := abs_le_of_sq_le_sq' key hb
  unfold wlo
  exact div_nonneg (by linarith [this.2]) hd.le

/-- The upper end of Wilson's interval is not above 1. -/
theorem wilson_hi_le_one (p n z : ℝ) (hn : 0 < n) (h0 : 0 ≤ p) (h1 : p ≤ 1) :
    whi p n z ≤ 1 := by
  have hq := zr_sq p n z hn h0 h1
  have hu : 0 ≤ z ^ 2 / n := by positivity
  have hd : 0 < 1 + z ^ 2 / n := by linarith
  have e : z ^ 2 / (2 * n) = z ^ 2 / n / 2 := by field_simp
  have e2 : z ^ 2 * p * (1 - p) / n = z ^ 2 / n * (p * (1 - p)) := by field_simp
  have hb : 0 ≤ 1 - p + z ^ 2 / (2 * n) := by rw [e]; linarith
  have key : (z * Real.sqrt (wd p n z)) ^ 2 ≤ (1 - p + z ^ 2 / (2 * n)) ^ 2 := by
    rw [hq, e2, e]
    nlinarith [mul_nonneg hu (mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr h1)),
      mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr h1)]
  have := abs_le_of_sq_le_sq' key hb
  unfold whi
  rw [div_le_iff₀ hd, e]
  rw [e] at this
  linarith [this.2]

/-- The centre of Wilson's interval is the Agresti-Coull estimate
(x + z^2 / 2) / (n + z^2). -/
theorem wilson_centre (x n z : ℝ) (hn : 0 < n) :
    (x / n + z ^ 2 / (2 * n)) / (1 + z ^ 2 / n) = (x + z ^ 2 / 2) / (n + z ^ 2) := by
  have : 0 < n + z ^ 2 := by positivity
  field_simp

/-- At the effective sample size ne = p (1 - p) / s^2 a simple random
sample has the variance s^2 of the survey estimate. -/
theorem neff_var (p s : ℝ) (hp : p * (1 - p) ≠ 0) :
    p * (1 - p) / (p * (1 - p) / s ^ 2) = s ^ 2 := by
  rw [div_div_eq_mul_div, mul_div_right_comm, div_self hp, one_mul]

/-- The inverse logit. -/
def expit (x : ℝ) : ℝ := 1 / (1 + Real.exp (-x))

/-- The log odds. -/
def logit (p : ℝ) : ℝ := Real.log (p / (1 - p))

/-- The inverse logit lies strictly inside (0, 1). -/
theorem expit_mem (x : ℝ) : 0 < expit x ∧ expit x < 1 := by
  unfold expit
  have := Real.exp_pos (-x)
  constructor
  · positivity
  · rw [div_lt_one (by linarith)]
    linarith

/-- The inverse logit takes the log odds back to the proportion. -/
theorem expit_logit (p : ℝ) (h0 : 0 < p) (h1 : p < 1) : expit (logit p) = p := by
  unfold expit logit
  have h : 0 < p / (1 - p) := div_pos h0 (by linarith)
  have h1' : 1 - p ≠ 0 := by linarith
  rw [← Real.log_inv, Real.exp_log (inv_pos.mpr h), inv_div]
  field_simp
  ring

/-- The inverse logit does not decrease. -/
theorem expit_mono {x y : ℝ} (h : x ≤ y) : expit x ≤ expit y := by
  unfold expit
  have hx := Real.exp_pos (-x)
  have hy := Real.exp_pos (-y)
  apply one_div_le_one_div_of_le (by linarith)
  have : Real.exp (-y) ≤ Real.exp (-x) := Real.exp_le_exp.mpr (by linarith)
  linarith

/-- The logit interval expit(logit(p) - h), expit(logit(p) + h), h from 0,
contains p. -/
theorem logit_ci_contains (p h : ℝ) (h0 : 0 < p) (h1 : p < 1) (hh : 0 ≤ h) :
    expit (logit p - h) ≤ p ∧ p ≤ expit (logit p + h) := by
  constructor
  · calc expit (logit p - h) ≤ expit (logit p) := expit_mono (by linarith)
      _ = p := expit_logit p h0 h1
  · calc p = expit (logit p) := (expit_logit p h0 h1).symm
      _ ≤ expit (logit p + h) := expit_mono (by linarith)

/-- Shares of a complete grouping sum to 100. -/
theorem shares_sum {k : ℕ} (y : Fin k → ℝ) (h : ∑ i, y i ≠ 0) :
    ∑ i, 100 * y i / ∑ j, y j = 100 := by
  rw [← Finset.sum_div, ← Finset.mul_sum]
  field_simp

end Crimlab.Interval
