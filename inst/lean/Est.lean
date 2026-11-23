/-
  crimlab: inst/lean/Est.lean

  Weighting estimators and sensitivity (hjkipw(), smdbal(), evlx(),
  mnarsn(), kalfl(), fepnl(), ivfe(), wystep()).

    * The Horvitz-Thompson mean sum a y / n is the Hajek mean
      sum a y / sum a times sum a / n: the two agree when the weights sum
      to n.
    * A standardised mean difference does not change when the covariate is
      rescaled by a positive factor and shifted.
    * The E-value E = RR + sqrt(RR (RR - 1)) of a risk ratio from 1 is at
      least RR and satisfies E^2 = RR (2 E - 1): a confounder associated
      with both treatment and outcome by E gives a bounding factor
      E^2 / (2 E - 1) equal to RR.
    * The delta-adjusted mean ybar + (1 - pi) delta is the mixture of the
      observed mean and a missing mean shifted by delta, and its variance
      s^2 / r + delta^2 pi (1 - pi) / n is not negative.
    * A Kalman update a + K (y - a) with gain K = P / (P + s2) lies between
      the prediction and the observation, and its variance P (1 - K) is at
      most P and at most s2.
    * Stepdown adjusted p-values max(ptilde(j-1), p(j)) do not fall along
      the ordered statistics and are at least the raw ones.
    * Subtracting unit means removes a unit effect: the within
      transformation of y + a is that of y.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Est

variable {n : ℕ}

/-- The Horvitz-Thompson mean is the Hajek mean times sum a / n. -/
theorem ht_hajek (a y : Fin n → ℝ) (h : ∑ i, a i ≠ 0) :
    (∑ i, a i * y i) / n = (∑ i, a i * y i) / (∑ i, a i) * ((∑ i, a i) / n) := by
  rw [div_mul_div_comm, mul_comm, mul_div_mul_left _ _ h]

/-- When the weights sum to n the two estimators agree. -/
theorem ht_eq_hajek (a y : Fin n → ℝ) (h : ∑ i, a i = n) :
    (∑ i, a i * y i) / n = (∑ i, a i * y i) / ∑ i, a i := by
  rw [h]

/-- A standardised mean difference does not change when the covariate is
multiplied by a positive number and shifted. -/
theorem smd_affine (m1 m0 v1 v0 a b : ℝ) (ha : 0 < a) :
    ((a * m1 + b) - (a * m0 + b)) / Real.sqrt ((a ^ 2 * v1 + a ^ 2 * v0) / 2) =
      (m1 - m0) / Real.sqrt ((v1 + v0) / 2) := by
  have e : (a ^ 2 * v1 + a ^ 2 * v0) / 2 = a ^ 2 * ((v1 + v0) / 2) := by ring
  rw [e, Real.sqrt_mul (sq_nonneg a), Real.sqrt_sq ha.le,
    show a * m1 + b - (a * m0 + b) = a * (m1 - m0) by ring, mul_div_mul_left _ _ ha.ne']

/-- The E-value of a risk ratio from 1 is at least the risk ratio. -/
theorem evalue_ge (rr : ℝ) : rr ≤ rr + Real.sqrt (rr * (rr - 1)) := by
  linarith [Real.sqrt_nonneg (rr * (rr - 1))]

/-- The E-value satisfies E^2 = RR (2 E - 1): its bounding factor is the
risk ratio. -/
theorem evalue_bound (rr : ℝ) (h : 1 ≤ rr) :
    (rr + Real.sqrt (rr * (rr - 1))) ^ 2 = rr * (2 * (rr + Real.sqrt (rr * (rr - 1))) - 1) := by
  have hs : Real.sqrt (rr * (rr - 1)) ^ 2 = rr * (rr - 1) :=
    Real.sq_sqrt (mul_nonneg (by linarith) (by linarith))
  linear_combination hs

/-- With no association (RR = 1) the E-value is 1. -/
theorem evalue_one : (1 : ℝ) + Real.sqrt (1 * (1 - 1)) = 1 := by
  simp

/-- The delta-adjusted mean is the mixture of the observed mean and the
mean of the missing outcomes, taken to be ybar + delta. -/
theorem delta_mixture (ybar pi delta : ℝ) :
    ybar + (1 - pi) * delta = pi * ybar + (1 - pi) * (ybar + delta) := by
  ring

/-- The variance of the delta-adjusted mean is not negative. -/
theorem delta_var_nonneg (s2 r delta pi nn : ℝ) (hs : 0 ≤ s2) (hr : 0 < r) (hp0 : 0 ≤ pi)
    (hp1 : pi ≤ 1) (hn : 0 < nn) : 0 ≤ s2 / r + delta ^ 2 * pi * (1 - pi) / nn := by
  have : 0 ≤ pi * (1 - pi) := mul_nonneg hp0 (by linarith)
  have h2 : 0 ≤ delta ^ 2 * pi * (1 - pi) := by
    rw [mul_assoc]
    positivity
  positivity

/-- A Kalman update lies between the prediction a and the observation y. -/
theorem kalman_between (a y P s2 : ℝ) (hP : 0 ≤ P) (hs : 0 < s2) :
    min a y ≤ a + P / (P + s2) * (y - a) ∧ a + P / (P + s2) * (y - a) ≤ max a y := by
  have hK0 : 0 ≤ P / (P + s2) := by positivity
  have hK1 : P / (P + s2) ≤ 1 := by
    rw [div_le_one (by linarith)]
    linarith
  rcases le_total a y with h | h
  · rw [min_eq_left h, max_eq_right h]
    constructor <;> nlinarith
  · rw [min_eq_right h, max_eq_left h]
    constructor <;> nlinarith

/-- The variance after the update, P (1 - K), is P s2 / (P + s2): at most
P and at most s2. -/
theorem kalman_var (P s2 : ℝ) (hP : 0 ≤ P) (hs : 0 < s2) :
    P * (1 - P / (P + s2)) = P * s2 / (P + s2) ∧ P * s2 / (P + s2) ≤ P ∧
      P * s2 / (P + s2) ≤ s2 := by
  have h : 0 < P + s2 := by linarith
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    ring
  · rw [div_le_iff₀ h]
    nlinarith
  · rw [div_le_iff₀ h]
    nlinarith

/-- The within transformation removes a unit effect. -/
theorem within_removes {T : ℕ} (y : Fin T → ℝ) (a : ℝ) (t : Fin T) (hT : 0 < T) :
    (y t + a) - (∑ s, (y s + a)) / T = y t - (∑ s, y s) / T := by
  have h : (T : ℝ) ≠ 0 := by positivity
  rw [Finset.sum_add_distrib]
  simp
  field_simp
  ring

/-- Westfall-Young stepdown: the adjusted p-value max(ptilde(j-1), p(j)) is
at least the one before it and at least its own raw value, and at most 1
when both are. -/
theorem stepdown (prev p : ℝ) (h1 : prev ≤ 1) (h2 : p ≤ 1) :
    prev ≤ max prev p ∧ p ≤ max prev p ∧ max prev p ≤ 1 :=
  ⟨le_max_left _ _, le_max_right _ _, max_le h1 h2⟩

end Crimlab.Est
