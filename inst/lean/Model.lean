/-
  crimlab: inst/lean/Model.lean

  Outcome models (mnlogt(), mlpfit(), mlvlgt(), qntreg(), lgtreg(),
  dynprb(), gologt(), goprob()).

    * Multinomial logit: the probabilities exp(v_k) / sum exp(v_l) are
      positive and sum to 1, and do not change when the same number is
      subtracted from every linear predictor, which is what a change of
      reference category does.
    * The two-class case is the logistic function, and its log-likelihood
      term has the derivative y - p in the linear predictor: the score of
      logistic regression and of a network's output layer.
    * Random-intercept logit: the intraclass correlation s2 / (s2 + pi^2 /
      3) lies in [0, 1) and rises with s2; the median odds ratio
      exp(sqrt(2 s2) q), q >= 0, is at least 1.
    * A partial effect on the probability scale lies in [-1, 1]; the
      share s2 / (1 + s2) of a probit random intercept lies in [0, 1).
    * Ordered outcomes: category probabilities, differences of exceedance
      probabilities from 1 down to 0, sum to 1.
    * Quantile regression: the check loss e (tau - 1(e < 0)) is the larger
      of tau e and (tau - 1) e, so it is not negative, convex, and scales
      with a positive factor.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Model

variable {K : ℕ}

/-- The multinomial logit probability of class k. -/
def smax (v : Fin K → ℝ) (k : Fin K) : ℝ := Real.exp (v k) / ∑ l, Real.exp (v l)

theorem denom_pos (v : Fin K → ℝ) (k : Fin K) : 0 < ∑ l, Real.exp (v l) :=
  Finset.sum_pos (fun _ _ => Real.exp_pos _) ⟨k, Finset.mem_univ _⟩

/-- Each probability is positive. -/
theorem smax_pos (v : Fin K → ℝ) (k : Fin K) : 0 < smax v k :=
  div_pos (Real.exp_pos _) (denom_pos v k)

/-- The probabilities sum to 1. -/
theorem smax_sum (v : Fin K → ℝ) (hK : 0 < K) : ∑ k, smax v k = 1 := by
  unfold smax
  rw [← Finset.sum_div, div_self (denom_pos v ⟨0, hK⟩).ne']

/-- Subtracting the same number from every linear predictor, as a change
of reference category does, leaves the probabilities as they were. -/
theorem smax_shift (v : Fin K → ℝ) (c : ℝ) (k : Fin K) : smax (fun l => v l - c) k = smax v k := by
  unfold smax
  have e : ∑ l, Real.exp (v l - c) = Real.exp (-c) * ∑ l, Real.exp (v l) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun l _ => by rw [← Real.exp_add]; ring_nf
  have e2 : Real.exp (v k - c) = Real.exp (-c) * Real.exp (v k) := by
    rw [← Real.exp_add]
    ring_nf
  rw [e, e2, mul_div_mul_left _ _ (Real.exp_pos _).ne']

/-- With two classes and predictors (0, z) the probability of the second
is the logistic function of z. -/
theorem smax_two (z : ℝ) : Real.exp z / (Real.exp 0 + Real.exp z) = 1 / (1 + Real.exp (-z)) := by
  have h := Real.exp_pos z
  rw [Real.exp_zero, Real.exp_neg]
  field_simp
  ring

/-- The log-likelihood term y z - log(1 + exp(z)) of a 0/1 outcome has the
derivative y - p in the linear predictor z, p = exp(z) / (1 + exp(z)). -/
theorem logit_score (y z : ℝ) :
    HasDerivAt (fun t => y * t - Real.log (1 + Real.exp t))
      (y - Real.exp z / (1 + Real.exp z)) z := by
  have hpos : 0 < 1 + Real.exp z := by linarith [Real.exp_pos z]
  have h1 : HasDerivAt (fun t => 1 + Real.exp t) (Real.exp z) z := by
    simpa using (Real.hasDerivAt_exp z).const_add 1
  have h2 := h1.log hpos.ne'
  have h3 := ((hasDerivAt_id z).const_mul y).sub h2
  convert h3 using 1
  · funext t
    simp
  · simp

/-- The intraclass correlation s2 / (s2 + pi^2 / 3) lies in [0, 1). -/
theorem icc_mem (s2 : ℝ) (h : 0 ≤ s2) :
    0 ≤ s2 / (s2 + Real.pi ^ 2 / 3) ∧ s2 / (s2 + Real.pi ^ 2 / 3) < 1 := by
  have hp : 0 < Real.pi ^ 2 / 3 := by positivity
  constructor
  · positivity
  · rw [div_lt_one (by linarith)]
    linarith

/-- The intraclass correlation rises with the variance of the intercepts. -/
theorem icc_mono (s t : ℝ) (hs : 0 ≤ s) (hst : s ≤ t) :
    s / (s + Real.pi ^ 2 / 3) ≤ t / (t + Real.pi ^ 2 / 3) := by
  have hp : 0 < Real.pi ^ 2 / 3 := by positivity
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

/-- The median odds ratio exp(sqrt(2 s2) q) with q from 0 is at least 1. -/
theorem mor_ge_one (s2 q : ℝ) (hq : 0 ≤ q) : 1 ≤ Real.exp (Real.sqrt (2 * s2) * q) :=
  Real.one_le_exp (mul_nonneg (Real.sqrt_nonneg _) hq)

/-- The check loss of quantile regression. -/
def check (tau e : ℝ) : ℝ := if e < 0 then e * (tau - 1) else e * tau

/-- The check loss is the larger of tau e and (tau - 1) e. -/
theorem check_eq_max (tau e : ℝ) : check tau e = max (tau * e) ((tau - 1) * e) := by
  unfold check
  split_ifs with h
  · rw [max_eq_right (by nlinarith)]
    ring
  · rw [max_eq_left (by nlinarith)]
    ring

/-- The check loss is not negative for tau in [0, 1]. -/
theorem check_nonneg (tau e : ℝ) (t0 : 0 ≤ tau) (t1 : tau ≤ 1) : 0 ≤ check tau e := by
  unfold check
  split_ifs with h
  · nlinarith
  · exact mul_nonneg (by linarith) t0

/-- The check loss is convex. -/
theorem check_convex (tau a b t : ℝ) (t0 : 0 ≤ t) (t1 : t ≤ 1) :
    check tau (t * a + (1 - t) * b) ≤ t * check tau a + (1 - t) * check tau b := by
  simp only [check_eq_max]
  have a1 := le_max_left (tau * a) ((tau - 1) * a)
  have a2 := le_max_right (tau * a) ((tau - 1) * a)
  have b1 := le_max_left (tau * b) ((tau - 1) * b)
  have b2 := le_max_right (tau * b) ((tau - 1) * b)
  have s : 0 ≤ 1 - t := by linarith
  apply max_le <;> nlinarith

/-- Rescaling the residual by a positive factor rescales the loss: the
fitted quantile of c y is c times that of y. -/
theorem check_scale (tau e c : ℝ) (hc : 0 < c) : check tau (c * e) = c * check tau e := by
  unfold check
  by_cases h : e < 0
  · have : c * e < 0 := mul_neg_of_pos_of_neg hc h
    simp [h, this]
    ring
  · have : ¬ c * e < 0 := not_lt.mpr (mul_nonneg hc.le (not_lt.mp h))
    simp [h, this]
    ring

/-- A partial effect on the probability scale, the difference of two
probabilities, lies in [-1, 1]. -/
theorem prob_diff_mem (p q : ℝ) (p0 : 0 ≤ p) (p1 : p ≤ 1) (q0 : 0 ≤ q) (q1 : q ≤ 1) :
    -1 ≤ p - q ∧ p - q ≤ 1 := by
  constructor <;> linarith

/-- The share of the latent variance due to a random intercept of variance
s2 in a probit, s2 / (1 + s2), lies in [0, 1). -/
theorem probit_icc_mem (s2 : ℝ) (h : 0 ≤ s2) : 0 ≤ s2 / (1 + s2) ∧ s2 / (1 + s2) < 1 := by
  constructor
  · positivity
  · rw [div_lt_one (by linarith)]
    linarith

/-- Ordered outcome: with exceedance probabilities G(0) = 1 and G(M) = 0,
the M category probabilities G(j) - G(j + 1) sum to 1, whether or not the
fitted exceedance probabilities fall monotonically. -/
theorem ord_sum (G : ℕ → ℝ) (M : ℕ) (h0 : G 0 = 1) (hM : G M = 0) :
    ∑ j ∈ Finset.range M, (G j - G (j + 1)) = 1 := by
  have : ∑ j ∈ Finset.range M, (G j - G (j + 1)) = -∑ j ∈ Finset.range M, (G (j + 1) - G j) := by
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [this, Finset.sum_range_sub, h0, hM]
  ring

end Crimlab.Model
