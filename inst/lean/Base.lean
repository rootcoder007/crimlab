/-
  crimlab: inst/lean/Base.lean

  Facts that several families of functions rest on, proved once here and
  imported by the files that use them.

    * Weighted mean (cwtd(), cgstat(), sdell(), webpt(), dstntst()): with
      weights from 0 and a positive total it lies between bounds on the
      values (wmean_le, le_wmean); deviations about any point c split as
        ∑ w (x − c)² = ∑ w (x − m)² + W (m − c)²     (parallel_axis)
      with m the weighted mean and W the total weight, so for W > 0 the
      weighted mean minimises the weighted sum of squares (mean_minimises).
    * The inverse logit expit(x) = 1 / (1 + e^(−x)) lies in (0, 1), undoes
      the log odds and does not decrease (expit_mem, expit_logit,
      expit_mono).
    * Shares and deviations: x / m lies in [0, 1] for 0 ≤ x ≤ m (div_mem);
      a / (a + b) = 1 − b / (b + a) (compl_share); values over their total
      sum to 1, and c times them to c (share_sum, mul_share_sum);
      deviations from the mean sum to 0, also after division by a scale
      (centred_sum, centred_div_sum); the residual of a least-squares
      projection on one vector is orthogonal to it (proj_orth); a sum of
      successive differences telescopes (telescope).
    * Probabilities: for p and the p_k in [0, 1], 1 − (1 − p)^k and
      1 − ∏ (1 − p_k) lie in [0, 1] (one_sub_pow_mem, one_sub_prod_mem);
      1 − e^(−t) lies in [0, 1) for t from 0 (one_sub_exp_mem); the
      difference of two probabilities lies in [−1, 1] (sub_mem).
    * A convex combination lies between its two ends (convex_between).
    * log10(e^d) = d / ln 10 (logb10_exp).

  Not proved here: anything about how the code computes these numbers in
  floating point.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section
open Finset

namespace Crimlab.Base

section wm

variable {ι : Type*} [Fintype ι]

/-- The weighted mean (∑ w x) / ∑ w. -/
def wmean (w x : ι → ℝ) : ℝ := (∑ i, w i * x i) / ∑ i, w i

/-- The weighted sum of squared deviations of `x` from `c`. -/
def ssq (w x : ι → ℝ) (c : ℝ) : ℝ := ∑ i, w i * (x i - c) ^ 2

/-- cwtd(), webpt(): with weights from 0 and a positive total, the weighted
mean is at most any upper bound on the values. Not covered: negative
weights. -/
theorem wmean_le (w x : ι → ℝ) (M : ℝ) (hw : ∀ i, 0 ≤ w i) (hW : 0 < ∑ i, w i)
    (h : ∀ i, x i ≤ M) : wmean w x ≤ M := by
  unfold wmean
  rw [div_le_iff₀ hW, mul_sum]
  exact sum_le_sum fun i _ => by nlinarith [hw i, h i]

/-- cwtd(): with weights from 0 and a positive total, the weighted mean is
at least any lower bound on the values. -/
theorem le_wmean (w x : ι → ℝ) (m : ℝ) (hw : ∀ i, 0 ≤ w i) (hW : 0 < ∑ i, w i)
    (h : ∀ i, m ≤ x i) : m ≤ wmean w x := by
  unfold wmean
  rw [le_div_iff₀ hW, mul_sum]
  exact sum_le_sum fun i _ => by nlinarith [hw i, h i]

/-- The weighted sum of squares about a, expanded in the moments ∑ w x², ∑ w x
and ∑ w. -/
lemma ssq_expand (w x : ι → ℝ) (a : ℝ) :
    ssq w x a = (∑ i, w i * x i ^ 2) - 2 * a * (∑ i, w i * x i) + a ^ 2 * ∑ i, w i := by
  unfold ssq
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun i _ => by ring

/-- sdell(), dstntst(): the parallel-axis identity. Deviations about any
point are those about the weighted mean plus the total weight times the
squared offset; only a nonzero total weight is needed. -/
theorem parallel_axis (w x : ι → ℝ) (hW : ∑ i, w i ≠ 0) (c : ℝ) :
    ssq w x c = ssq w x (wmean w x) + (∑ i, w i) * (wmean w x - c) ^ 2 := by
  rw [ssq_expand, ssq_expand]
  unfold wmean
  field_simp
  ring

/-- cgstat(), dstntst(): for a positive total weight the weighted mean
minimises the weighted sum of squared deviations (Cochran's Q is the
minimum). The single weights may have any sign. -/
theorem mean_minimises (w x : ι → ℝ) (hW : 0 < ∑ i, w i) (c : ℝ) :
    ssq w x (wmean w x) ≤ ssq w x c := by
  rw [parallel_axis w x hW.ne' c]
  nlinarith [mul_nonneg hW.le (sq_nonneg (wmean w x - c))]

end wm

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
  apply one_div_le_one_div_of_le (by positivity)
  have : Real.exp (-y) ≤ Real.exp (-x) := Real.exp_le_exp.mpr (by linarith)
  linarith

/-- A count over a larger count, 0 ≤ x ≤ m, lies in [0, 1] (a confidence,
a rate, an efficiency index). -/
theorem div_mem (x m : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ m) : 0 ≤ x / m ∧ x / m ≤ 1 :=
  ⟨div_nonneg h0 (h0.trans h1), div_le_one_of_le₀ h1 (h0.trans h1)⟩

/-- A share and its complement: a / (a + b) = 1 − b / (b + a) (false
positive rate against specificity, false negative rate against
sensitivity). -/
theorem compl_share (a b : ℝ) (h : b + a ≠ 0) : a / (a + b) = 1 - b / (b + a) := by
  rw [add_comm a b]
  field_simp
  ring

/-- Values over their total sum to 1. -/
theorem share_sum {k : ℕ} (w : Fin k → ℝ) (h : ∑ i, w i ≠ 0) : ∑ i, w i / ∑ j, w j = 1 := by
  rw [← sum_div, div_self h]

/-- c times the values over their total sum to c (expected counts summing
to N, a proportional allocation summing to the sample size). -/
theorem mul_share_sum {k : ℕ} (a : Fin k → ℝ) (c : ℝ) (h : ∑ i, a i ≠ 0) :
    ∑ i, c * a i / ∑ j, a j = c := by
  rw [← sum_div, ← mul_sum, mul_div_assoc, div_self h, mul_one]

/-- Deviations from the mean sum to 0. -/
theorem centred_sum {n : ℕ} (hn : 0 < n) (x : Fin n → ℝ) : ∑ i, (x i - (∑ j, x j) / n) = 0 := by
  have h : (n : ℝ) ≠ 0 := by positivity
  rw [sum_sub_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul,
    mul_div_cancel₀ _ h, sub_self]

/-- Deviations from the mean over any scale s sum to 0 (z scores). -/
theorem centred_div_sum {n : ℕ} (hn : 0 < n) (x : Fin n → ℝ) (s : ℝ) :
    ∑ i, (x i - (∑ j, x j) / n) / s = 0 := by
  rw [← sum_div, centred_sum hn x, zero_div]

/-- The residual of the least-squares projection of b on B is orthogonal
to B: ∑ (b − (B·b / B·B) B) B = 0. -/
theorem proj_orth {p : ℕ} (b B : Fin p → ℝ) (hB : ∑ k, B k * B k ≠ 0) :
    ∑ k, (b k - (∑ q, B q * b q) / (∑ q, B q * B q) * B k) * B k = 0 := by
  have e : ∑ k, (b k - (∑ q, B q * b q) / (∑ q, B q * B q) * B k) * B k =
      ∑ k, B k * b k - (∑ q, B q * b q) / (∑ q, B q * B q) * ∑ k, B k * B k := by
    rw [mul_sum, ← sum_sub_distrib]
    exact sum_congr rfl fun k _ => by ring
  rw [e, div_mul_cancel₀ _ hB, sub_self]

/-- Successive differences telescope: ∑_{j < p} (v (j+1) − v j) = v p − v 0
(the Shapley values along one ordering add up to the total change, the
accumulated local effects to the end value). -/
theorem telescope (v : ℕ → ℝ) (p : ℕ) : ∑ j ∈ range p, (v (j + 1) - v j) = v p - v 0 :=
  sum_range_sub v p

/-- For p in [0, 1], 1 − (1 − p)^k lies in [0, 1]: the chance of at least
one event in k independent trials. -/
theorem one_sub_pow_mem (p : ℝ) (k : ℕ) (p0 : 0 ≤ p) (p1 : p ≤ 1) :
    0 ≤ 1 - (1 - p) ^ k ∧ 1 - (1 - p) ^ k ≤ 1 := by
  have h0 : 0 ≤ (1 - p) ^ k := pow_nonneg (by linarith) k
  have h1 : (1 - p) ^ k ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
  constructor <;> linarith

/-- For p_k in [0, 1], 1 − ∏ (1 − p_k) lies in [0, 1]: the chance of at
least one detection over independent passes. -/
theorem one_sub_prod_mem {T : ℕ} (p : Fin T → ℝ) (h0 : ∀ k, 0 ≤ p k) (h1 : ∀ k, p k ≤ 1) :
    0 ≤ 1 - ∏ k, (1 - p k) ∧ 1 - ∏ k, (1 - p k) ≤ 1 := by
  have a := prod_nonneg fun k (_ : k ∈ univ) => (by linarith [h1 k] : 0 ≤ 1 - p k)
  have b := prod_le_one₀ (s := univ) (fun k _ => (by linarith [h1 k] : 0 ≤ 1 - p k))
    (fun k _ => (by linarith [h0 k] : 1 - p k ≤ 1))
  constructor <;> linarith

/-- For t from 0, 1 − e^(−t) lies in [0, 1): the exponential distribution
function, the random-search detection probability. -/
theorem one_sub_exp_mem (t : ℝ) (ht : 0 ≤ t) : 0 ≤ 1 - Real.exp (-t) ∧ 1 - Real.exp (-t) < 1 := by
  have h1 : Real.exp (-t) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have h2 := Real.exp_pos (-t)
  constructor <;> linarith

/-- The difference of two probabilities lies in [−1, 1]. -/
theorem sub_mem (p q : ℝ) (p0 : 0 ≤ p) (p1 : p ≤ 1) (q0 : 0 ≤ q) (q1 : q ≤ 1) :
    -1 ≤ p - q ∧ p - q ≤ 1 := by
  constructor <;> linarith

/-- A convex combination w x + (1 − w) y, w in [0, 1], lies between y and x
(the empirical-Bayes estimate between count and prediction, a smoothed
level between the new value and the old one). -/
theorem convex_between (w x y : ℝ) (h0 : 0 ≤ w) (h1 : w ≤ 1) :
    min y x ≤ w * x + (1 - w) * y ∧ w * x + (1 - w) * y ≤ max y x := by
  constructor
  · have := min_le_left y x; have := min_le_right y x; nlinarith
  · have := le_max_left y x; have := le_max_right y x; nlinarith


/-- log10(e^d) = d / ln 10: a natural-log likelihood ratio on the log10
scale. -/
theorem logb10_exp (d : ℝ) : Real.logb 10 (Real.exp d) = d / Real.log 10 := by
  rw [Real.logb, Real.log_exp]

end Crimlab.Base
