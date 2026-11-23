/-
  crimlab: inst/lean/Tools.lean

  Risk tools read as tables (cnftab(), rskval(), cstcut(), eqbase(),
  rskslm()).

    * Bayes' rule links the two readings of a confusion table: the
      forecasting accuracy TP / (TP + FP) is sens prev / (sens prev +
      (1 - spec) (1 - prev)).
    * With a calibrated probability p of failure and costs a of a false
      positive and b of a false negative, flagging costs less exactly when
      p is at least a / (a + b) = 1 / (1 + b / a).
    * Weights p* / p on a group's positives and (1 - p*) / (1 - p) on its
      negatives keep the group's total weight and give it the base rate
      p* exactly.
    * The gap (upper - lower) / upper between an objective and a lower
      bound lies in [0, 1]; the logistic loss log(1 + exp(-m)) is
      positive, so a penalised objective is at least the penalty.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Tools

/-- Bayes' rule for a confusion table: the share of forecast failures that
fail, from the sensitivity, the specificity and the base rate. -/
theorem ppv_bayes (tp fp fn tn : ℝ) (h1 : 0 < tp) (h2 : 0 < fp) (h3 : 0 < fn) (h4 : 0 < tn) :
    tp / (tp + fp) =
      tp / (tp + fn) * ((tp + fn) / (tp + fp + fn + tn)) /
        (tp / (tp + fn) * ((tp + fn) / (tp + fp + fn + tn)) +
          (1 - tn / (tn + fp)) * (1 - (tp + fn) / (tp + fp + fn + tn))) := by
  have hn : 0 < tp + fp + fn + tn := by positivity
  have e1 : 1 - tn / (tn + fp) = fp / (tn + fp) := by
    field_simp
    ring
  have e2 : 1 - (tp + fn) / (tp + fp + fn + tn) = (fp + tn) / (tp + fp + fn + tn) := by
    field_simp
    ring
  rw [e1, e2]
  field_simp
  ring

/-- Flagging a case with failure probability p costs no more than not
flagging it exactly when p is at least a / (a + b). -/
theorem cut_opt (p a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (1 - p) * a ≤ p * b ↔ a / (a + b) ≤ p := by
  rw [div_le_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith

/-- The cut a / (a + b) is 1 / (1 + ratio), ratio = b / a the cost of a
false negative in false positives. -/
theorem cut_ratio (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : a / (a + b) = 1 / (1 + b / a) := by
  field_simp

/-- Reweighting a group with base rate p to the target p*: the weighted
base rate is p* exactly. -/
theorem eqbase_rate (p ps : ℝ) (h0 : 0 < p) (h1 : p < 1) :
    p * (ps / p) / (p * (ps / p) + (1 - p) * ((1 - ps) / (1 - p))) = ps := by
  have h : 1 - p ≠ 0 := by linarith
  have e1 : p * (ps / p) = ps := by field_simp
  have e2 : (1 - p) * ((1 - ps) / (1 - p)) = 1 - ps := by field_simp
  rw [e1, e2]
  ring_nf

/-- The reweighting keeps the group's total weight. -/
theorem eqbase_total (p ps : ℝ) (h0 : 0 < p) (h1 : p < 1) :
    p * (ps / p) + (1 - p) * ((1 - ps) / (1 - p)) = 1 := by
  have h : 1 - p ≠ 0 := by linarith
  field_simp
  ring

/-- The optimality gap (upper - lower) / upper lies in [0, 1]. -/
theorem gap_mem (lower upper : ℝ) (hl : 0 ≤ lower) (hu : 0 < upper) (h : lower ≤ upper) :
    0 ≤ (upper - lower) / upper ∧ (upper - lower) / upper ≤ 1 := by
  constructor
  · exact div_nonneg (by linarith) hu.le
  · rw [div_le_one hu]
    linarith

/-- The logistic loss of a margin is positive. -/
theorem logistic_loss_pos (m : ℝ) : 0 < Real.log (1 + Real.exp (-m)) :=
  Real.log_pos (by linarith [Real.exp_pos (-m)])

end Crimlab.Tools
