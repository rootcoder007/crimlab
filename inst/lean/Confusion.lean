/-
  crimlab: inst/lean/Confusion.lean

  The confusion-table metrics of fair(). With counts TP, FP, TN, FN from 0:
  every rate x / m with 0 <= x <= m lies in [0, 1]; the false positive rate
  FP / (FP + TN) is 1 - tnr and the false negative rate is 1 - tpr; and
  the Matthews correlation (TP TN - FP FN) / sqrt((TP + FP)(TP + FN)(TN +
  FP)(TN + FN)) lies in [-1, 1].
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Confusion

/-- A rate x / m with 0 <= x <= m lies in [0, 1]. -/
theorem rate_mem (x m : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ m) : 0 ≤ x / m ∧ x / m ≤ 1 := by
  constructor
  · exact div_nonneg h0 (h0.trans h1)
  · exact div_le_one_of_le₀ h1 (h0.trans h1)

/-- The false positive rate FP / (FP + TN) is 1 - tnr. -/
theorem fpr_eq (fp tn : ℝ) (h : tn + fp ≠ 0) : fp / (fp + tn) = 1 - tn / (tn + fp) := by
  have h' : fp + tn ≠ 0 := by rwa [add_comm]
  field_simp
  ring

/-- The false negative rate FN / (FN + TP) is 1 - tpr. -/
theorem fnr_eq (fn tp : ℝ) (h : tp + fn ≠ 0) : fn / (fn + tp) = 1 - tp / (tp + fn) := by
  have h' : fn + tp ≠ 0 := by rwa [add_comm]
  field_simp
  ring

/-- The square of the numerator of the Matthews correlation is at most the
product of the four margins. -/
theorem mcc_sq (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    (a * d - b * c) ^ 2 ≤ (a + b) * (a + c) * (d + b) * (d + c) := by
  have e : (a + b) * (a + c) * (d + b) * (d + c) - (a * d - b * c) ^ 2 =
      a ^ 2 * c * d + a ^ 2 * b * d + a ^ 2 * b * c + a * c * d ^ 2 + a * c ^ 2 * d +
      a * b * c ^ 2 + a * b * d ^ 2 + a * b ^ 2 * d + a * b ^ 2 * c + b * c * d ^ 2 +
      b * c ^ 2 * d + b ^ 2 * c * d + 4 * (a * b * c * d) := by ring
  have : 0 ≤ (a + b) * (a + c) * (d + b) * (d + c) - (a * d - b * c) ^ 2 := by
    rw [e]
    positivity
  linarith

/-- The Matthews correlation lies in [-1, 1]; a = TP, b = FP, c = FN,
d = TN. -/
theorem mcc_abs_le_one (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    |(a * d - b * c) / Real.sqrt ((a + b) * (a + c) * (d + b) * (d + c))| ≤ 1 := by
  rw [abs_div, abs_of_nonneg (Real.sqrt_nonneg _)]
  exact div_le_one_of_le₀ (Real.abs_le_sqrt (mcc_sq a b c d ha hb hc hd)) (Real.sqrt_nonneg _)

end Crimlab.Confusion
