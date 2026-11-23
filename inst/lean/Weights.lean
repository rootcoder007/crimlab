/-
  crimlab: inst/lean/Weights.lean

  Weights that sum to 1 and what follows from it.

    * Weights w / sum w sum to 1 (normalised kernels, posterior group
      probabilities pi_k L_k / sum_l pi_l L_l of zgll(), mvtll() and
      gbtrj(), the cell weights of datumpmap(), row-standardised spatial
      weights of spwt()).
    * The aoristic weights of one event, the lengths of its interval in
      each bin over the length of the interval, sum to 1, so the bin
      totals of aorwt() add up to the number of events.
    * The M-step of a mixture (zgem(), mvtem()) sets each group share to
      the mean posterior; the shares sum to 1.
    * A weighted mean with weights from 0 summing to 1 lies between any
      bounds on the values: an inverse-distance interpolation (idwint()),
      a stacked prediction (suplrn()) and a synthetic control (synthc())
      stay within the range of what they average.
    * Weights w(s, t) that share each source unit s out over the target
      units (rows summing to 1) keep the total: arwt(), bndxw().
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Weights

/-- Weights divided by their sum add up to 1. -/
theorem normalise {k : ℕ} (w : Fin k → ℝ) (h : ∑ i, w i ≠ 0) : ∑ i, w i / ∑ j, w j = 1 := by
  rw [← Finset.sum_div, div_self h]

/-- Posterior group probabilities pi_k L_k / sum_l pi_l L_l sum to 1. -/
theorem posterior_sum {k : ℕ} (p L : Fin k → ℝ) (h : ∑ l, p l * L l ≠ 0) :
    ∑ j, p j * L j / ∑ l, p l * L l = 1 := by
  rw [← Finset.sum_div, div_self h]

/-- Each posterior group probability lies in [0, 1]. -/
theorem posterior_mem {k : ℕ} (p L : Fin k → ℝ) (j : Fin k) (hp : ∀ l, 0 ≤ p l * L l)
    (h : 0 < ∑ l, p l * L l) :
    0 ≤ p j * L j / ∑ l, p l * L l ∧ p j * L j / ∑ l, p l * L l ≤ 1 := by
  constructor
  · exact div_nonneg (hp j) h.le
  · rw [div_le_one h]
    exact Finset.single_le_sum (fun l _ => hp l) (Finset.mem_univ j)

/-- Group shares set to the mean posterior over n units sum to 1. -/
theorem mstep_shares {n k : ℕ} (post : Fin n → Fin k → ℝ) (hn : 0 < n)
    (h : ∀ i, ∑ j, post i j = 1) : ∑ j, (∑ i, post i j) / n = 1 := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  rw [← Finset.sum_div, Finset.sum_comm, Finset.sum_congr rfl fun i _ => h i]
  simp [hn']

/-- The aoristic weights of an event over the bins sum to 1 when the
lengths in the bins make up the event's interval. -/
theorem aoristic_event {b : ℕ} (len : Fin b → ℝ) (f e : ℝ) (h : f ≠ e)
    (hl : ∑ j, len j = e - f) : ∑ j, len j / (e - f) = 1 := by
  rw [← Finset.sum_div, hl, div_self (sub_ne_zero.mpr (Ne.symm h))]

/-- Bin totals of weights that sum to 1 for each of n events add up to n. -/
theorem aoristic_total {n b : ℕ} (w : Fin n → Fin b → ℝ) (h : ∀ i, ∑ j, w i j = 1) :
    ∑ j, ∑ i, w i j = n := by
  rw [Finset.sum_comm, Finset.sum_congr rfl fun i _ => h i]
  simp

/-- A weighted mean with weights from 0 summing to 1 lies between any
bounds on the values. -/
theorem convex_mem {k : ℕ} (w x : Fin k → ℝ) (m M : ℝ) (hw : ∀ i, 0 ≤ w i)
    (hs : ∑ i, w i = 1) (hm : ∀ i, m ≤ x i) (hM : ∀ i, x i ≤ M) :
    m ≤ ∑ i, w i * x i ∧ ∑ i, w i * x i ≤ M := by
  constructor
  · calc m = ∑ i, w i * m := by rw [← Finset.sum_mul, hs, one_mul]
      _ ≤ ∑ i, w i * x i :=
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hm i) (hw i)
  · calc ∑ i, w i * x i ≤ ∑ i, w i * M :=
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hM i) (hw i)
      _ = M := by rw [← Finset.sum_mul, hs, one_mul]

/-- A weighted mean with weights summing to 1 returns a constant: an
interpolator or a kriging predictor with such weights is exact for a
flat surface. -/
theorem convex_const {k : ℕ} (w : Fin k → ℝ) (c : ℝ) (hs : ∑ i, w i = 1) :
    ∑ i, w i * c = c := by
  rw [← Finset.sum_mul, hs, one_mul]

/-- Counts shared out from source units to target units with weights that
sum to 1 over the targets keep their total. -/
theorem crosswalk_total {s t : ℕ} (w : Fin s → Fin t → ℝ) (x : Fin s → ℝ)
    (h : ∀ i, ∑ j, w i j = 1) : ∑ j, ∑ i, w i j * x i = ∑ i, x i := by
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_mul, h i, one_mul]

end Crimlab.Weights
