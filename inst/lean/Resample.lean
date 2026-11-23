/-
  crimlab: inst/lean/Resample.lean

  Permutation and sensitivity arithmetic shared by the resampling tests.

    * A Monte Carlo p-value (1 + k) / (1 + B), k of the B resampled
      statistics at least as extreme as the observed one, lies in
      [1 / (1 + B), 1]: it is never 0 (blkprm(), rndtst(), falsctl(),
      knxnr(), gmoran(), nnidx(), ripenv(), mantst(), crossk(), stpcp(),
      synthc(), bnft(), skp(), gstr(), sptst(), jdgdsp()).
    * Rosenbaum's bounds (rswp(), rshl()): the largest and smallest chance
      of a positive difference, Gamma / (1 + Gamma) and 1 / (1 + Gamma),
      sum to 1, bracket 1 / 2 and are both 1 / 2 at Gamma = 1; the two
      Walsh positions M Gamma / (1 + Gamma) and M / (1 + Gamma) sum to M.
    * Andresen's test (sptst()): the differences of shares sum to 0 over
      the units, and the index S = 1 - F / E lies in [0, 1].
    * Scott-Knott (skp()): the between-groups sum of squares of a split
      after i of k values is k C^2 / (i (k - i)), C the sum of the first
      i deviations from the mean.
    * The block-weighted difference in means of rndtst() has weights
      m_b / N that sum to 1.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Resample

/-- A Monte Carlo p-value (1 + k) / (1 + B) with k at most B lies in
[1 / (1 + B), 1]. -/
theorem mc_pvalue_mem (k B : ℕ) (h : k ≤ B) :
    1 / (1 + (B : ℝ)) ≤ (1 + (k : ℝ)) / (1 + B) ∧ (1 + (k : ℝ)) / (1 + B) ≤ 1 := by
  have hB : (0 : ℝ) < 1 + B := by positivity
  have hk : (k : ℝ) ≤ B := by exact_mod_cast h
  have hk0 : (0 : ℝ) ≤ k := by positivity
  constructor
  · exact div_le_div_of_nonneg_right (by linarith) hB.le
  · rw [div_le_one hB]
    linarith

/-- The two bounds on the chance of a positive difference sum to 1. -/
theorem gamma_sum (G : ℝ) (hG : 0 < G) : G / (1 + G) + 1 / (1 + G) = 1 := by
  field_simp
  ring

/-- For Gamma from 1 the bounds bracket 1 / 2: 1 / (1 + Gamma) <= 1 / 2 <=
Gamma / (1 + Gamma) < 1. -/
theorem gamma_bracket (G : ℝ) (hG : 1 ≤ G) :
    1 / (1 + G) ≤ 1 / 2 ∧ 1 / 2 ≤ G / (1 + G) ∧ G / (1 + G) < 1 := by
  have h : 0 < 1 + G := by linarith
  refine ⟨?_, ?_, ?_⟩
  · rw [div_le_div_iff₀ h (by norm_num)]
    linarith
  · rw [div_le_div_iff₀ (by norm_num) h]
    linarith
  · rw [div_lt_one h]
    linarith

/-- At Gamma = 1 both bounds are 1 / 2: the test without hidden bias. -/
theorem gamma_one : (1 : ℝ) / (1 + 1) = 1 / 2 := by
  norm_num

/-- The two Walsh positions sum to the number of Walsh averages M. -/
theorem walsh_positions (M G : ℝ) (hG : 0 < G) : M * G / (1 + G) + M / (1 + G) = M := by
  field_simp
  ring

/-- Andresen's differences of shares sum to 0 over the units. -/
theorem share_diff_sum {n : ℕ} (a b : Fin n → ℝ) (c : ℝ) (ha : ∑ i, a i ≠ 0) (hb : ∑ i, b i ≠ 0) :
    ∑ i, c * (b i / ∑ j, b j - a i / ∑ j, a j) = 0 := by
  rw [← Finset.mul_sum, Finset.sum_sub_distrib, ← Finset.sum_div, ← Finset.sum_div, div_self ha,
    div_self hb, sub_self, mul_zero]

/-- Andresen's index S = 1 - F / E lies in [0, 1]. -/
theorem s_index_mem (F E : ℝ) (hE : 0 < E) (h0 : 0 ≤ F) (h1 : F ≤ E) :
    0 ≤ 1 - F / E ∧ 1 - F / E ≤ 1 := by
  have h2 : F / E ≤ 1 := (div_le_one hE).mpr h1
  have h3 : 0 ≤ F / E := by positivity
  constructor <;> linarith

/-- The between-groups sum of squares of two parts of i and k - i values
whose deviations from the overall mean sum to C and -C is
k C^2 / (i (k - i)). -/
theorem split_ss (i k C : ℝ) (hi : 0 < i) (hk : i < k) :
    i * (C / i) ^ 2 + (k - i) * (-C / (k - i)) ^ 2 = k * C ^ 2 / (i * (k - i)) := by
  have h : k - i ≠ 0 := by linarith
  field_simp
  ring

/-- The split statistic is not negative. -/
theorem split_ss_nonneg (i k C : ℝ) (hi : 0 < i) (hk : i < k) : 0 ≤ k * C ^ 2 / (i * (k - i)) := by
  have h : 0 < k - i := by linarith
  have : 0 < k := by linarith
  positivity

/-- The block weights m_b / N of the stratified difference in means sum
to 1. -/
theorem block_weights {B : ℕ} (m : Fin B → ℝ) (h : ∑ b, m b ≠ 0) :
    ∑ b, m b / ∑ c, m c = 1 := by
  rw [← Finset.sum_div, div_self h]

end Crimlab.Resample
