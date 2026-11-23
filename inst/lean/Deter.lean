/-
  crimlab: inst/lean/Deter.lean

  Deterrence, detection and games (detrsp(), dtrid(), inspg(), insphs(),
  nordet(), colarr()).

    * A level of offending chosen to maximise benefit less p times the
      sanction never carries a larger sanction at a higher certainty p.
    * The log of the expected cost p s exp(-rho c) is log p + log s -
      rho c: linear in the design of dtrid().
    * Replicator steps x + rate x (f - fbar), fbar = sum x f, keep the
      shares summing to 1; the cyclic inspection game has derivatives
      that sum to 0.
    * The imitation probability 1 / (1 + exp(d / K)) lies in (0, 1) and is
      1 / 2 between equal payoffs.
    * Noisy-OR detection 1 - (1 - p)^k lies in [0, 1], is 0 with no
      officer near, p with one, and does not fall with a further officer.
    * Two independent causes have an odds ratio of exactly 1 in the whole
      population: any association among the arrested comes from the
      selection.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Deter

/-- If x is best at certainty p and y is best at a higher certainty q, the
sanction at y is at most the sanction at x. -/
theorem deter_mono (Bx By Sx Sy p q : ℝ) (hpq : p < q) (hx : By - p * Sy ≤ Bx - p * Sx)
    (hy : Bx - q * Sx ≤ By - q * Sy) : Sy ≤ Sx := by
  nlinarith

/-- The log of the expected cost of an offence is linear in log p, log s
and the delay c. -/
theorem log_cost (p s rho c : ℝ) (hp : 0 < p) (hs : 0 < s) :
    Real.log (p * s * Real.exp (-rho * c)) = Real.log p + Real.log s - rho * c := by
  rw [Real.log_mul (by positivity) (Real.exp_pos _).ne', Real.log_mul hp.ne' hs.ne', Real.log_exp]
  ring

/-- A replicator step keeps the shares summing to 1. -/
theorem replicator_sum {k : ℕ} (x f : Fin k → ℝ) (rate : ℝ) (h1 : ∑ i, x i = 1) :
    ∑ i, (x i + rate * (x i * (f i - ∑ j, x j * f j))) = 1 := by
  have e : ∑ i, x i * (f i - ∑ j, x j * f j) = 0 := by
    simp_rw [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, h1, one_mul, sub_self]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, e, h1]
  ring

/-- The derivatives of the cyclic game sum to 0: the total is conserved. -/
theorem cycle_sum (a x1 x2 x3 : ℝ) :
    a * x1 * (x2 - x3) + a * x2 * (x3 - x1) + a * x3 * (x1 - x2) = 0 := by
  ring

/-- The imitation probability lies in (0, 1). -/
theorem fermi_mem (d K : ℝ) : 0 < 1 / (1 + Real.exp (d / K)) ∧ 1 / (1 + Real.exp (d / K)) < 1 := by
  have h := Real.exp_pos (d / K)
  constructor
  · positivity
  · rw [div_lt_one (by linarith)]
    linarith

/-- Between equal payoffs the imitation probability is 1 / 2. -/
theorem fermi_half (K : ℝ) : 1 / (1 + Real.exp (0 / K)) = 1 / 2 := by
  norm_num

/-- Noisy-OR detection lies in [0, 1]. -/
theorem nor_mem (p : ℝ) (k : ℕ) (p0 : 0 ≤ p) (p1 : p ≤ 1) :
    0 ≤ 1 - (1 - p) ^ k ∧ 1 - (1 - p) ^ k ≤ 1 := by
  have h0 : 0 ≤ (1 - p) ^ k := pow_nonneg (by linarith) k
  have h1 : (1 - p) ^ k ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
  constructor <;> linarith

/-- With no officer near nothing is seen; with one, the chance is p. -/
theorem nor_small (p : ℝ) : 1 - (1 - p) ^ 0 = 0 ∧ 1 - (1 - p) ^ 1 = p := by
  constructor <;> ring

/-- A further officer never lowers the chance of being seen. -/
theorem nor_mono (p : ℝ) (k : ℕ) (p0 : 0 ≤ p) (p1 : p ≤ 1) :
    1 - (1 - p) ^ k ≤ 1 - (1 - p) ^ (k + 1) := by
  have h0 : 0 ≤ (1 - p) ^ k := pow_nonneg (by linarith) k
  rw [pow_succ]
  nlinarith

/-- Two independent causes with prevalences a and e have an odds ratio of
1 in the whole population. -/
theorem or_indep (a e : ℝ) (ha0 : 0 < a) (ha1 : a < 1) (he0 : 0 < e) (he1 : e < 1) :
    a * e * ((1 - a) * (1 - e)) / (a * (1 - e) * ((1 - a) * e)) = 1 := by
  have h1 : 1 - a ≠ 0 := by linarith
  have h2 : 1 - e ≠ 0 := by linarith
  field_simp

end Crimlab.Deter
