/-
  crimlab: inst/lean/Lab.lean

  Laboratory arithmetic (txcal(), lodimp(), mtxrel(), pkconc(), clrilr(),
  preslr(), tpdmc(), tpbhm(), pwrsim()).

    * A calibration line a + b x read backwards, (y - a) / b, returns the
      concentration of a point on the line; with a = ybar - b xbar the
      line passes through the means; the limit of detection k1 s / |b| is
      at most the limit of quantification k2 s / |b| when k1 <= k2.
    * A value below a limit L replaced by L / 2 or L / sqrt(2) stays
      strictly between 0 and L, and L / 2 is the smaller.
    * The reliability base (1 - min(u, cs)) (1 - min(v, cd)) of a specimen
      lies in [0, base] for caps in [0, 1].
    * Bateman's function (exp(-ke s) - exp(-ka s)) / (ka - ke) is not
      negative and is 0 at the time of the dose; an intravenous curve
      D exp(-ke s) / V never exceeds D / V.
    * Centred log-ratios sum to 0 and do not change when the whole
      composition is multiplied by a positive number.
    * A likelihood ratio exp(l1 - l2) is positive and inverts when the two
      hypotheses are exchanged.
    * A stage left with probability a + u per step is occupied 1 / (a + u)
      steps on average (the diagonal of the fundamental matrix), and the
      two ways out have chances a / (a + u) and u / (a + u), summing to 1.
    * A shrinkage factor t / (t + v) lies in [0, 1).
    * Welch's degrees of freedom lie between the smaller of n1 - 1 and
      n0 - 1 and their sum.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Lab

/-- Reading the calibration line backwards returns the concentration. -/
theorem cal_inverse (a b x : ℝ) (hb : b ≠ 0) : (a + b * x - a) / b = x := by
  field_simp
  ring

/-- With a = ybar - b xbar the line passes through the weighted means. -/
theorem cal_through_means (b xbar ybar : ℝ) : (ybar - b * xbar) + b * xbar = ybar := by
  ring

/-- The limit of detection is at most the limit of quantification. -/
theorem lod_le_loq (k1 k2 s b : ℝ) (hk : k1 ≤ k2) (hs : 0 ≤ s) : k1 * s / |b| ≤ k2 * s / |b| :=
  div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right hk hs) (abs_nonneg b)

/-- A value below the limit L imputed as L / 2 or L / sqrt(2) lies strictly
between 0 and L, L / 2 the smaller. -/
theorem lod_imp_mem (L : ℝ) (hL : 0 < L) :
    0 < L / 2 ∧ L / 2 < L / Real.sqrt 2 ∧ L / Real.sqrt 2 < L := by
  have h1 : 1 < Real.sqrt 2 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  have h2 : Real.sqrt 2 < 2 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  have h0 : 0 < Real.sqrt 2 := by linarith
  refine ⟨by positivity, ?_, ?_⟩
  · rw [div_lt_div_iff₀ (by norm_num) h0]
    nlinarith
  · rw [div_lt_iff₀ h0]
    nlinarith

/-- The reliability of a specimen lies between 0 and its base value. -/
theorem rel_mem (base u v cs cd : ℝ) (hb : 0 ≤ base) (hu : 0 ≤ u) (hv : 0 ≤ v) (hcs0 : 0 ≤ cs)
    (hcs : cs ≤ 1) (hcd0 : 0 ≤ cd) (hcd : cd ≤ 1) :
    0 ≤ base * (1 - min u cs) * (1 - min v cd) ∧ base * (1 - min u cs) * (1 - min v cd) ≤ base := by
  have a1 : 0 ≤ 1 - min u cs := by linarith [min_le_right u cs]
  have a2 : 1 - min u cs ≤ 1 := by linarith [le_min hu hcs0]
  have b1 : 0 ≤ 1 - min v cd := by linarith [min_le_right v cd]
  have b2 : 1 - min v cd ≤ 1 := by linarith [le_min hv hcd0]
  constructor
  · positivity
  · nlinarith [mul_nonneg hb a1, mul_nonneg (mul_nonneg hb a1) b1]

/-- Bateman's function is not negative after the dose. -/
theorem bateman_nonneg (ka ke s : ℝ) (hs : 0 ≤ s) (h : ka ≠ ke) :
    0 ≤ (Real.exp (-ke * s) - Real.exp (-ka * s)) / (ka - ke) := by
  rcases lt_or_gt_of_ne h with hlt | hgt
  · apply div_nonneg_of_nonpos
    · have : Real.exp (-ke * s) ≤ Real.exp (-ka * s) := Real.exp_le_exp.mpr (by nlinarith)
      linarith
    · linarith
  · apply div_nonneg
    · have : Real.exp (-ka * s) ≤ Real.exp (-ke * s) := Real.exp_le_exp.mpr (by nlinarith)
      linarith
    · linarith

/-- Bateman's function is 0 at the time of the dose. -/
theorem bateman_zero (ka ke : ℝ) : (Real.exp (-ke * 0) - Real.exp (-ka * 0)) / (ka - ke) = 0 := by
  simp

/-- After an intravenous bolus the concentration never exceeds D / V. -/
theorem iv_le (D V ke s : ℝ) (hD : 0 ≤ D) (hV : 0 < V) (hk : 0 ≤ ke) (hs : 0 ≤ s) :
    D * Real.exp (-ke * s) / V ≤ D / V := by
  apply div_le_div_of_nonneg_right _ hV.le
  have : Real.exp (-ke * s) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith [mul_nonneg hk hs])
  nlinarith

/-- Centred log-ratios sum to 0. -/
theorem clr_sum {d : ℕ} (x : Fin d → ℝ) (hd : 0 < d) :
    ∑ j, (Real.log (x j) - (∑ k, Real.log (x k)) / d) = 0 := by
  have h : (d : ℝ) ≠ 0 := by positivity
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    mul_div_cancel₀ _ h, sub_self]

/-- Centred log-ratios do not change when every part is multiplied by the
same positive number. -/
theorem clr_scale {d : ℕ} (x : Fin d → ℝ) (c : ℝ) (j : Fin d) (hd : 0 < d) (hc : 0 < c)
    (hx : ∀ k, 0 < x k) :
    Real.log (c * x j) - (∑ k, Real.log (c * x k)) / d =
      Real.log (x j) - (∑ k, Real.log (x k)) / d := by
  have h : (d : ℝ) ≠ 0 := by positivity
  have e : ∀ k, Real.log (c * x k) = Real.log c + Real.log (x k) :=
    fun k => Real.log_mul hc.ne' (hx k).ne'
  simp_rw [e, Finset.sum_add_distrib]
  simp
  field_simp
  ring

/-- A likelihood ratio is positive and inverts when the hypotheses are
exchanged. -/
theorem lr_swap (l1 l2 : ℝ) :
    0 < Real.exp (l1 - l2) ∧ Real.exp (l2 - l1) = (Real.exp (l1 - l2))⁻¹ := by
  refine ⟨Real.exp_pos _, ?_⟩
  rw [← Real.exp_neg]
  ring_nf

/-- A stage kept with probability 1 - a - u is occupied 1 / (a + u) steps
on average. -/
theorem stage_time (a u : ℝ) : 1 / (1 - (1 - a - u)) = 1 / (a + u) := by
  ring_nf

/-- The two ways out of a stage have chances that sum to 1. -/
theorem stage_exit (a u : ℝ) (h : a + u ≠ 0) : a / (a + u) + u / (a + u) = 1 := by
  field_simp

/-- A shrinkage factor t / (t + v) with t from 0 and v positive lies in
[0, 1). -/
theorem shrink_mem (t v : ℝ) (ht : 0 ≤ t) (hv : 0 < v) : 0 ≤ t / (t + v) ∧ t / (t + v) < 1 := by
  constructor
  · positivity
  · rw [div_lt_one (by linarith)]
    linarith

/-- Welch's degrees of freedom (a + b)^2 / (a^2 / m + b^2 / k) lie between
the smaller of m and k and their sum. -/
theorem welch_df_mem (a b m k : ℝ) (ha : 0 < a) (hb : 0 < b) (hm : 0 < m) (hk : 0 < k) :
    min m k ≤ (a + b) ^ 2 / (a ^ 2 / m + b ^ 2 / k) ∧
      (a + b) ^ 2 / (a ^ 2 / m + b ^ 2 / k) ≤ m + k := by
  have hden : 0 < a ^ 2 / m + b ^ 2 / k := by positivity
  constructor
  · rw [le_div_iff₀ hden]
    have h1 : min m k * (a ^ 2 / m) ≤ a ^ 2 := by
      rw [← mul_div_assoc, div_le_iff₀ hm]
      nlinarith [min_le_left m k, sq_nonneg a]
    have h2 : min m k * (b ^ 2 / k) ≤ b ^ 2 := by
      rw [← mul_div_assoc, div_le_iff₀ hk]
      nlinarith [min_le_right m k, sq_nonneg b]
    nlinarith [mul_pos ha hb]
  · rw [div_le_iff₀ hden]
    have e : (a ^ 2 / m + b ^ 2 / k) * (m + k) = a ^ 2 + b ^ 2 + a ^ 2 * (k / m) + b ^ 2 * (m / k) := by
      field_simp
      ring
    rw [mul_comm, e]
    have h3 : 2 * a * b ≤ a ^ 2 * (k / m) + b ^ 2 * (m / k) := by
      have hx : 0 < k / m := by positivity
      have e2 : m / k = (k / m)⁻¹ := by rw [inv_div]
      rw [e2]
      have hi : 0 < (k / m)⁻¹ := inv_pos.mpr hx
      have hmul : k / m * (k / m)⁻¹ = 1 := mul_inv_cancel₀ hx.ne'
      nlinarith [sq_nonneg (a * (k / m) - b), mul_pos hx hi, sq_nonneg (a - b * (k / m)⁻¹),
        mul_nonneg hx.le (sq_nonneg (a - b * (k / m)⁻¹))]
    nlinarith
end Crimlab.Lab
