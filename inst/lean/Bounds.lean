/-
  crimlab: inst/lean/Bounds.lean

  Bounds and credits (mtrbnd(), bandx(), yoypx(), pscred(), co2fp(),
  altz(), benm()).

    * With no assumption the bounds m P + ylo (1 - P) and m P + yhi (1 - P)
      on a mean are in order and (yhi - ylo) (1 - P) apart; monotone
      treatment response replaces ylo by observed means at least ylo for
      the milder sentences, which can only raise the lower bound; the
      effect bounds L(t) - H(t1) and H(t) - L(t1) are in order.
    * The midpoint and the geometric mean of a band [a, b], 0 < a <= b, lie
      in the band, the geometric mean the lower of the two.
    * With pi = x1 / (x1 + x0), 100 (pi / (1 - pi) - 1) is the percent
      change 100 (x1 - x0) / x0: limits for pi give limits for the change.
    * Credit for pre-sentence custody: the time left max(S - r d, 0) lies
      in [0, S], and credit plus time left is at least S.
    * The modelled energy t (P u + M Pm) PUE / 1000 is not negative and
      rises with the utilisation u; the machine curve 0.1 + 0.9 u^3 lies in
      [0.1, 1].
    * A ratio of two balance-sheet items does not depend on the unit of
      account, and the Z-score rises with each of its ratios.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Bounds

/-- The no-assumption bounds are in order and (yhi - ylo) (1 - P) apart. -/
theorem noassump (m P ylo yhi : ℝ) (hP : P ≤ 1) (hy : ylo ≤ yhi) :
    m * P + ylo * (1 - P) ≤ m * P + yhi * (1 - P) ∧
      (m * P + yhi * (1 - P)) - (m * P + ylo * (1 - P)) = (yhi - ylo) * (1 - P) := by
  constructor
  · nlinarith
  · ring

/-- Monotone treatment response can only raise the lower bound: the mean
mb of those given a milder sentence, a share pb, replaces ylo. -/
theorem mtr_tighter (m P mb pb pa ylo : ℝ) (hb : ylo ≤ mb) (hpb : 0 ≤ pb) :
    m * P + ylo * (pb + pa) ≤ mb * pb + m * P + ylo * pa := by
  nlinarith

/-- The bounds on an effect are in order when the bounds on each mean
are. -/
theorem ate_bounds (L H L1 H1 : ℝ) (h : L ≤ H) (h1 : L1 ≤ H1) : L - H1 ≤ H - L1 := by
  linarith

/-- The midpoint and the geometric mean of a band lie in it, the geometric
mean the lower. -/
theorem band_values (a b : ℝ) (ha : 0 < a) (hab : a ≤ b) :
    a ≤ Real.sqrt (a * b) ∧ Real.sqrt (a * b) ≤ (a + b) / 2 ∧ (a + b) / 2 ≤ b := by
  refine ⟨?_, ?_, by linarith⟩
  · apply Real.le_sqrt_of_sq_le
    nlinarith
  · rw [Real.sqrt_le_iff]
    constructor
    · linarith
    · nlinarith [sq_nonneg (a - b)]

/-- The percent change written with the share pi = x1 / (x1 + x0). -/
theorem pct_from_share (x1 x0 : ℝ) (h0 : 0 < x0) (h1 : 0 ≤ x1) :
    100 * (x1 / (x1 + x0) / (1 - x1 / (x1 + x0)) - 1) = 100 * (x1 - x0) / x0 := by
  have hs : 0 < x1 + x0 := by linarith
  have e : 1 - x1 / (x1 + x0) = x0 / (x1 + x0) := by
    field_simp
    ring
  rw [e]
  field_simp

/-- The time left to serve lies in [0, S], and credit plus time left is at
least the sentence. -/
theorem credit_mem (S r d : ℝ) (hS : 0 ≤ S) (hc : 0 ≤ r * d) :
    0 ≤ max (S - r * d) 0 ∧ max (S - r * d) 0 ≤ S ∧ S ≤ r * d + max (S - r * d) 0 := by
  refine ⟨le_max_right _ _, max_le (by linarith) hS, ?_⟩
  linarith [le_max_left (S - r * d) 0]

/-- The modelled energy is not negative. -/
theorem energy_nonneg (t P u M Pm pue : ℝ) (ht : 0 ≤ t) (hP : 0 ≤ P) (hu : 0 ≤ u) (hM : 0 ≤ M)
    (hPm : 0 ≤ Pm) (hpue : 0 ≤ pue) : 0 ≤ t / 1000 * (P * u + M * Pm) * pue := by
  positivity

/-- The modelled energy rises with the utilisation. -/
theorem energy_mono (t P u u' M Pm pue : ℝ) (ht : 0 ≤ t) (hP : 0 ≤ P) (hpue : 0 ≤ pue)
    (h : u ≤ u') : t / 1000 * (P * u + M * Pm) * pue ≤ t / 1000 * (P * u' + M * Pm) * pue := by
  have : P * u ≤ P * u' := mul_le_mul_of_nonneg_left h hP
  have h2 : 0 ≤ t / 1000 := by positivity
  nlinarith [mul_nonneg h2 hpue, mul_nonneg (mul_nonneg h2 hpue) (sub_nonneg.mpr this)]

/-- The machine's power curve 0.1 + 0.9 u^3 lies in [0.1, 1]. -/
theorem util_curve_mem (u : ℝ) (h0 : 0 ≤ u) (h1 : u ≤ 1) :
    (0.1 : ℝ) ≤ 0.1 + 0.9 * u ^ 3 ∧ 0.1 + 0.9 * u ^ 3 ≤ 1 := by
  have a : 0 ≤ u ^ 3 := by positivity
  have b : u ^ 3 ≤ 1 := pow_le_one₀ h0 h1
  constructor <;> linarith

/-- A ratio of two balance-sheet items does not depend on the unit of
account. -/
theorem ratio_units (x ta c : ℝ) (hc : c ≠ 0) : c * x / (c * ta) = x / ta :=
  mul_div_mul_left _ _ hc

/-- The Z-score rises with each ratio: here the first, the others held. -/
theorem altz_mono (x1 x1' x2 x3 x4 x5 : ℝ) (h : x1 ≤ x1') :
    1.2 * x1 + 1.4 * x2 + 3.3 * x3 + 0.6 * x4 + 1.0 * x5 ≤
      1.2 * x1' + 1.4 * x2 + 3.3 * x3 + 0.6 * x4 + 1.0 * x5 := by
  linarith

end Crimlab.Bounds
