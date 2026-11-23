/-
  crimlab: inst/lean/Place.lean

  Place and time (locqt(), snapln(), sndcmp(), itsreg()).

    * The location quotient (n_ij / n_i) / (n_j / n) exceeds 1 exactly
      when the area's share of the type exceeds the reference share, and
      the reference-share-weighted mean of an area's quotients is 1.
    * Snapping a point to a segment: with d the inner product of p - a and
      b - a and L the squared length of b - a, the squared distance to
      a + s (b - a) is |p - a|^2 - 2 s d + s^2 L; the clamped parameter
      max(0, min(1, d / L)) lies in [0, 1] and minimises it over [0, 1].
    * Classical decomposition: the weights of a centred moving average of
      even length add up to 1; seasonal figures centred on their mean sum
      to 0; the strength max(0, 1 - a / b) lies in [0, 1].
    * Interrupted series: the fitted line less the counterfactual at time
      t after the break is b2 + b3 (t - t0), the level change at the
      break itself; Bartlett weights 1 - l / (L + 1) lie in (0, 1].
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Place

/-- The location quotient exceeds 1 exactly when the area's share of the
type exceeds the reference share. -/
theorem lq_gt_one_iff (nij ni nj nn : ℝ) (hj : 0 < nj) (hn : 0 < nn) :
    1 < nij / ni / (nj / nn) ↔ nj / nn < nij / ni := by
  rw [lt_div_iff₀ (by positivity), one_mul]

/-- The reference-share-weighted mean of an area's location quotients is
1. -/
theorem lq_mean_one {J : ℕ} (nij nj : Fin J → ℝ) (ni nn : ℝ) (hi : ni ≠ 0) (hn : nn ≠ 0)
    (hj : ∀ j, nj j ≠ 0) (hs : ∑ j, nij j = ni) :
    ∑ j, nj j / nn * (nij j / ni / (nj j / nn)) = 1 := by
  have e : ∀ j, nj j / nn * (nij j / ni / (nj j / nn)) = nij j / ni := by
    intro j
    have := hj j
    field_simp
  rw [Finset.sum_congr rfl fun j _ => e j, ← Finset.sum_div, hs, div_self hi]

/-- The clamped projection parameter lies in [0, 1]. -/
theorem snap_mem (d L : ℝ) : 0 ≤ max 0 (min 1 (d / L)) ∧ max 0 (min 1 (d / L)) ≤ 1 :=
  ⟨le_max_left _ _, max_le zero_le_one (min_le_left _ _)⟩

/-- The clamped parameter minimises the squared distance s^2 L - 2 s d
(plus a constant) over the segment. -/
theorem snap_min (d L s : ℝ) (hL : 0 < L) (s0 : 0 ≤ s) (s1 : s ≤ 1) :
    (max 0 (min 1 (d / L))) ^ 2 * L - 2 * max 0 (min 1 (d / L)) * d ≤ s ^ 2 * L - 2 * s * d := by
  have hd : d = d / L * L := by field_simp
  rcases le_total (d / L) 0 with h | h
  · have : max 0 (min 1 (d / L)) = 0 := by
      rw [min_eq_right (by linarith), max_eq_left h]
    rw [this]
    nlinarith [mul_nonneg s0 hL.le, mul_nonneg (mul_nonneg s0 hL.le) (neg_nonneg.mpr h),
      mul_nonneg (mul_nonneg s0 s0) hL.le]
  · rcases le_total (d / L) 1 with h1 | h1
    · have : max 0 (min 1 (d / L)) = d / L := by
        rw [min_eq_right h1, max_eq_right h]
      rw [this]
      nlinarith [mul_nonneg (sq_nonneg (s - d / L)) hL.le]
    · have : max 0 (min 1 (d / L)) = 1 := by
        rw [min_eq_left h1, max_eq_right zero_le_one]
      rw [this]
      nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.mpr s1) hL.le) (sub_nonneg.mpr h1),
        mul_nonneg (mul_nonneg (sub_nonneg.mpr s1) (sub_nonneg.mpr s1)) hL.le]

/-- The weights of a centred moving average of even length p, 1 / (2 p) at
the two ends and 1 / p at the p - 1 points between, add up to 1. -/
theorem ma_weights (p : ℝ) (hp : p ≠ 0) : 2 * (1 / (2 * p)) + (p - 1) * (1 / p) = 1 := by
  field_simp
  ring

/-- Seasonal figures centred on their mean sum to 0. -/
theorem seasonal_sum {S : ℕ} (f : Fin S → ℝ) (hS : 0 < S) : ∑ s, (f s - (∑ u, f u) / S) = 0 := by
  have h : (S : ℝ) ≠ 0 := by positivity
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    mul_div_cancel₀ _ h, sub_self]

/-- The strength max(0, 1 - a / b) of a component lies in [0, 1]. -/
theorem strength_mem (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ max 0 (1 - a / b) ∧ max 0 (1 - a / b) ≤ 1 := by
  refine ⟨le_max_left _ _, max_le zero_le_one ?_⟩
  have : 0 ≤ a / b := by positivity
  linarith

/-- After the break the fitted line less the counterfactual is
b2 + b3 (t - t0). -/
theorem its_effect (b0 b1 b2 b3 t t0 : ℝ) :
    (b0 + b1 * t + b2 * 1 + b3 * ((t - t0) * 1)) - (b0 + b1 * t) = b2 + b3 * (t - t0) := by
  ring

/-- At the break itself the effect is the level change b2. -/
theorem its_level (b2 b3 t0 : ℝ) : b2 + b3 * (t0 - t0) = b2 := by
  ring

/-- Bartlett weights 1 - l / (L + 1) for lags 0 <= l <= L lie in (0, 1]. -/
theorem bartlett_mem (l L : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ L) :
    0 < 1 - l / (L + 1) ∧ 1 - l / (L + 1) ≤ 1 := by
  have hL : 0 < L + 1 := by linarith
  have a : l / (L + 1) < 1 := by
    rw [div_lt_one hL]
    linarith
  have b : 0 ≤ l / (L + 1) := by positivity
  constructor <;> linarith

end Crimlab.Place
