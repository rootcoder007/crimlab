/-
  crimlab: inst/lean/Fcst.lean

  Demand forecasting and response times: rtpct(), hwfc(), fcacc(), fcroll(),
  as coded.

    * rtpct(): the type-7 percentile of the sorted times x_0 ≤ ... ≤ x_(m−1)
      at position h = (m − 1) p lies in [x_0, x_(m−1)] (q7_range) and does
      not decrease in p (Prim.q7_mono); the share within target k / m lies
      in [0, 1] (Nr3.share_mem).
    * hwfc(), additive form: a constant series c with level c, no trend and
      zero seasonal indices is a fixed point of the update, and the one-step
      fit is c (hw_fixed); the new level is a convex combination of the
      deseasonalised value and the previous level plus trend
      (Base.convex_between);
      the forecast variance s² (1 + ∑_{j < k} ψ_j²) does not decrease in the
      horizon (hv_mono).
    * fcacc(): MASE is unchanged when the series, forecasts and training
      series are rescaled (mase_scale) and is 0 exactly for a perfect
      forecast (mase_zero); the interval score is at least the width
      (iscore_ge); the pinball loss d (τ − 1[d < 0]) is Model.check, not
      negative (Model.check_nonneg), and its sample sum is smallest at an
      empirical τ-quantile q, #{y < q} ≤ τ n ≤ #{y ≤ q}, for any τ (pin_min).
    * fcroll(): every forecast at origin t uses data at times 1..t only and
      is scored at a later time t + k ≤ n (fc_noahead); the origins
      n0, n0 + step, ... strictly increase (fc_orig).

  Not proved here: the binomial coverage of rtpct()'s order-statistic
  interval and its Clopper-Pearson share interval, the parameter search of
  hwfc() and its multiplicative form, and anything about the forecast
  methods' accuracy.
-/
import Mathlib
import Prim
import Model

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section
open Finset

namespace Crimlab.Fcst

open Crimlab.Prim Crimlab.Model

/-- rtpct(): for sorted times x 0 ≤ x 1 ≤ ... the type-7 percentile at a
position h in [0, m − 1] lies between the smallest and the largest time. -/
theorem q7_range (x : ℕ → ℝ) (hx : Monotone x) (m : ℕ) (h : ℝ) (h0 : 0 ≤ h)
    (h1 : h ≤ (m : ℝ) - 1) (hm : 1 ≤ m) : x 0 ≤ q7 x h ∧ q7 x h ≤ x (m - 1) := by
  obtain ⟨a, b⟩ := q7_mem x h hx h0
  refine ⟨(hx (Nat.zero_le _)).trans a, ?_⟩
  have hf : ⌊h⌋₊ ≤ m - 1 := by
    have : (⌊h⌋₊ : ℝ) ≤ (m : ℝ) - 1 := (Nat.floor_le h0).trans h1
    have : (⌊h⌋₊ : ℝ) ≤ ((m - 1 : ℕ) : ℝ) := by push_cast [Nat.cast_sub hm]; linarith
    exact_mod_cast this
  rcases hf.lt_or_eq with hl | he
  · exact b.trans (hx (by omega))
  · -- h = m − 1 exactly: the percentile is x (m − 1)
    have hh : h = ((m - 1 : ℕ) : ℝ) := by
      have := Nat.floor_le h0
      have := Nat.lt_floor_add_one h
      rw [he] at *
      push_cast [Nat.cast_sub hm] at *
      linarith
    rw [hh, q7_int]

/-- hwfc() (additive): with y_t = c, level c, trend 0 and seasonal index 0
the update returns level c, trend 0 and index 0, and the one-step fit
level + trend + index is c: a constant series is reproduced. -/
theorem hw_fixed (c a bt g : ℝ) :
    let l1 := a * (c - 0) + (1 - a) * (c + 0)
    c + 0 + 0 = c ∧ l1 = c ∧ bt * (l1 - c) + (1 - bt) * 0 = 0 ∧ g * (c - l1) + (1 - g) * 0 = 0 := by
  intro l1
  have : l1 = c := by simp only [l1]; ring
  refine ⟨by ring, this, ?_, ?_⟩ <;> rw [this] <;> ring

/-- hwfc() (additive): the k-step forecast variance s² (1 + ∑_{j < k − 1} ψ_(j+1)²)
does not decrease in k for any weights ψ (s² ≥ 0), so the intervals do not
narrow with the horizon. -/
theorem hv_mono (s2 : ℝ) (hs : 0 ≤ s2) (psi : ℕ → ℝ) (k : ℕ) :
    s2 * (1 + ∑ j ∈ range (k - 1), psi (j + 1) ^ 2) ≤ s2 * (1 + ∑ j ∈ range (k + 1 - 1), psi (j + 1) ^ 2) := by
  apply mul_le_mul_of_nonneg_left _ hs
  have := sum_le_sum_of_subset_of_nonneg (range_mono (show k - 1 ≤ k + 1 - 1 by omega))
    (fun j _ _ => sq_nonneg (psi (j + 1)))
  linarith

/-- fcacc(): MASE, mean |y − f| over the mean in-sample seasonal absolute
change, is unchanged when y, f and the training series are multiplied by
the same c ≠ 0. -/
theorem mase_scale {n m : ℕ} (e : Fin n → ℝ) (d : Fin m → ℝ) (c : ℝ) (hc : c ≠ 0) :
    ((∑ i, |c * e i|) / n) / ((∑ j, |c * d j|) / m) = ((∑ i, |e i|) / n) / ((∑ j, |d j|) / m) := by
  simp only [abs_mul, ← mul_sum]
  have : |c| ≠ 0 := abs_ne_zero.mpr hc
  by_cases hn : (n : ℝ) = 0
  · simp [hn]
  by_cases hm : (m : ℝ) = 0
  · simp [hm]
  by_cases hd : ∑ j, |d j| = 0
  · simp [hd]
  field_simp

/-- fcacc(): with a positive scale, MASE is 0 exactly when every forecast
error is 0. -/
theorem mase_zero {n : ℕ} (hn : 0 < n) (e : Fin n → ℝ) (sc : ℝ) (hs : 0 < sc) :
    (∑ i, |e i|) / n / sc = 0 ↔ ∀ i, e i = 0 := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  rw [div_eq_zero_iff, div_eq_zero_iff]
  simp only [hs.ne', hn'.ne', or_false]
  rw [sum_eq_zero_iff_of_nonneg fun i _ => abs_nonneg _]
  simp

/-- fcacc(): the interval score (hi − lo) + 2/a (lo − y) 1[y < lo] + 2/a (y − hi) 1[y > hi]
is at least the width hi − lo for a > 0. -/
theorem iscore_ge (lo hi y a : ℝ) (ha : 0 < a) :
    hi - lo ≤ (hi - lo) + 2 / a * (lo - y) * (if y < lo then 1 else 0) +
      2 / a * (y - hi) * (if hi < y then 1 else 0) := by
  have h2 : 0 < 2 / a := by positivity
  have t1 : 0 ≤ 2 / a * (lo - y) * (if y < lo then 1 else 0) := by
    split_ifs with h
    · have : 0 ≤ lo - y := by linarith
      positivity
    · simp
  have t2 : 0 ≤ 2 / a * (y - hi) * (if hi < y then 1 else 0) := by
    split_ifs with h
    · have : 0 ≤ y - hi := by linarith
      positivity
    · simp
  linarith

lemma sum_ite_card {n : ℕ} (p : Fin n → Prop) [DecidablePred p] (u v : ℝ) :
    ∑ i, (if p i then u else v) = u * (univ.filter p).card + v * (n - (univ.filter p).card) := by
  rw [sum_ite, sum_const, sum_const, nsmul_eq_mul, nsmul_eq_mul]
  have h := card_filter_add_card_filter_not (s := (univ : Finset (Fin n))) p
  rw [card_univ, Fintype.card_fin] at h
  have h' : ((univ.filter p).card : ℝ) + (univ.filter fun i => ¬ p i).card = n := by
    exact_mod_cast h
  rw [show ((univ.filter fun i => ¬ p i).card : ℝ) = n - (univ.filter p).card by linarith]
  ring

/-- fcacc(): the pinball loss summed over a finite sample is smallest at an
empirical τ-quantile: if #{y_i < q} ≤ τ n ≤ #{y_i ≤ q} then
∑ check τ (y_i − q) ≤ ∑ check τ (y_i − q') for every q'. -/
theorem pin_min {n : ℕ} (y : Fin n → ℝ) (tau q q' : ℝ)
    (hlo : ((univ.filter fun i => y i < q).card : ℝ) ≤ tau * n)
    (hhi : tau * n ≤ (univ.filter fun i => y i ≤ q).card) :
    ∑ i, check tau (y i - q) ≤ ∑ i, check tau (y i - q') := by
  simp only [check_eq_max]
  rcases le_total q q' with hq | hq
  · -- q ≤ q': each term rises by at least (q' − q)(1 − τ) or falls by at most (q' − q) τ
    have key : ∀ i, (q' - q) * (if y i ≤ q then 1 - tau else -tau) ≤
        max (tau * (y i - q')) ((tau - 1) * (y i - q')) - max (tau * (y i - q)) ((tau - 1) * (y i - q)) := by
      intro i
      split_ifs with h
      · rw [max_eq_right (by nlinarith), max_eq_right (by nlinarith)]; nlinarith
      · rw [max_eq_left (b := (tau - 1) * (y i - q)) (by nlinarith)]
        nlinarith [le_max_left (tau * (y i - q')) ((tau - 1) * (y i - q'))]
    have hs := sum_le_sum fun i (_ : i ∈ univ) => key i
    rw [← mul_sum, sum_sub_distrib, sum_ite_card] at hs
    nlinarith [mul_nonneg (sub_nonneg.2 hq) (sub_nonneg.2 hhi)]
  · have key : ∀ i, (q - q') * (if y i < q then tau - 1 else tau) ≤
        max (tau * (y i - q')) ((tau - 1) * (y i - q')) - max (tau * (y i - q)) ((tau - 1) * (y i - q)) := by
      intro i
      split_ifs with h
      · rw [max_eq_right (b := (tau - 1) * (y i - q)) (by nlinarith)]
        nlinarith [le_max_right (tau * (y i - q')) ((tau - 1) * (y i - q'))]
      · rw [max_eq_left (by nlinarith), max_eq_left (by nlinarith)]; nlinarith
    have hs := sum_le_sum fun i (_ : i ∈ univ) => key i
    rw [← mul_sum, sum_sub_distrib, sum_ite_card] at hs
    nlinarith [mul_nonneg (sub_nonneg.2 hq) (sub_nonneg.2 hlo)]

/-- fcroll(): at origin t (t < n) a forecast fitted to y_1..y_t is scored at
t + k for 1 ≤ k ≤ min(h, n − t): every fitting time is earlier than the
scored time, which lies in the series (no look-ahead). -/
theorem fc_noahead (n t h : ℕ) (ht : t < n) :
    ∀ i ∈ Icc 1 t, ∀ k ∈ Icc 1 (min h (n - t)), i < t + k ∧ t + k ≤ n := by
  intro i hi k hk
  simp only [mem_Icc] at hi hk
  omega

/-- fcroll(): the origins n0 + j · step, step ≥ 1, strictly increase, so no
(origin, horizon) cell is scored twice. -/
theorem fc_orig (n0 step : ℕ) (hs : 1 ≤ step) : StrictMono fun j : ℕ => n0 + j * step := by
  intro a b h
  have := Nat.mul_lt_mul_of_pos_right h (by omega : 0 < step)
  dsimp only
  omega

end Crimlab.Fcst
