/-
  crimlab: inst/lean/Traf.lean

  Road traffic and safety: trfx(), trfgr(), crtrt(), ebsafe(), as coded.

    * trfx(): vehicle-kilometres AADT × length × days add over sections and
      are linear in AADT (vkt_add, vkt_lin); the design hour volumes
      K/100 · AADT and K/100 · D/100 · AADT lie in [0, AADT] for K, D in
      [0, 100] (dhv_mem); the collision rate n / (years · MVKM) times the
      exposure gives back n (rate_back).
    * trfgr(): on a geometric series a_t = A (1 + g)^t the log-linear
      least-squares slope is log(1 + g), so the growth exp(b) − 1 is g
      exactly (ols_line, log_geom, gr_exact), and so is the compound rate
      (a_n / a_1)^(1 / (t_n − t_1)) − 1 (cagr_exact).
    * crtrt(): the group rate ∑ M R / ∑ M with R = n / M is ∑ n / ∑ M
      (ra_eq); the critical rate R_a + P √(R_a / M) + 1 / (2 M) exceeds R_a
      for P ≥ 0, i.e. level ≥ 1/2 (crit_gt), and falls with the site's
      exposure M (crit_anti).
    * ebsafe(): the weight w = 1 / (1 + k P) lies in (0, 1) (eb_w_mem); the
      estimate w P + (1 − w) X lies between X and P (Base.convex_between), tends to P
      as k → 0 and to X as k → ∞ (eb_lim0, eb_limtop); the variance
      (1 − w) N_EB is not negative (eb_var_nonneg); the yearly form
      N_1 = w P_1 + (1 − w) X / ∑ C, C_n = P_n / P_1, sums to the period
      estimate (eb_year), and its variances scale as r² (eb_vscale).

  Not proved here: the sampling distributions (the t interval of trfgr(),
  the normal quantile P of crtrt(), the before-after interval of ebsafe()).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section
open Finset Filter Topology

namespace Crimlab.Traf

/-- trfx(): vehicle-kilometres AADT × length × days add up over sections:
the exposure of a route is the sum of its sections' exposures. -/
theorem vkt_add {n : ℕ} (aadt len : Fin n → ℝ) (days : ℝ) :
    ∑ i, aadt i * len i * days = days * ∑ i, aadt i * len i := by
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by ring

/-- trfx(): vehicle-kilometres are linear in AADT. -/
theorem vkt_lin (a a' c len days : ℝ) :
    (c * a + a') * len * days = c * (a * len * days) + a' * len * days := by ring

/-- trfx(): the design hour volume K/100 · AADT and the directional one
K/100 · D/100 · AADT lie between 0 and AADT, the directional one below the
two-way one, for K, D in [0, 100]. -/
theorem dhv_mem (aadt K D : ℝ) (ha : 0 ≤ aadt) (k0 : 0 ≤ K) (k1 : K ≤ 100) (d0 : 0 ≤ D)
    (d1 : D ≤ 100) :
    0 ≤ K / 100 * D / 100 * aadt ∧ K / 100 * D / 100 * aadt ≤ K / 100 * aadt ∧
      K / 100 * aadt ≤ aadt := by
  refine ⟨by positivity, ?_, ?_⟩
  · have : K / 100 * D / 100 = K / 100 * (D / 100) := by ring
    rw [this, mul_assoc]
    have h : 0 ≤ K / 100 * aadt := by positivity
    nlinarith
  · nlinarith

/-- trfx(): the rate n / (years · MVKM), MVKM = AADT len days / 10⁶, times
the exposure gives back the n collisions. -/
theorem rate_back (n yrs aadt len days : ℝ) (h : yrs * (aadt * len * days / 1e6) ≠ 0) :
    n / (yrs * (aadt * len * days / 1e6)) * (yrs * (aadt * len * days / 1e6)) = n :=
  div_mul_cancel₀ n h

/-- trfgr(): the least-squares slope of points lying on a line z = α + β t
is β (any years with some spread). -/
theorem ols_line {n : ℕ} (t z : Fin n → ℝ) (al be : ℝ) (hz : ∀ i, z i = al + be * t i)
    (hs : ∑ i, (t i - (∑ j, t j) / n) ^ 2 ≠ 0) :
    (∑ i, (t i - (∑ j, t j) / n) * (z i - (∑ j, z j) / n)) /
      ∑ i, (t i - (∑ j, t j) / n) ^ 2 = be := by
  have hm : (∑ j, z j) / n = al + be * ((∑ j, t j) / n) ∨ n = 0 := by
    rcases Nat.eq_zero_or_pos n with h0 | h0
    · exact Or.inr h0
    · left
      have : (n : ℝ) ≠ 0 := by positivity
      simp only [hz, sum_add_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, ← mul_sum]
      field_simp
  rcases hm with hm | h0
  · rw [div_eq_iff hs]
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by rw [hz i, hm]; ring
  · subst h0; simp at hs

/-- trfgr(): the log of a geometric series A (1 + g)^t is linear in t, with
slope log(1 + g). -/
theorem log_geom (A g t : ℝ) (hA : 0 < A) (hg : -1 < g) :
    Real.log (A * (1 + g) ^ t) = Real.log A + t * Real.log (1 + g) := by
  rw [Real.log_mul hA.ne' (Real.rpow_pos_of_pos (by linarith) t).ne',
    Real.log_rpow (by linarith)]

/-- trfgr(): the growth exp(b) − 1 of the slope b = log(1 + g) is g. -/
theorem gr_exact (g : ℝ) (hg : -1 < g) : Real.exp (Real.log (1 + g)) - 1 = g := by
  rw [Real.exp_log (by linarith)]; ring

/-- trfgr(): the compound growth (a_n / a_1)^(1 / (t_n − t_1)) − 1 of a
geometric series a_t = A (1 + g)^t is g. -/
theorem cagr_exact (A g t1 tn : ℝ) (hA : 0 < A) (hg : -1 < g) (ht : t1 ≠ tn) :
    (A * (1 + g) ^ tn / (A * (1 + g) ^ t1)) ^ (1 / (tn - t1)) - 1 = g := by
  have h1 : (0 : ℝ) < 1 + g := by linarith
  rw [mul_div_mul_left _ _ hA.ne', ← Real.rpow_sub h1, ← Real.rpow_mul h1.le,
    mul_one_div_cancel (sub_ne_zero.mpr (Ne.symm ht)), Real.rpow_one]
  ring

/-- crtrt(): the group rate ∑ M_i R_i / ∑ M_i with R_i = n_i / M_i is
∑ n / ∑ M, the rate the code computes. -/
theorem ra_eq {m : ℕ} (nc M : Fin m → ℝ) (hM : ∀ i, M i ≠ 0) :
    (∑ i, M i * (nc i / M i)) / ∑ i, M i = (∑ i, nc i) / ∑ i, M i := by
  congr 1
  exact sum_congr rfl fun i _ => mul_div_cancel₀ _ (hM i)

/-- crtrt(): the critical rate R_a + P √(R_a / M) + 1 / (2 M) exceeds the
average rate R_a for P ≥ 0 (level at least 1/2) and exposure M > 0. Not
covered: level below 1/2, where P < 0 and the critical rate can fall below
R_a. -/
theorem crit_gt (Ra P M : ℝ) (hP : 0 ≤ P) (hM : 0 < M) :
    Ra < Ra + P * Real.sqrt (Ra / M) + 1 / (2 * M) := by
  have := mul_nonneg hP (Real.sqrt_nonneg (Ra / M))
  have : 0 < 1 / (2 * M) := by positivity
  linarith

/-- crtrt(): at a given group rate, more exposure at a site lowers its
critical rate towards R_a. -/
theorem crit_anti (Ra P M M' : ℝ) (hR : 0 ≤ Ra) (hP : 0 ≤ P) (hM : 0 < M) (h : M ≤ M') :
    Ra + P * Real.sqrt (Ra / M') + 1 / (2 * M') ≤ Ra + P * Real.sqrt (Ra / M) + 1 / (2 * M) := by
  have h1 : Real.sqrt (Ra / M') ≤ Real.sqrt (Ra / M) :=
    Real.sqrt_le_sqrt (div_le_div_of_nonneg_left hR hM h)
  have h2 : 1 / (2 * M') ≤ 1 / (2 * M) := one_div_le_one_div_of_le (by positivity) (by linarith)
  nlinarith

/-- ebsafe(): the weight w = 1 / (1 + k P) of the model prediction lies in
(0, 1) for overdispersion k > 0 and prediction P > 0. -/
theorem eb_w_mem (k P : ℝ) (hk : 0 < k) (hP : 0 < P) : 0 < 1 / (1 + k * P) ∧ 1 / (1 + k * P) < 1 := by
  have : 0 < k * P := mul_pos hk hP
  exact ⟨by positivity, (div_lt_one (by linarith)).2 (by linarith)⟩

/-- ebsafe(): as the overdispersion k falls to 0 the estimate tends to the
prediction P. -/
theorem eb_lim0 (P X : ℝ) :
    Tendsto (fun k : ℝ => 1 / (1 + k * P) * P + (1 - 1 / (1 + k * P)) * X) (𝓝 0) (𝓝 P) := by
  have h : Tendsto (fun k : ℝ => 1 / (1 + k * P)) (𝓝 0) (𝓝 1) := by
    have : Tendsto (fun k : ℝ => 1 + k * P) (𝓝 0) (𝓝 (1 + 0 * P)) :=
      tendsto_const_nhds.add (tendsto_id.mul tendsto_const_nhds)
    simpa using this.inv₀ (by simp)
  have := (h.mul (tendsto_const_nhds (x := P))).add
    (((tendsto_const_nhds (x := (1 : ℝ))).sub h).mul (tendsto_const_nhds (x := X)))
  simpa using this

/-- ebsafe(): as the overdispersion k grows the estimate tends to the
observed count X (P > 0). -/
theorem eb_limtop (P X : ℝ) (hP : 0 < P) :
    Tendsto (fun k : ℝ => 1 / (1 + k * P) * P + (1 - 1 / (1 + k * P)) * X) atTop (𝓝 X) := by
  have h : Tendsto (fun k : ℝ => 1 / (1 + k * P)) atTop (𝓝 0) := by
    have : Tendsto (fun k : ℝ => 1 + k * P) atTop atTop :=
      tendsto_atTop_add_const_left _ _ (tendsto_id.atTop_mul_const hP)
    have := this.inv_tendsto_atTop
    simpa [Pi.inv_def] using this
  have := (h.mul (tendsto_const_nhds (x := P))).add
    (((tendsto_const_nhds (x := (1 : ℝ))).sub h).mul (tendsto_const_nhds (x := X)))
  simpa using this

/-- ebsafe(): the variance (1 − w) N_EB is not negative for w ≤ 1 and
N_EB ≥ 0. -/
theorem eb_var_nonneg (w N : ℝ) (h1 : w ≤ 1) (hN : 0 ≤ N) : 0 ≤ (1 - w) * N :=
  mul_nonneg (by linarith) hN

/-- ebsafe(): the yearly form. With C_n = P_n / P_1 and ∑ C the sum over the
before years, N_1 = w P_1 + (1 − w) X / ∑ C satisfies N_1 ∑ C = w ∑ P + (1 − w) X:
the yearly estimates sum to the period estimate. -/
theorem eb_year {m : ℕ} (Pn : Fin m → ℝ) (P1 w X : ℝ) (h1 : P1 ≠ 0) (hC : ∑ i, Pn i / P1 ≠ 0) :
    (w * P1 + (1 - w) * X / ∑ i, Pn i / P1) * ∑ i, Pn i / P1 = w * ∑ i, Pn i + (1 - w) * X := by
  rw [add_mul, div_mul_cancel₀ _ hC, mul_assoc, mul_sum]
  congr 2
  exact sum_congr rfl fun i _ => mul_div_cancel₀ _ h1

/-- ebsafe(): the variances of the last year and of the before-after
prediction are r² times (1 − w) N_EB, r = C_y / ∑ C or P_after / P_before: the
code's vlast = last (1 − w) C_y / ∑ C and vlam = r N r (1 − w) with last = N r,
lam = r N. -/
theorem eb_vscale (r N w : ℝ) : N * r * (1 - w) * r = r ^ 2 * ((1 - w) * N) ∧
    r * N * r * (1 - w) = r ^ 2 * ((1 - w) * N) := by
  constructor <;> ring

end Crimlab.Traf
