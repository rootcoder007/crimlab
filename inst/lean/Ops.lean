/-
  crimlab: inst/lean/Ops.lean

  Police operations: the queueing formulas of erlq() and erlstf().

    * Erlang B, the loss probability of c servers at offered load a = λ/μ,
      by the recursion of the code, B(0) = 1,
      B(k) = a B(k−1) / (k + a B(k−1)), equals the closed form
      (a^k / k!) / ∑_{j ≤ k} a^j / j! (eb_closed), lies in [0, 1]
      (eb_mem) and does not increase in the number of servers (eb_anti).
    * Erlang C, the probability of waiting, computed as
      C = c B / (c − a (1 − B)), equals the M/M/c waiting probability
      (a^c / c!) (c / (c − a)) / (∑_{k < c} a^k / k! + (a^c / c!) (c / (c − a)))
      for 0 ≤ a < c (ec_closed), lies in [0, 1] (ec_mem) and does not
      increase when a server is added (ec_anti).
    * With a ≥ c the stationary weights (a / c)^k of the states above c do
      not sum, so there is no steady state, and c μ − λ ≤ 0 makes the mean
      wait C / (c μ − λ) meaningless (no_steady, rate_gap).
    * Erlang A (patience): the Laplace-transform factorisation
      ∏ r/(r+θ+u) = ∏ r/(r+θ) · ∏ (r+θ)/(r+θ+u) (lt_split).
    * erlstf(): the upward scan from the first stable c stops at the least
      number of servers from there that meets the target (scan_least); for
      a target that holds for all larger c once it holds (as for P(wait) by
      ec_anti) every larger staffing meets it too (scan_up).
    * srfac(): the relief factor H / A is at least 1, grows as the available
      hours fall, and SRF · cover / L officers cover the post (srf_ge_one,
      srf_mono, srf_post). ptstaf(): the officers are the least whole number
      at least the tolerance-shifted workload (staff_ceil). rotcov(): the
      squads for 24-hour cover times the weekly hours give 168 (rot_week).
      shmin(): coverage summed over a cyclic horizon is L times the shifts,
      hence the lower bounds ⌈∑ d / L⌉ and max d of the bisection, and
      adding shifts never uncovers an hour (cov_total, shift_lb,
      shift_lb_max, cov_mono). howprf(): the hourly rate ratios average to 1
      under the exposure weights (ratio_mean).
    * From the specification, to recheck when the code lands: trfx()
      exposure adds over sections; crtrt()'s critical rate exceeds the
      average and falls with exposure; ebsafe()'s weight lies in (0, 1) and
      its estimate between the count and the prediction.

  Not proved here: that the birth-death chain of Erlang A has the
  stationary law the code computes, and P(T ≤ t, T < τ) = E[e^(−θT) 1(T ≤ t)]
  for exponential patience τ (a statement about random variables).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section
open Finset

namespace Crimlab.Ops

/-- Erlang B by the recursion of erl1(): B(0) = 1, B(k+1) = a B(k) / (k + 1 + a B(k)). -/
def eb (a : ℝ) : ℕ → ℝ
  | 0 => 1
  | k + 1 => a * eb a k / ((k + 1 : ℝ) + a * eb a k)

/-- The term a^k / k! of the truncated exponential series. -/
def et (a : ℝ) (k : ℕ) : ℝ := a ^ k / k.factorial

/-- The truncated exponential series ∑_{j ≤ k} a^j / j!. -/
def es (a : ℝ) (k : ℕ) : ℝ := ∑ j ∈ range (k + 1), et a j

/-- The term a^k / k! is not negative for a from 0. -/
lemma et_nonneg {a : ℝ} (ha : 0 ≤ a) (k : ℕ) : 0 ≤ et a k := by
  unfold et; positivity

/-- a^(k+1) / (k+1)! = a (a^k / k!) / (k + 1). -/
lemma et_succ (a : ℝ) (k : ℕ) : et a (k + 1) = a * et a k / (k + 1) := by
  unfold et
  rw [Nat.factorial_succ, Nat.cast_mul, pow_succ]
  have : (k.factorial : ℝ) ≠ 0 := by positivity
  push_cast
  field_simp

/-- The truncated exponential series is positive for a from 0 (its first term
is 1). -/
lemma es_pos {a : ℝ} (ha : 0 ≤ a) (k : ℕ) : 0 < es a k := by
  have h0 : et a 0 ≤ es a k :=
    single_le_sum (f := et a) (fun j _ => et_nonneg ha j) (by simp : 0 ∈ range (k + 1))
  have : et a 0 = 1 := by simp [et]
  linarith

/-- The truncated exponential series up to k + 1 adds the term a^(k+1) /
(k+1)!. -/
lemma es_succ (a : ℝ) (k : ℕ) : es a (k + 1) = es a k + et a (k + 1) := by
  unfold es; rw [sum_range_succ]

/-- erlq(): the recursion of the code equals the closed form of Erlang B,
(a^k / k!) / ∑_{j ≤ k} a^j / j!, for a ≥ 0. -/
theorem eb_closed {a : ℝ} (ha : 0 ≤ a) (k : ℕ) : eb a k = et a k / es a k := by
  induction k with
  | zero => simp [eb, et, es]
  | succ k ih =>
    have hs := es_pos ha k
    have ht := et_nonneg ha k
    rw [eb, ih, es_succ, et_succ]
    have hk : (0 : ℝ) < k + 1 := by positivity
    field_simp

/-- erlq(): Erlang B lies in [0, 1] for a ≥ 0. -/
theorem eb_mem {a : ℝ} (ha : 0 ≤ a) (k : ℕ) : 0 ≤ eb a k ∧ eb a k ≤ 1 := by
  induction k with
  | zero => simp [eb]
  | succ k ih =>
    obtain ⟨h0, h1⟩ := ih
    have hy : 0 ≤ a * eb a k := mul_nonneg ha h0
    have hd : (0 : ℝ) < k + 1 + a * eb a k := by positivity
    rw [eb]
    exact ⟨div_nonneg hy hd.le, (div_le_one hd).2 (by linarith)⟩

/-- a B(k) ≥ a − (k + 1): the inequality that makes Erlang B decrease in k. -/
lemma eb_gap {a : ℝ} (ha : 0 ≤ a) (k : ℕ) : a - (k + 1) ≤ a * eb a k := by
  induction k with
  | zero => simp [eb]
  | succ k ih =>
    have hb := (eb_mem ha k).1
    have hy : 0 ≤ a * eb a k := mul_nonneg ha hb
    have hd : (0 : ℝ) < k + 1 + a * eb a k := by positivity
    rw [eb, mul_div_assoc', le_div_iff₀ hd]
    push_cast
    rcases le_total (a - (k + 2)) 0 with h | h
    · nlinarith
    · nlinarith

/-- erlq(), erlstf(): Erlang B does not increase when a server is added,
B(k + 1) ≤ B(k), for a ≥ 0. -/
theorem eb_anti {a : ℝ} (ha : 0 ≤ a) (k : ℕ) : eb a (k + 1) ≤ eb a k := by
  have hb := (eb_mem ha k).1
  have hg := eb_gap ha k
  have hd : (0 : ℝ) < k + 1 + a * eb a k := by positivity
  rw [eb, div_le_iff₀ hd]
  nlinarith

/-- Erlang C as the code computes it from Erlang B: c B / (c − a (1 − B)). -/
def ec (a : ℝ) (c : ℕ) : ℝ := c * eb a c / (c - a * (1 - eb a c))

/-- erlq(): for 0 ≤ a < c the code's Erlang C equals the M/M/c waiting
probability (a^c / c!) (c / (c − a)) / (∑_{k < c} a^k / k! + (a^c / c!) (c / (c − a))). -/
theorem ec_closed {a : ℝ} (ha : 0 ≤ a) (m : ℕ) (hac : a < m + 1) :
    ec a (m + 1) = et a (m + 1) * ((m + 1) / (m + 1 - a)) /
      (es a m + et a (m + 1) * ((m + 1) / (m + 1 - a))) := by
  have hs := es_pos ha m
  have ht := et_nonneg ha (m + 1)
  have hca : (0 : ℝ) < m + 1 - a := by linarith
  obtain ⟨b0, b1⟩ := eb_mem ha (m + 1)
  have hd1 : (0 : ℝ) < (m + 1 : ℕ) - a * (1 - eb a (m + 1)) := by push_cast; nlinarith
  have hd2 : 0 < es a m + et a (m + 1) * ((m + 1) / (m + 1 - a)) := by positivity
  unfold ec
  rw [div_eq_div_iff hd1.ne' hd2.ne', eb_closed ha, es_succ]
  have hs1 : 0 < es a m + et a (m + 1) := by linarith
  push_cast
  field_simp
  ring

/-- erlq(): Erlang C lies in [0, 1] for 0 ≤ a < c. -/
theorem ec_mem {a : ℝ} (ha : 0 ≤ a) (c : ℕ) (hac : a < c) : 0 ≤ ec a c ∧ ec a c ≤ 1 := by
  obtain ⟨b0, b1⟩ := eb_mem ha c
  have hd : 0 < (c : ℝ) - a * (1 - eb a c) := by nlinarith
  unfold ec
  refine ⟨div_nonneg (by positivity) hd.le, (div_le_one hd).2 ?_⟩
  nlinarith

/-- erlq(), erlstf(): adding a server does not raise the probability of
waiting: C(c + 1) ≤ C(c) for 0 ≤ a < c. -/
theorem ec_anti {a : ℝ} (ha : 0 ≤ a) (c : ℕ) (hac : a < c) : ec a (c + 1) ≤ ec a c := by
  obtain ⟨b0, b1⟩ := eb_mem ha c
  have hc : (0 : ℝ) < c := lt_of_le_of_lt ha hac
  set B := eb a c with hB
  have hD : (0 : ℝ) < c + 1 + a * B := by positivity
  set B' := a * B / (c + 1 + a * B) with hB'
  have e : B' * (c + 1 + a * B) = a * B := div_mul_cancel₀ _ hD.ne'
  have b1' : B' ≤ 1 := (div_le_one hD).2 (by linarith)
  have hd0 : 0 < (c : ℝ) - a * (1 - B) := by nlinarith
  have hd1 : 0 < (c : ℝ) + 1 - a * (1 - B') := by nlinarith
  have h1 : ec a (c + 1) = ((c : ℝ) + 1) * B' / ((c : ℝ) + 1 - a * (1 - B')) := by
    simp only [ec, eb]
    push_cast
    rfl
  rw [h1, ec, div_le_div_iff₀ hd1 hd0]
  have key : 0 ≤ ((c : ℝ) - a) ^ 2 + c + a * B * (c - a) := by
    have := mul_nonneg (mul_nonneg ha b0) (sub_nonneg.2 hac.le)
    positivity
  refine le_of_mul_le_mul_right ?_ hD
  have eL : ((c : ℝ) + 1) * B' * (c - a * (1 - B)) * (c + 1 + a * B) =
      ((c : ℝ) + 1) * (c - a * (1 - B)) * (a * B) := by
    linear_combination ((c : ℝ) + 1) * (c - a * (1 - B)) * e
  have eR : (c : ℝ) * B * (c + 1 - a * (1 - B')) * (c + 1 + a * B) =
      c * B * ((c + 1 - a) * (c + 1 + a * B) + a * (a * B)) := by
    linear_combination (c : ℝ) * B * a * e
  rw [eL, eR]
  nlinarith [mul_nonneg (mul_nonneg b0 (by positivity : (0 : ℝ) ≤ c + 1)) key]

/-- erlq(): with offered load a ≥ c > 0 the weights (a / c)^k of the
states above c do not sum: the M/M/c queue has no steady state. -/
theorem no_steady {a c : ℝ} (hc : 0 < c) (h : c ≤ a) : ¬ Summable (fun k : ℕ => (a / c) ^ k) := by
  rw [summable_geometric_iff_norm_lt_one, Real.norm_eq_abs, not_lt]
  rw [abs_of_nonneg (div_nonneg (hc.le.trans h) hc.le), le_div_iff₀ hc, one_mul]
  exact h

/-- erlq(): with λ / μ ≥ c and μ > 0 the service capacity c μ does not
exceed the arrival rate, so the mean wait C / (c μ − λ) has no meaning. -/
theorem rate_gap {lam mu c : ℝ} (hmu : 0 < mu) (h : c ≤ lam / mu) : c * mu - lam ≤ 0 := by
  rw [le_div_iff₀ hmu] at h
  linarith

/-- erlq() (Erlang A): the Laplace transform of the phase-type wait
factorises, ∏ r/(r+θ+u) = ∏ r/(r+θ) · ∏ (r+θ)/(r+θ+u), for r + θ ≠ 0. -/
theorem lt_split {n : ℕ} (r : Fin n → ℝ) (th u : ℝ) (h : ∀ i, r i + th ≠ 0) :
    ∏ i, r i / (r i + th + u) = (∏ i, r i / (r i + th)) * ∏ i, (r i + th) / (r i + th + u) := by
  rw [← prod_mul_distrib]
  exact prod_congr rfl fun i _ => by rw [div_mul_div_comm, mul_comm (r i + th), mul_div_mul_right _ _ (h i)]

/-- erlstf(): the upward scan from s that stops at the first c meeting the
target returns the least such c from s on. -/
theorem scan_least (P : ℕ → Prop) (s c : ℕ) (hc : P c)
    (hmin : ∀ j, s ≤ j → j < c → ¬ P j) : P c ∧ ∀ d, s ≤ d → P d → c ≤ d := by
  refine ⟨hc, fun d hd hP => ?_⟩
  by_contra h
  exact hmin d hd (by omega) hP

/-- erlstf(): when the target holds for c + 1 whenever it holds for c (as
P(wait) ≤ target does by ec_anti), every staffing above the scan's result
meets it. -/
theorem scan_up (P : ℕ → Prop) (hP : ∀ c, P c → P (c + 1)) (c : ℕ) (hc : P c) :
    ∀ d, c ≤ d → P d := by
  intro d hd
  induction d, hd using Nat.le_induction with
  | base => exact hc
  | succ d _ ih => exact hP d ih

/-! ### srfac(), ptstaf(), rotcov(), shmin(), howprf() (checked against the code on ops)

srfac(): H = D L hours a post needs a year, A the hours an officer is
available (D L − off, or D aww / 7 − off), SRF = H / A, officers per post
SRF · cover / L. ptstaf(): asgn = work / (plen · days) / share · SRF,
nint = ⌈asgn − 10⁻⁹ max(1, asgn)⌉. rotcov(): weekly hours L · on · 7 / cycle,
squads for 24-hour cover cycle / on · 24 / L. shmin(): coverage of hour h,
∑_{i < L} x_(h − i) on a cyclic horizon, and the lower bound of the
bisection. howprf(): rates x / exposure and their ratio to the overall rate. -/

/-- srfac(): the relief factor H / A is at least 1 when the available hours
A lie in (0, H]. -/
theorem srf_ge_one (H A : ℝ) (hA : 0 < A) (h : A ≤ H) : 1 ≤ H / A := by
  rw [le_div_iff₀ hA]
  linarith

/-- srfac(): fewer available hours (more hours off) never lower the relief
factor. -/
theorem srf_mono (H A A' : ℝ) (hH : 0 ≤ H) (hA' : 0 < A') (h : A' ≤ A) : H / A ≤ H / A' :=
  div_le_div_of_nonneg_left hH hA' h

/-- srfac(): SRF · cover / L officers per post, each available A hours, give
cover · D hours a year: the post is covered cover hours every day. -/
theorem srf_post (D L A cv : ℝ) (hL : L ≠ 0) (hA : A ≠ 0) :
    D * L / A * cv / L * A = cv * D := by
  field_simp

/-- ptstaf(): nint = ⌈y⌉₊, y = asgn − 10⁻⁹ max(1, asgn) the officers the
workload needs less the rounding tolerance, is the least whole number at
least y. Not covered: nint may be below asgn by at most the tolerance (a
product such as 5 × 1.8 that is whole up to rounding is not lifted). -/
theorem staff_ceil (y : ℝ) : y ≤ ⌈y⌉₊ ∧ ∀ N : ℕ, y ≤ N → ⌈y⌉₊ ≤ N :=
  ⟨Nat.le_ceil y, fun _ h => Nat.ceil_le.mpr h⟩

/-- rotcov(): the squads cycle / on · 24 / L of a rotation working L hours
a week on `on` of `cycle` days, each officer working L · on · 7 / cycle hours
a week, give the 168 hours of the week. -/
theorem rot_week (cl on L : ℝ) (hcl : cl ≠ 0) (hon : on ≠ 0) (hL : L ≠ 0) :
    cl / on * 24 / L * (L * on / cl * 7) = 168 := by
  field_simp
  ring

/-- shmin(): on a cyclic horizon of T hours the coverage ∑_{i < L} x_(h − i)
summed over the hours is L times the number of shifts. -/
theorem cov_total {T : ℕ} [NeZero T] (x : ZMod T → ℝ) (L : ℕ) :
    ∑ h, ∑ i ∈ range L, x (h - i) = L * ∑ h, x h := by
  rw [sum_comm]
  have e : ∀ i ∈ range L, ∑ h, x (h - i) = ∑ h, x h := fun i _ =>
    Fintype.sum_equiv (Equiv.subRight (i : ZMod T)) _ _ fun _ => rfl
  rw [sum_congr rfl e, sum_const, card_range, nsmul_eq_mul]

/-- shmin(): any shift counts from 0 that meet the demand d need at least
∑ d / L shifts, the bound ⌈∑ d / L⌉ the bisection starts from. -/
theorem shift_lb {T : ℕ} [NeZero T] (x d : ZMod T → ℝ) (L : ℕ) (hL : 0 < L)
    (hd : ∀ h, d h ≤ ∑ i ∈ range L, x (h - i)) : (∑ h, d h) / L ≤ ∑ h, x h := by
  have hL' : (0 : ℝ) < L := by exact_mod_cast hL
  rw [div_le_iff₀ hL', mul_comm, ← cov_total x L]
  exact sum_le_sum fun h _ => hd h

/-- shmin(): with shifts no longer than the horizon (L ≤ T), each hour's
demand is at most the number of shifts: the bound max d. -/
theorem shift_lb_max {T : ℕ} [NeZero T] (x d : ZMod T → ℝ) (L : ℕ) (hLT : L ≤ T)
    (hx : ∀ s, 0 ≤ x s) (hd : ∀ h, d h ≤ ∑ i ∈ range L, x (h - i)) (h : ZMod T) :
    d h ≤ ∑ s, x s := by
  refine (hd h).trans ?_
  have inj : Set.InjOn (fun i : ℕ => h - (i : ZMod T)) (range L) := by
    intro i hi j hj e
    simp only [coe_range, Set.mem_Iio] at hi hj
    have e' : ((i : ℕ) : ZMod T) = (j : ℕ) := by simpa using e
    rw [ZMod.natCast_eq_natCast_iff'] at e'
    rwa [Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at e'
  rw [← sum_image (f := x) inj]
  exact sum_le_sum_of_subset_of_nonneg (subset_univ _) fun s _ _ => hx s

/-- shmin(): adding shifts never uncovers an hour, so feasibility is
monotone in the total and bisection on the total is exact. -/
theorem cov_mono {T : ℕ} (x x' : ZMod T → ℝ) (L : ℕ) (h : ∀ s, x s ≤ x' s) (t : ZMod T) :
    ∑ i ∈ range L, x (t - i) ≤ ∑ i ∈ range L, x' (t - i) :=
  sum_le_sum fun _ _ => h _

/-- howprf(): the hourly rates x_k / e_k over the overall rate ∑ x / ∑ e
average to 1 when weighted by the exposures e_k. -/
theorem ratio_mean {K : ℕ} (x e : Fin K → ℝ) (he : ∀ k, e k ≠ 0) (hx : ∑ k, x k ≠ 0)
    (hE : ∑ k, e k ≠ 0) : (∑ k, e k * (x k / e k / ((∑ j, x j) / ∑ j, e j))) / ∑ k, e k = 1 := by
  have : ∀ k, e k * (x k / e k / ((∑ j, x j) / ∑ j, e j)) = x k * ((∑ j, e j) / ∑ j, x j) := by
    intro k
    field_simp [he k]
  rw [sum_congr rfl fun k _ => this k, ← sum_mul]
  field_simp

/-! ### From the specification (wops.MAP.md), before the code

The statements below follow the formulas of the specification of trfx(),
crtrt() and ebsafe(); recheck each against the code when the function is
committed, before its rows enter the proof table. -/

/-- trfx(): vehicle-kilometres AADT × length × days add up over sections:
the exposure of a route is the sum of its sections' exposures. -/
theorem vkt_add {n : ℕ} (aadt len : Fin n → ℝ) (days : ℝ) :
    ∑ i, aadt i * len i * days = days * ∑ i, aadt i * len i := by
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by ring

/-- crtrt(): the critical rate R_a + P √(R_a / M) + 1 / (2 M) exceeds the
average rate R_a for P ≥ 0 and exposure M > 0. -/
theorem crit_gt (Ra P M : ℝ) (hP : 0 ≤ P) (hM : 0 < M) :
    Ra < Ra + P * Real.sqrt (Ra / M) + 1 / (2 * M) := by
  have := mul_nonneg hP (Real.sqrt_nonneg (Ra / M))
  have : 0 < 1 / (2 * M) := by positivity
  linarith

/-- crtrt(): more exposure lowers the critical rate towards R_a. -/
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

/-- ebsafe(): the estimate w P + (1 − w) X, w in [0, 1], lies between the
observed count X and the prediction P. -/
theorem eb_between (w P X : ℝ) (h0 : 0 ≤ w) (h1 : w ≤ 1) :
    min X P ≤ w * P + (1 - w) * X ∧ w * P + (1 - w) * X ≤ max X P := by
  constructor
  · have := min_le_left X P; have := min_le_right X P; nlinarith
  · have := le_max_left X P; have := le_max_right X P; nlinarith

/-- ebsafe(): the variance (1 − w) N_EB is not negative for w ≤ 1 and
N_EB ≥ 0. -/
theorem eb_var_nonneg (w N : ℝ) (h1 : w ≤ 1) (hN : 0 ≤ N) : 0 ≤ (1 - w) * N :=
  mul_nonneg (by linarith) hN

end Crimlab.Ops
