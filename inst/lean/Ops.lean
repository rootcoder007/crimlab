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
    * erlpri(): class waits pw / (D (1 − S_k)(1 − S_(k+1))) are positive,
      do not decrease down the priority order, reduce to the Erlang C wait
      for one class, and conserve work: ∑ λ_k W_k = pw Λ / (D − Λ)
      (pwait_pos, pwait_mono, pwait_one, pwait_cons). ptintv(): the units
      and interval formulas invert each other, the officers per day are the
      PAM form, more units shorten the interval (pi_inv, npp_eq, pi_anti).
      enfal(): largest remainders: the floors of the quotas plus a
      tolerance leave 0..n − 1 hours, giving them out makes the total
      exact, each allocation is within 1 of its quota and keeps its floor
      (lr_left, lr_sum, lr_near, lr_floor).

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

/-! ### erlpri(), ptintv(), enfal() (checked against the code on ops, c78c8dec)

erlpri(): classes k = 0, 1, ... with arrival rates λ_k ≥ 0, D = c μ,
S k = (∑_{j < k} λ_j) / D the load of the classes above k, and
W_k = pw / (D (1 − S k)(1 − S (k + 1))) with pw the Erlang C probability of
the pooled load. ptintv(): PI = M / (N S f) and N = M W / (S f PI 168),
officers per day N 24 / L. enfal(): the hours above the floors, h, split as
q_i = h w_i / ∑ w, rounded down after adding a tolerance ε (10⁻⁹ in the
code), the remaining whole hours to the largest remainders. -/

/-- The load (∑_{j < k} λ_j) / D of the classes ahead of class k. -/
def sload (lam : ℕ → ℝ) (D : ℝ) (k : ℕ) : ℝ := (∑ j ∈ range k, lam j) / D

lemma sload_mono {lam : ℕ → ℝ} {D : ℝ} (hl : ∀ j, 0 ≤ lam j) (hD : 0 < D) {k m : ℕ} (h : k ≤ m) :
    sload lam D k ≤ sload lam D m := by
  unfold sload
  gcongr
  exact fun j _ _ => hl j

/-- erlpri(): the mean wait of class k, pw / (D (1 − S k)(1 − S (k + 1))). -/
def pwait (pw D : ℝ) (lam : ℕ → ℝ) (k : ℕ) : ℝ :=
  pw / (D * (1 - sload lam D k) * (1 - sload lam D (k + 1)))

/-- erlpri(): with K classes of total load below 1 every class's wait is
positive when the pooled waiting probability is. -/
theorem pwait_pos (pw D : ℝ) (lam : ℕ → ℝ) (K : ℕ) (hl : ∀ j, 0 ≤ lam j) (hD : 0 < D)
    (hs : sload lam D K < 1) (hp : 0 < pw) (k : ℕ) (hk : k < K) : 0 < pwait pw D lam k := by
  have h1 := sload_mono hl hD (show k ≤ K by omega)
  have h2 := sload_mono hl hD (show k + 1 ≤ K by omega)
  unfold pwait
  have : 0 < 1 - sload lam D k := by linarith
  have : 0 < 1 - sload lam D (k + 1) := by linarith
  positivity

/-- erlpri(): a lower-priority class (larger k) never waits less than the
class above it. -/
theorem pwait_mono (pw D : ℝ) (lam : ℕ → ℝ) (K : ℕ) (hl : ∀ j, 0 ≤ lam j) (hD : 0 < D)
    (hs : sload lam D K < 1) (hp : 0 ≤ pw) (k : ℕ) (hk : k + 1 < K) :
    pwait pw D lam k ≤ pwait pw D lam (k + 1) := by
  have h0 := sload_mono hl hD (show k ≤ k + 1 by omega)
  have h1 := sload_mono hl hD (show k + 1 ≤ k + 2 by omega)
  have h2 := sload_mono hl hD (show k + 2 ≤ K by omega)
  unfold pwait
  apply div_le_div_of_nonneg_left hp
  · have : 0 < 1 - sload lam D (k + 1 + 1) := by linarith
    have : 0 < 1 - sload lam D (k + 1) := by linarith
    positivity
  · have a : 0 < 1 - sload lam D (k + 1) := by linarith
    have b : 1 - sload lam D (k + 1 + 1) ≤ 1 - sload lam D k := by
      have : sload lam D k ≤ sload lam D (k + 1 + 1) := h0.trans h1
      linarith
    have c : 0 ≤ 1 - sload lam D (k + 1 + 1) := by linarith
    calc D * (1 - sload lam D (k + 1)) * (1 - sload lam D (k + 1 + 1))
        ≤ D * (1 - sload lam D (k + 1)) * (1 - sload lam D k) :=
          mul_le_mul_of_nonneg_left b (by positivity)
      _ = D * (1 - sload lam D k) * (1 - sload lam D (k + 1)) := by ring

/-- erlpri(): with one class the wait is the first-come wait pw / (D − λ)
of Erlang C. -/
theorem pwait_one (pw D : ℝ) (lam : ℕ → ℝ) (hD : 0 < D) (h : lam 0 ≠ D) :
    pwait pw D lam 0 = pw / (D - lam 0) := by
  unfold pwait sload
  have : D - lam 0 ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  simp only [range_zero, sum_empty, zero_div, sub_zero, mul_one, zero_add, range_one, sum_singleton]
  rw [mul_sub, mul_one, mul_div_cancel₀ _ hD.ne']

/-- erlpri(): work conservation. The class waits weighted by the arrival
rates sum to the first-come total: ∑_{k < K} λ_k W_k = pw Λ / (D − Λ), Λ
the total rate, so their average is the Erlang C wait pw / (D − Λ). -/
theorem pwait_cons (pw D : ℝ) (lam : ℕ → ℝ) (K : ℕ) (hl : ∀ j, 0 ≤ lam j) (hD : 0 < D)
    (hs : sload lam D K < 1) :
    ∑ k ∈ range K, lam k * pwait pw D lam k = pw * (∑ j ∈ range K, lam j) / (D - ∑ j ∈ range K, lam j) := by
  -- telescoping: λ_k / (D (1 − S k)(1 − S (k+1))) = 1/(1 − S (k+1)) − 1/(1 − S k)
  have step : ∀ k, k < K → lam k * pwait pw D lam k =
      pw * (1 / (1 - sload lam D (k + 1)) - 1 / (1 - sload lam D k)) := by
    intro k hk
    have h1 := sload_mono hl hD (show k ≤ K by omega)
    have h2 := sload_mono hl hD (show k + 1 ≤ K by omega)
    have a : 1 - sload lam D k ≠ 0 := by linarith
    have b : 1 - sload lam D (k + 1) ≠ 0 := by linarith
    have e : sload lam D (k + 1) = sload lam D k + lam k / D := by
      unfold sload; rw [sum_range_succ, add_div]
    have hl' : lam k = lam k / D * D := (div_mul_cancel₀ _ hD.ne').symm
    unfold pwait
    rw [e] at b ⊢
    set t := lam k / D
    set u := sload lam D k
    rw [hl']
    field_simp
    ring
  rw [sum_congr rfl fun k hk => step k (mem_range.mp hk), ← mul_sum,
    sum_range_sub (fun i => 1 / (1 - sload lam D i)) K]
  have hK : sload lam D K ≠ 1 := hs.ne
  have h0 : sload lam D 0 = 0 := by simp [sload]
  rw [h0]
  unfold sload at hK hs ⊢
  have : D - ∑ j ∈ range K, lam j ≠ 0 := by
    intro h; apply hK; rw [show ∑ j ∈ range K, lam j = D by linarith, div_self hD.ne']
  have : 1 - (∑ j ∈ range K, lam j) / D ≠ 0 := by
    intro h; apply hK; linarith
  field_simp
  ring

/-- ptintv(): the units N = M W / (S f PI 168) computed for the interval
PI = M / (N₀ S f) of N₀ units, with W = 168 hours of cover, are N₀ again. -/
theorem pi_inv (M S f N : ℝ) (hM : M ≠ 0) (hS : S ≠ 0) (hf : f ≠ 0) (hN : N ≠ 0) :
    M * 168 / (S * f * (M / (N * S * f)) * 168) = N := by
  field_simp

/-- ptintv(): the officers per day N 24 / L equal M W / (7 S f L PI), the
form of the PAM worksheet (D.2.14 with f = 1). -/
theorem npp_eq (M W S f PI L : ℝ) (hS : S ≠ 0) (hf : f ≠ 0) (hP : PI ≠ 0) (hL : L ≠ 0) :
    M * W / (S * f * PI * 168) * 24 / L = M * W / (7 * S * f * L * PI) := by
  field_simp
  ring

/-- ptintv(): more units give a shorter patrol interval. -/
theorem pi_anti (M S f N N' : ℝ) (hM : 0 ≤ M) (hS : 0 < S) (hf : 0 < f) (hN : 0 < N) (h : N ≤ N') :
    M / (N' * S * f) ≤ M / (N * S * f) :=
  div_le_div_of_nonneg_left hM (by positivity) (by gcongr)

/-- enfal(): with quotas q_i ≥ 0 summing to h whole hours and a tolerance
ε with n ε < 1, the rounded-down quotas ⌊q_i + ε⌋ sum to at most h and to
more than h − n (n ≥ 1 sites), so the remaining h − ∑ ⌊q_i + ε⌋ hours fit in 0..n − 1. -/
theorem lr_left {n : ℕ} (hn0 : 0 < n) (q : Fin n → ℝ) (h : ℕ) (eps : ℝ) (he : 0 ≤ eps)
    (hn : n * eps < 1) (hq : ∑ i, q i = h) :
    ∑ i, ⌊q i + eps⌋ ≤ h ∧ (h : ℤ) - ∑ i, ⌊q i + eps⌋ < n := by
  have up : ∑ i, (⌊q i + eps⌋ : ℝ) < h + 1 := by
    have : ∑ i, (⌊q i + eps⌋ : ℝ) ≤ ∑ i, (q i + eps) := sum_le_sum fun i _ => Int.floor_le _
    rw [sum_add_distrib, hq, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at this
    linarith
  have lo : (h : ℝ) - n < ∑ i, (⌊q i + eps⌋ : ℝ) := by
    have : ∑ i, (q i + eps - 1) < ∑ i, (⌊q i + eps⌋ : ℝ) :=
      sum_lt_sum_of_nonempty ⟨⟨0, hn0⟩, mem_univ _⟩ fun i _ => Int.sub_one_lt_floor _
    rw [sum_sub_distrib, sum_add_distrib, hq, sum_const, card_univ, Fintype.card_fin,
      nsmul_eq_mul, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at this
    nlinarith
  have up' : ∑ i, ⌊q i + eps⌋ < (h : ℤ) + 1 := by exact_mod_cast up
  have lo' : (h : ℤ) - n < ∑ i, ⌊q i + eps⌋ := by exact_mod_cast lo
  constructor <;> omega

/-- enfal(): giving one more hour to any set A of h − ∑ ⌊q_i + ε⌋ sites
(the largest remainders) makes the whole allocations sum to h. -/
theorem lr_sum {n : ℕ} (b : Fin n → ℤ) (h : ℤ) (A : Finset (Fin n))
    (hA : (A.card : ℤ) = h - ∑ i, b i) : ∑ i, (b i + if i ∈ A then 1 else 0) = h := by
  rw [sum_add_distrib, sum_ite_mem, univ_inter, sum_const, nsmul_eq_mul, mul_one, hA]
  ring

/-- enfal(): each whole allocation ⌊q_i + ε⌋ (+ 1 for a largest remainder)
lies within 1 of the quota: above q_i − 1 and at most q_i + 1 + ε. -/
theorem lr_near (q eps : ℝ) (he : 0 ≤ eps) (a : ℤ) (ha : a = 0 ∨ a = 1) :
    q - 1 < ((⌊q + eps⌋ + a : ℤ) : ℝ) ∧ ((⌊q + eps⌋ + a : ℤ) : ℝ) ≤ q + 1 + eps := by
  have h1 := Int.sub_one_lt_floor (q + eps)
  have h2 := Int.floor_le (q + eps)
  push_cast
  rcases ha with rfl | rfl <;> constructor <;> push_cast <;> linarith

/-- enfal(): a quota from 0 rounds down to an allocation from 0, so every
site keeps at least its floor. -/
theorem lr_floor (q eps : ℝ) (hq : 0 ≤ q) (he : 0 ≤ eps) : 0 ≤ ⌊q + eps⌋ :=
  Int.floor_nonneg.mpr (by linarith)

end Crimlab.Ops
