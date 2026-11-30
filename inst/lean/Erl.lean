/-
  crimlab: inst/lean/Erl.lean

  erlcost() (R/erlcost.R; Erlang B and C by .w6erc() in R/mgq.R).

    * With s(m) = m + 1 − a + a B(m) the code's recursion becomes
      s(m + 1) = ((m + 2) s(m) + a) / (s(m) + a), s(0) = 1 (sg_succ), and
      B(m) − B(m + 1) = B(m + 1) s(m) / a (eb_drop); s > 0, so B strictly
      decreases for a > 0 (eb_santi).
    * The invariant a² + (m + 1 − a) a s ≤ (m + 2 + a) s², (a − m) s ≤ a
      holds for every m (sg_inv, an explicit polynomial certificate in
      inv_step) and is exactly the convexity of Erlang B,
      B(m + 1) − B(m + 2) ≤ B(m) − B(m + 1), for every load a > 0 (eb_conv).
    * The mean queue the code computes, L_q = C (a/k) / (1 − a/k) with
      C = B / (1 − (a/k)(1 − B)) (wq, wq_eq), is convex in the servers on the
      stable range k > a (wq_conv): with e = k − a and b = B(k) the second
      difference equals a b N / D with N, D polynomials with positive
      coefficients in a, e, b (lq_core). So the cost k c_s + c_w (L_q + d),
      d = a (L) or 0 (L_q), is convex for c_w ≥ 0 (cost_conv).
    * which.min over the grid ⌊a⌋ + 1, …, c_max returns a grid minimiser;
      when it is below c_max (the code warns otherwise) it is the least cost
      over every stable k (erlcost_glob, from scan_glob). No source is
      needed: the convexity is proved here.
-/
import Ops

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Erl

open Crimlab.Ops

/-- The gap s(m) = m + 1 − a + a B(m); B(m) / B(m + 1) = 1 + s(m) / a. -/
def sg (a : ℝ) (m : ℕ) : ℝ := m + 1 - a + a * eb a m

lemma sg_succ {a : ℝ} (ha : 0 ≤ a) (m : ℕ) :
    sg a (m + 1) = ((m + 2) * sg a m + a) / (sg a m + a) := by
  have hb := (eb_mem ha m).1
  have hd : (0 : ℝ) < m + 1 + a * eb a m := by positivity
  have hd' : sg a m + a = m + 1 + a * eb a m := by unfold sg; ring
  rw [hd', eq_div_iff hd.ne']
  unfold sg; rw [eb]; push_cast
  field_simp
  ring

lemma sg_pos {a : ℝ} (ha : 0 < a) (m : ℕ) : 0 < sg a m := by
  induction m with
  | zero => simp [sg, eb]
  | succ m ih => rw [sg_succ ha.le]; positivity

/-- One step of the invariant, with c = m + 1 and t = ((c + 1) s + a) / (s + a):
the certificate (c+2+a)((c+1)s+a)² − a²(s+a)² − (c+1−a)a((c+1)s+a)(s+a)
= a c h₁ + c (s + a + c s) h₂ + 2 (a + s)² + 2 c s (2 c s + 3 a + 3 s). -/
lemma inv_step {a c s : ℝ} (ha : 0 < a) (hc : 0 ≤ c) (hs : 0 < s)
    (h1 : a ^ 2 + (c - a) * a * s ≤ (c + 1 + a) * s ^ 2) (h2 : (a - c + 1) * s ≤ a) :
    a ^ 2 + (c + 1 - a) * a * (((c + 1) * s + a) / (s + a)) ≤
      (c + 2 + a) * (((c + 1) * s + a) / (s + a)) ^ 2 ∧
    (a - c) * (((c + 1) * s + a) / (s + a)) ≤ a := by
  have hd : 0 < s + a := by linarith
  constructor
  · rw [div_pow, mul_div_assoc', mul_div_assoc', ← sub_nonneg]
    have key : (c + 2 + a) * ((c + 1) * s + a) ^ 2 - a ^ 2 * (s + a) ^ 2
        - (c + 1 - a) * a * ((c + 1) * s + a) * (s + a) =
        a * c * ((c + 1 + a) * s ^ 2 - a ^ 2 - (c - a) * a * s)
        + c * (s + a + c * s) * (a - (a - c + 1) * s)
        + 2 * (a + s) ^ 2 + 2 * c * s * (2 * c * s + 3 * a + 3 * s) := by ring
    have : 0 ≤ (c + 2 + a) * ((c + 1) * s + a) ^ 2 - a ^ 2 * (s + a) ^ 2
        - (c + 1 - a) * a * ((c + 1) * s + a) * (s + a) := by
      rw [key]
      have := mul_nonneg (mul_nonneg ha.le hc) (by linarith : (0:ℝ) ≤ (c + 1 + a) * s ^ 2 - a ^ 2 - (c - a) * a * s)
      have := mul_nonneg (mul_nonneg hc (by positivity : (0:ℝ) ≤ s + a + c * s)) (by linarith : (0:ℝ) ≤ a - (a - c + 1) * s)
      positivity
    have e : (c + 2 + a) * ((c + 1) * s + a) ^ 2 / (s + a) ^ 2 - (a ^ 2 + (c + 1 - a) * a * ((c + 1) * s + a) / (s + a)) =
      ((c + 2 + a) * ((c + 1) * s + a) ^ 2 - a ^ 2 * (s + a) ^ 2
        - (c + 1 - a) * a * ((c + 1) * s + a) * (s + a)) / (s + a) ^ 2 := by field_simp; ring
    rw [e]; positivity
  · rw [mul_div_assoc', div_le_iff₀ hd]; nlinarith

/-- The invariant along the code's recursion: with s = s(m),
a² + (m + 1 − a) a s ≤ (m + 2 + a) s² and (a − m) s ≤ a. -/
lemma sg_inv {a : ℝ} (ha : 0 < a) (m : ℕ) :
    a ^ 2 + ((m : ℝ) + 1 - a) * a * sg a m ≤ ((m : ℝ) + 2 + a) * sg a m ^ 2 ∧
    (a - m) * sg a m ≤ a := by
  induction m with
  | zero => simp [sg, eb]; nlinarith
  | succ m ih =>
    have h := inv_step ha (by positivity : (0 : ℝ) ≤ m + 1) (sg_pos ha m)
      (by convert ih.1 using 2; ring) (by convert ih.2 using 2; ring)
    rw [sg_succ ha.le]; push_cast
    constructor
    · convert h.1 using 3 <;> ring
    · convert h.2 using 3; ring

lemma eb_pos {a : ℝ} (ha : 0 < a) (m : ℕ) : 0 < eb a m := by
  induction m with
  | zero => simp [eb]
  | succ m ih => rw [eb]; positivity

lemma eb_next (a : ℝ) (m : ℕ) : eb a (m + 1) = a * eb a m / (sg a m + a) := by
  rw [eb]; congr 1; unfold sg; ring

/-- B(m) − B(m + 1) = B(m + 1) s(m) / a. -/
lemma eb_drop {a : ℝ} (ha : 0 < a) (m : ℕ) : eb a m - eb a (m + 1) = eb a (m + 1) * (sg a m / a) := by
  have hd : 0 < sg a m + a := by linarith [sg_pos ha m]
  rw [eb_next a]; field_simp; ring

/-- erlcost(), erlq(): Erlang B strictly decreases in the number of servers, a > 0. -/
theorem eb_santi {a : ℝ} (ha : 0 < a) (m : ℕ) : eb a (m + 1) < eb a m := by
  have := eb_drop ha m
  have : 0 < eb a (m + 1) * (sg a m / a) := mul_pos (eb_pos ha _) (div_pos (sg_pos ha m) ha)
  linarith

/-- erlcost(): Erlang B is convex in the number of servers,
B(m + 1) − B(m + 2) ≤ B(m) − B(m + 1), for every offered load a > 0. -/
theorem eb_conv {a : ℝ} (ha : 0 < a) (m : ℕ) :
    eb a (m + 1) - eb a (m + 1 + 1) ≤ eb a m - eb a (m + 1) := by
  have hb := eb_pos ha (m + 1)
  have hI := (sg_inv ha m).1
  have htp := sg_pos ha (m + 1)
  have hsp := sg_pos ha m
  have ht := sg_succ ha.le m
  rw [eb_drop ha m, eb_drop ha (m + 1), eb_next a (m + 1)]
  set s := sg a m
  set t := sg a (m + 1)
  have hts : t * (s + a) = ((m : ℝ) + 2) * s + a := by rw [ht]; field_simp
  have key : t * (a - s) ≤ s * a := by
    have h3 : (t * (a - s)) * (s + a) ≤ (s * a) * (s + a) := by
      have e : (t * (a - s)) * (s + a) = (t * (s + a)) * (a - s) := by ring
      rw [e, hts]; nlinarith [hI]
    exact le_of_mul_le_mul_right h3 (by linarith)
  have e : a * eb a (m + 1) / (t + a) * (t / a) = eb a (m + 1) * (t / (t + a)) := by
    field_simp
  rw [e]
  apply mul_le_mul_of_nonneg_left _ hb.le
  rw [div_le_div_iff₀ (by linarith) ha]
  nlinarith [key]

/-- The core of the convexity of L_q: with e = c − a > 0 and b = B(c) > 0 the three
mean queues are a(a+e)b / (e(e+ab)), a²b / ((e+1)(ab+e+1)) and a³b / ((e+2) Q₂);
their second difference is a b N / D with N a polynomial with positive coefficients. -/
lemma lq_core {a e b : ℝ} (ha : 0 < a) (he : 0 < e) (hb : 0 < b) :
    2 * (a ^ 2 * b / ((e + 1) * (a * b + e + 1))) ≤
      a * (a + e) * b / (e * (e + a * b)) + a ^ 3 * b / ((e + 2) *
        (a ^ 2 * b + a * b * e + 2 * a * b + a * e + 2 * a + e ^ 2 + 3 * e + 2)) := by
  rw [← sub_nonneg]
  have key : a * (a + e) * b / (e * (e + a * b)) + a ^ 3 * b / ((e + 2) *
        (a ^ 2 * b + a * b * e + 2 * a * b + a * e + 2 * a + e ^ 2 + 3 * e + 2)) -
      2 * (a ^ 2 * b / ((e + 1) * (a * b + e + 1))) =
      a * b * (2*a^4*b^2 + 2*a^3*b^2*e + 4*a^3*b^2 + 6*a^3*b*e + 6*a^3*b + a^2*b^2*e^4 + 5*a^2*b^2*e^3 + 8*a^2*b^2*e^2 + 4*a^2*b^2*e + 3*a^2*b*e^3 + 15*a^2*b*e^2 + 22*a^2*b*e + 8*a^2*b + 6*a^2*e^2 + 12*a^2*e + 4*a^2 + 2*a*b*e^5 + 12*a*b*e^4 + 26*a*b*e^3 + 24*a*b*e^2 + 8*a*b*e + 3*a*e^4 + 16*a*e^3 + 29*a*e^2 + 20*a*e + 4*a + e^6 + 7*e^5 + 19*e^4 + 25*e^3 + 16*e^2 + 4*e) / (e * (e + 1) * (e + 2) * (a * b + e) * (a * b + e + 1) *
        (a ^ 2 * b + a * b * e + 2 * a * b + a * e + 2 * a + e ^ 2 + 3 * e + 2)) := by
    field_simp
    ring
  rw [key]
  positivity

/-- .w6erc() of R/mgq.R: Erlang C from Erlang B, B / (1 − (a/k)(1 − B)). -/
def wc (a : ℝ) (k : ℕ) : ℝ := eb a k / (1 - a / k * (1 - eb a k))

/-- erlcost(): the mean queue L_q = C (a/k) / (1 − a/k) as the code computes it. -/
def wq (a : ℝ) (k : ℕ) : ℝ := wc a k * (a / k) / (1 - a / k)

lemma wq_eq {a : ℝ} (ha : 0 < a) {k : ℕ} (hk : a < k) :
    wq a k = a * k * eb a k / ((k - a) * (k - a + a * eb a k)) := by
  have hb := (eb_mem ha.le k).1
  have hk0 : (0 : ℝ) < k := ha.trans hk
  have h1 : 0 < (k : ℝ) - a := by linarith
  have h2 : 0 < (k : ℝ) - a + a * eb a k := by positivity
  have e1 : 1 - a / k * (1 - eb a k) = ((k : ℝ) - a + a * eb a k) / k := by field_simp; ring
  have e2 : 1 - a / (k : ℝ) = ((k : ℝ) - a) / k := by field_simp
  unfold wq wc; rw [e1, e2]
  field_simp

lemma wq_one {a : ℝ} (ha : 0 < a) {c : ℕ} {e : ℝ} (he : 0 < e) (hc : (c : ℝ) = a + e) :
    wq a (c + 1) = a ^ 2 * eb a c / ((e + 1) * (a * eb a c + e + 1)) := by
  have hb := (eb_mem ha.le c).1
  rw [wq_eq ha (by push_cast; linarith), eb_next]
  have hs : sg a c + a = a + e + 1 + a * eb a c := by unfold sg; rw [hc]; ring
  rw [hs]; push_cast; rw [hc]
  have h1 : 0 < a + e + 1 + a * eb a c := by positivity
  have h2 : a + e + 1 - a = e + 1 := by ring
  rw [h2]
  field_simp
  ring

lemma wq_two {a : ℝ} (ha : 0 < a) {c : ℕ} {e : ℝ} (he : 0 < e) (hc : (c : ℝ) = a + e) :
    wq a (c + 2) = a ^ 3 * eb a c / ((e + 2) *
      (a ^ 2 * eb a c + a * eb a c * e + 2 * a * eb a c + a * e + 2 * a + e ^ 2 + 3 * e + 2)) := by
  have hb := (eb_mem ha.le c).1
  change wq a (c + 1 + 1) = _
  rw [wq_eq ha (by push_cast; linarith), eb_next a (c + 1)]
  have hs1 : sg a (c + 1) + a = a + e + 2 + a * eb a (c + 1) := by
    unfold sg; push_cast; rw [hc]; ring
  rw [hs1, eb_next a c]
  have hs : sg a c + a = a + e + 1 + a * eb a c := by unfold sg; rw [hc]; ring
  rw [hs]; push_cast; rw [hc]
  have h1 : 0 < a + e + 1 + a * eb a c := by positivity
  have h2 : a + e + 1 + 1 - a = e + 2 := by ring
  rw [h2]
  field_simp
  ring

/-- erlcost(): the code's mean queue L_q is convex in the number of servers on the
stable range c > a (Dyer and Proll's property, proved here from the recursion). -/
theorem wq_conv {a : ℝ} (ha : 0 < a) {c : ℕ} (hk : a < c) :
    2 * wq a (c + 1) ≤ wq a c + wq a (c + 2) := by
  obtain ⟨e, he, hc⟩ : ∃ e : ℝ, 0 < e ∧ (c : ℝ) = a + e := ⟨c - a, by linarith, by ring⟩
  rw [wq_one ha he hc, wq_two ha he hc, wq_eq ha hk, hc]
  have h : a + e - a = e := by ring
  rw [h]
  exact lq_core ha he (eb_pos ha c)

/-- erlcost(): the expected cost k c_s + c_w (L_q + d); d = a for `on = "l"`
(L = L_q + r), d = 0 for `on = "lq"`. -/
def cost (a cs cw d : ℝ) (k : ℕ) : ℝ := k * cs + cw * (wq a k + d)

theorem cost_conv {a cs cw d : ℝ} (ha : 0 < a) (hw : 0 ≤ cw) {c : ℕ} (hk : a < c) :
    cost a cs cw d (c + 1) - cost a cs cw d c ≤ cost a cs cw d (c + 2) - cost a cs cw d (c + 1) := by
  have := mul_le_mul_of_nonneg_left (wq_conv ha hk) hw
  unfold cost; push_cast; nlinarith

/-- A minimiser k of f over a grid [c₀, c_max] with k < c_max is a minimiser over
every n ≥ c₀ when the increments of f do not decrease from c₀ on. -/
theorem scan_glob (f : ℕ → ℝ) (c0 cmax k : ℕ)
    (hc : ∀ n, c0 ≤ n → f (n + 1) - f n ≤ f (n + 2) - f (n + 1))
    (hk0 : c0 ≤ k) (hkm : k < cmax) (hmin : ∀ j, c0 ≤ j → j ≤ cmax → f k ≤ f j)
    (j : ℕ) (hj : c0 ≤ j) : f k ≤ f j := by
  have hinc : ∀ m, 0 ≤ f (k + m + 1) - f (k + m) := by
    intro m
    induction m with
    | zero => simpa using sub_nonneg.2 (hmin (k + 1) (by omega) (by omega))
    | succ m ih =>
      have := hc (k + m) (by omega)
      rw [show k + (m + 1) = k + m + 1 by ring]; linarith
  rcases le_or_gt j k with h | h
  · exact hmin j hj (by omega)
  · obtain ⟨m, rfl⟩ : ∃ m, j = k + m := ⟨j - k, by omega⟩
    clear h hj
    induction m with
    | zero => simp
    | succ m ih => have := hinc m; rw [show k + (m + 1) = k + m + 1 by ring]; linarith

/-- erlcost(): `which.min` over the grid c₀ = ⌊a⌋ + 1, …, c_max; when the minimiser
is below c_max (the code warns otherwise) it is the least cost over every stable c. -/
theorem erlcost_glob {a cs cw d : ℝ} (ha : 0 < a) (hw : 0 ≤ cw) (cmax k : ℕ)
    (hk0 : ⌊a⌋₊ + 1 ≤ k) (hkm : k < cmax)
    (hmin : ∀ j, ⌊a⌋₊ + 1 ≤ j → j ≤ cmax → cost a cs cw d k ≤ cost a cs cw d j)
    (j : ℕ) (hj : a < j) : cost a cs cw d k ≤ cost a cs cw d j := by
  have hst : ∀ n : ℕ, ⌊a⌋₊ + 1 ≤ n → a < n := fun n hn =>
    (Nat.lt_floor_add_one a).trans_le (by exact_mod_cast hn)
  refine scan_glob _ (⌊a⌋₊ + 1) cmax k (fun n hn => cost_conv ha hw (hst n hn)) hk0 hkm hmin j ?_
  have := Nat.floor_lt' (n := j) (by rintro rfl; norm_num at hj; linarith : j ≠ 0) |>.2 hj
  omega

end Crimlab.Erl
