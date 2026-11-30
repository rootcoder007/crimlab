/-
  crimlab: inst/lean/Road.lean

  Road-safety functions of the book packages: pexcs(), slwin(), spfprd(),
  cgba(), shfpr(), safbc(), curepl(), ttcpet(), as coded.

    * pexcs(): the beta kernel times the binomial kernel is the beta(a + x,
      b + n − x) kernel (px_post); E[X(X − 1)] = n(n − 1)π² for X binomial,
      so (x² − x)/(n² − n) is unbiased for π² (px_fact).
    * slwin(), spfprd(): v = 1/(1 + kP) is in (0, 1] (eb_v), so the EB
      estimate vP + (1 − v)X lies between P and X (Base.convex_between) and
      (1 − v)E ≥ 0 (eb_var).
    * cgba(): OR_i = xa / (xb · ca/cb) = xa cb / (xb ca) (cg_or); the
      combined log odds ratio is a weighted mean of the site log odds
      ratios, so exp of it lies between the smallest and largest OR_i
      (cg_between).
    * shfpr() .srexact: each step f ↦ (f(s) + f(s − v))/2 keeps the
      generating polynomial's mass 1 (sr_mass) and the symmetry about half
      the total (sr_symm).
    * safbc(): the annuity factor ∑_{t=1..y}(1 + i)^−t = ((1 + i)^y − 1) /
      (i (1 + i)^y) (annuity); ΔB/ΔC > 1 iff NPV_h > NPV_c for ΔC > 0
      (inc_npv).
    * curepl(): s2_j(1 − s2_j/s2_n) lies in [0, s2_j] for 0 ≤ s2_j ≤ s2_n, and
      is 0 at j = n (cu_var).
    * ttcpet(): TET ≤ T·dt and TIT ≤ TET·thr (tet_le, tit_le).

  Not proved here: the beta posterior's normalising constant, the
  intervals of cgba() and slwin(), the Brownian-bridge band of curepl().
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Road

/-- pexcs(): π^(a−1)(1 − π)^(b−1) · π^x (1 − π)^(n−x) is the beta(a + x, b + n − x)
kernel (natural exponents); not the normalising constant. -/
theorem px_post (p : ℝ) (a b x n : ℕ) :
    p ^ a * (1 - p) ^ b * (p ^ x * (1 - p) ^ n) = p ^ (a + x) * (1 - p) ^ (b + n) := by
  ring

/-- pexcs(): for X binomial(m + 2, π), E[X(X − 1)] = (m + 2)(m + 1)π², so
(x² − x)/(n² − n) is unbiased for π² when n ≥ 2; not the method-of-moments
fit of alpha, beta. -/
theorem px_fact (p : ℝ) (m : ℕ) :
    ∑ k ∈ range (m + 3), ((m + 2).choose k : ℝ) * p ^ k * (1 - p) ^ (m + 2 - k) * (k * (k - 1)) =
      (m + 2) * (m + 1) * p ^ 2 := by
  rw [sum_range_succ', sum_range_succ']
  simp only [Nat.cast_zero, zero_mul, mul_zero, add_zero]
  have hc : ∀ k, ((m + 2).choose (k + 2) : ℝ) * ((k + 2 : ℕ) * ((k + 2 : ℕ) - 1 : ℝ)) =
      (m + 2) * (m + 1) * (m.choose k) := by
    intro k
    have h1 := Nat.add_one_mul_choose_eq (m + 1) (k + 1)
    have h2 := Nat.add_one_mul_choose_eq m k
    have hn : (m + 2).choose (k + 2) * (k + 2) * (k + 1) = (m + 2) * (m + 1) * m.choose k := by
      rw [← h1, mul_assoc, ← h2]; ring
    have : ((m + 2).choose (k + 2) : ℝ) * (k + 2) * (k + 1) = (m + 2) * (m + 1) * m.choose k := by
      exact_mod_cast hn
    push_cast; linarith
  have hs : ∀ k ∈ range (m + 1), ((m + 2).choose (k + 1 + 1) : ℝ) * p ^ (k + 1 + 1) *
      (1 - p) ^ (m + 2 - (k + 1 + 1)) * (((k + 1 + 1 : ℕ) : ℝ) * ((k + 1 + 1 : ℕ) - 1)) =
      (m + 2) * (m + 1) * p ^ 2 * ((m.choose k : ℝ) * p ^ k * (1 - p) ^ (m - k)) := by
    intro k _
    have := hc k
    rw [show m + 2 - (k + 1 + 1) = m - k by omega, show k + 1 + 1 = k + 2 by omega, pow_add]
    linear_combination p ^ k * p ^ 2 * (1 - p) ^ (m - k) * this
  rw [sum_congr rfl hs, ← mul_sum]
  have hb := (add_pow p (1 - p) m).symm
  rw [add_sub_cancel, one_pow] at hb
  have h1 : ∑ k ∈ range (m + 1), (m.choose k : ℝ) * p ^ k * (1 - p) ^ (m - k) = 1 :=
    (sum_congr rfl fun k _ => by ring).trans hb
  rw [h1, mul_one]; norm_num

/-- slwin() .slw: v = 1/(1 + kP) with k, P ≥ 0 is in (0, 1], so the EB
estimate vP + (1 − v)X lies between P and X (Base.convex_between); not the
choice of k. -/
theorem eb_v (k P : ℝ) (hk : 0 ≤ k) (hP : 0 ≤ P) : 0 < 1 / (1 + k * P) ∧ 1 / (1 + k * P) ≤ 1 := by
  have : 0 ≤ k * P := mul_nonneg hk hP
  exact ⟨by positivity, by rw [div_le_one (by linarith)]; linarith⟩

/-- slwin(): Var(E) = (1 − v)E ≥ 0 for v ≤ 1 and E ≥ 0; not its accuracy. -/
theorem eb_var (v E : ℝ) (hv : v ≤ 1) (hE : 0 ≤ E) : 0 ≤ (1 - v) * E :=
  mul_nonneg (by linarith) hE

/-- cgba(): with r = ca/cb the odds ratio xa/(xb r) is xa cb/(xb ca) (Hauer
9A.2-9 = 9A.2-10); not the variance s2. -/
theorem cg_or (xa xb ca cb : ℝ) :
    xa / (xb * (ca / cb)) = xa * cb / (xb * ca) := by
  rw [mul_div_assoc', div_div_eq_mul_div]

/-- cgba(): the combined odds ratio exp(∑ w lor / ∑ w), w ≥ 0 with a positive
total, lies between the smallest and largest site odds ratio exp(lor_i);
not the interval. -/
theorem cg_between {n : ℕ} (w l : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i) (hW : 0 < ∑ i, w i)
    (lo hi : ℝ) (hl : ∀ i, lo ≤ l i) (hh : ∀ i, l i ≤ hi) :
    Real.exp lo ≤ Real.exp (Base.wmean w l) ∧ Real.exp (Base.wmean w l) ≤ Real.exp hi :=
  ⟨Real.exp_le_exp.2 (Base.le_wmean w l lo hw hW hl), Real.exp_le_exp.2 (Base.wmean_le w l hi hw hW hh)⟩

/-- shfpr() .srexact: the step f ↦ (f(s) + f(s − v))/2 multiplies the
generating polynomial by (1 + X^v)/2, so the law over all h has mass
∏ (1 + 1)/2 = 1 at X = 1; not the array truncation (none: it has length
∑ h + 1). -/
theorem sr_mass (h : List ℕ) :
    Polynomial.eval 1 (h.map fun v => (Polynomial.C (1 / 2 : ℝ)) * (1 + Polynomial.X ^ v)).prod = 1 := by
  induction h with
  | nil => simp
  | cons v h ih => simp only [List.map_cons, List.prod_cons, Polynomial.eval_mul] at ih ⊢; rw [ih]; simp; norm_num

/-- shfpr() .srexact on ℤ-indexed laws: if f is symmetric about H/2,
f(s) = f(H − s), the step g(s) = (f(s) + f(s − v))/2 is symmetric about
(H + v)/2; by induction the law of ∑ ε_v h_v is symmetric about ∑ h / 2. -/
theorem sr_symm (f : ℤ → ℝ) (H v : ℤ) (hf : ∀ s, f s = f (H - s)) (s : ℤ) :
    (f (H + v - s) + f (H + v - s - v)) / 2 = (f s + f (s - v)) / 2 := by
  have e1 : f (H + v - s) = f (s - v) := by rw [hf (s - v)]; ring_nf
  have e2 : f (H + v - s - v) = f s := by rw [hf s]; ring_nf
  rw [e1, e2, add_comm]

/-- safbc(i ≠ 0): ∑_{t=1..y} (1 + i)^−t = ((1 + i)^y − 1)/(i (1 + i)^y), the
factor applied to the annual benefit, for i ≠ 0, −1; not the i = 0 branch
(factor y, trivially the sum of y ones). -/
theorem annuity (i : ℝ) (hi : i ≠ 0) (h1 : 1 + i ≠ 0) (y : ℕ) :
    ∑ t ∈ range y, ((1 + i) ^ (t + 1))⁻¹ = ((1 + i) ^ y - 1) / (i * (1 + i) ^ y) := by
  induction y with
  | zero => simp
  | succ y ih =>
    rw [sum_range_succ, ih]
    have : (1 + i) ^ y ≠ 0 := pow_ne_zero _ h1
    field_simp; ring

/-- safbc() incremental ranking: for ΔC = C_h − C_c > 0, ΔB/ΔC > 1 iff
NPV_h = B_h − C_h exceeds NPV_c; not the order of the search. -/
theorem inc_npv (bh bc kh kc : ℝ) (hd : 0 < kh - kc) :
    1 < (bh - bc) / (kh - kc) ↔ bc - kc < bh - kh := by
  rw [one_lt_div hd]; constructor <;> intro h <;> linarith

/-- curepl(): for 0 ≤ s2_j ≤ s2_n, s2_n > 0, the band variance s2_j(1 − s2_j/s2_n)
lies in [0, s2_j] and is 0 at j = n (so pmax(·, 0) never bites in exact
arithmetic); not the band's coverage. -/
theorem cu_var (a N : ℝ) (h0 : 0 ≤ a) (h1 : a ≤ N) (hN : 0 < N) :
    0 ≤ a * (1 - a / N) ∧ a * (1 - a / N) ≤ a ∧ N * (1 - N / N) = 0 := by
  have hq : a / N ≤ 1 := by rw [div_le_one hN]; exact h1
  have hq0 : 0 ≤ a / N := div_nonneg h0 hN.le
  refine ⟨mul_nonneg h0 (by linarith), by nlinarith, by rw [div_self hN.ne']; ring⟩

/-- ttcpet(): the time exposed TET = #{t : TTC_t ≤ thr} dt is at most T dt. -/
theorem tet_le {T : ℕ} (tt : Fin T → ℝ) (thr dt : ℝ) (hdt : 0 ≤ dt) :
    ((univ.filter fun t => tt t ≤ thr).card : ℝ) * dt ≤ T * dt := by
  apply mul_le_mul_of_nonneg_right _ hdt
  exact_mod_cast (card_filter_le _ _).trans (by simp)

/-- ttcpet(): with TTC ≥ 0 (gap ≥ 0), TIT = ∑_{TTC ≤ thr} (thr − TTC) dt is at
most TET · thr; not the infinite TTC rows (left out, as in the code). -/
theorem tit_le {T : ℕ} (tt : Fin T → ℝ) (thr dt : ℝ) (hdt : 0 ≤ dt) (h0 : ∀ t, 0 ≤ tt t) :
    (∑ t ∈ univ.filter (fun t => tt t ≤ thr), (thr - tt t)) * dt ≤
      ((univ.filter fun t => tt t ≤ thr).card * dt) * thr := by
  have : ∑ t ∈ univ.filter (fun t => tt t ≤ thr), (thr - tt t) ≤
      ∑ t ∈ univ.filter (fun t => tt t ≤ thr), thr := sum_le_sum fun t _ => by linarith [h0 t]
  rw [sum_const, nsmul_eq_mul] at this
  nlinarith

end Crimlab.Road
