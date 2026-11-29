/-
  crimlab: inst/lean/Ext.lean

  The formulas added to existing functions in 0.1.0, read from the code:
  kmrec() Nelson-Aalen column, fair() false negatives per false positive,
  fairdf() predictive values, synthc(x =) predictor scaling, ulcate()
  pseudo-outcome, rfor() forest mean, and on the F3d branch gtmp()
  relatives and inbreeding, kinidx()/patidx() coancestry theta, dbsrch()
  prior and delta, lnroc() predictive values and deviation from perfect
  performance, rndtst(stat = "ratio") exact McNemar test.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Ext

open Finset

/-- kmrec(): the Kaplan-Meier survival prod (1 - d_j / n_j) is at most
exp(-H) for the Nelson-Aalen cumulative hazard H = sum d_j / n_j the
column `cumhaz` holds (0 <= d_j <= n_j). -/
theorem km_le_na {k : ℕ} (d n : Fin k → ℝ) (hn : ∀ j, 0 < n j)
    (hdn : ∀ j, d j ≤ n j) : ∏ j, (1 - d j / n j) ≤ Real.exp (-∑ j, d j / n j) := by
  rw [← sum_neg_distrib, Real.exp_sum]
  gcongr with j hj
  · intro j _
    have : d j / n j ≤ 1 := (div_le_one (hn j)).2 (hdn j)
    linarith
  · have := Real.add_one_le_exp (-(d j / n j))
    linarith

/-- kmrec(): the Nelson-Aalen hazard does not fall from one event time to
the next. -/
theorem na_mono (h d n : ℝ) (hd : 0 ≤ d) (hn : 0 < n) : h ≤ h + d / n := by
  have := div_nonneg hd hn.le
  linarith

/-- fair(): false negatives per false positive, fn / fp, are the ratio of
the error rates times the ratio of the class sizes. -/
theorem fnfp (fn fp p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) : fn / fp = (fn / p) / (fp / q) * (p / q) := by
  rcases eq_or_ne fp 0 with h | h
  · simp [h]
  · field_simp

/-- fairdf(), lnroc(): a predictive value tp / (tp + fp) of counts lies in
[0, 1]. -/
theorem pv_mem (tp fp : ℝ) (h1 : 0 ≤ tp) (h2 : 0 ≤ fp) (h : 0 < tp + fp) :
    0 ≤ tp / (tp + fp) ∧ tp / (tp + fp) ≤ 1 :=
  ⟨div_nonneg h1 h.le, (div_le_one h).2 (by linarith)⟩

/-- lnroc(prev =): the positive predictive value hr prev / (hr prev +
fa (1 - prev)) and the negative one (1 - fa)(1 - prev) / ((1 - fa)(1 -
prev) + (1 - hr) prev) lie in [0, 1]. -/
theorem ppv_npv_mem (hr fa pv : ℝ) (h0 : 0 ≤ hr) (h1 : hr ≤ 1) (f0 : 0 ≤ fa) (f1 : fa ≤ 1)
    (p0 : 0 ≤ pv) (p1 : pv ≤ 1) (hp : 0 < hr * pv + fa * (1 - pv))
    (hn : 0 < (1 - fa) * (1 - pv) + (1 - hr) * pv) :
    (0 ≤ hr * pv / (hr * pv + fa * (1 - pv)) ∧ hr * pv / (hr * pv + fa * (1 - pv)) ≤ 1) ∧
    (0 ≤ (1 - fa) * (1 - pv) / ((1 - fa) * (1 - pv) + (1 - hr) * pv) ∧
      (1 - fa) * (1 - pv) / ((1 - fa) * (1 - pv) + (1 - hr) * pv) ≤ 1) := by
  have a : 0 ≤ fa * (1 - pv) := mul_nonneg f0 (by linarith)
  have b : 0 ≤ (1 - hr) * pv := mul_nonneg (by linarith) p0
  exact ⟨pv_mem _ _ (mul_nonneg h0 p0) a hp,
    pv_mem _ _ (mul_nonneg (by linarith) (by linarith)) b hn⟩

/-- lnroc(): the deviation from perfect performance 1 - hr + fa lies in
[0, 2] and is 0 only for hr = 1, fa = 0; d-prime is 0 on the chance line. -/
theorem dpp_mem (hr fa : ℝ) (h0 : 0 ≤ hr) (h1 : hr ≤ 1) (f0 : 0 ≤ fa) (f1 : fa ≤ 1) :
    (0 ≤ 1 - hr + fa ∧ 1 - hr + fa ≤ 2) ∧ (1 - hr + fa = 0 ↔ hr = 1 ∧ fa = 0) := by
  refine ⟨⟨by linarith, by linarith⟩, ⟨fun h => ⟨by linarith, by linarith⟩, fun h => by
    rw [h.1, h.2]; ring⟩⟩

/-- synthc(x =): a predictor row with standard deviation s > 0, multiplied
by sqrt(v) / s, has sample variance v. -/
theorem scale_var {n : ℕ} (x : Fin n → ℝ) (m s v : ℝ) (hs : 0 < s) (hv : 0 ≤ v)
    (h : ∑ a, (x a - m) ^ 2 / ((n : ℝ) - 1) = s ^ 2) :
    ∑ a, (x a * (Real.sqrt v / s) - m * (Real.sqrt v / s)) ^ 2 / ((n : ℝ) - 1) = v := by
  have e : ∀ a, (x a * (Real.sqrt v / s) - m * (Real.sqrt v / s)) ^ 2 / ((n : ℝ) - 1) =
      (Real.sqrt v / s) ^ 2 * ((x a - m) ^ 2 / ((n : ℝ) - 1)) := fun a => by ring
  simp_rw [e]
  rw [← mul_sum, h, div_pow, Real.sq_sqrt hv]
  field_simp

/-- ulcate(): under Y = m + tau (D - e) + eps, the pseudo-outcome
(y - m) / (d - e) is tau plus eps / (d - e). -/
theorem u_pseudo (y m d e tau eps : ℝ) (h : d - e ≠ 0) (hy : y = m + tau * (d - e) + eps) :
    (y - m) / (d - e) = tau + eps / (d - e) := by
  rw [hy]; field_simp; ring

/-- dbsrch(prior =, delta =): the posterior 1 / (1 + (1 - delta) m / a) has
odds a / ((1 - delta) m): the prior odds a / (1 - a) times the reported
likelihood ratio (1 - a) / ((1 - delta) m). -/
theorem db_odds (a d m : ℝ) (ha : 0 < a) (ha1 : a < 1) (hd : d < 1) (hm : 0 < m) :
    let p := 1 / (1 + (1 - d) * m / a)
    p / (1 - p) = a / (1 - a) * ((1 - a) / ((1 - d) * m)) := by
  intro p
  have h1 : 0 < 1 - d := by linarith
  have h2 : 0 < (1 - d) * m := mul_pos h1 hm
  have h3 : (1 - a) ≠ 0 := by linarith
  simp only [p]
  field_simp
  ring

/-- dbsrch(): excluding more of the population (larger delta) does not
lower the posterior. -/
theorem db_mono (a m d d' : ℝ) (ha : 0 < a) (hm : 0 ≤ m) (h : d ≤ d') (hd' : d' ≤ 1) :
    1 / (1 + (1 - d) * m / a) ≤ 1 / (1 + (1 - d') * m / a) := by
  have h1 : 0 ≤ (1 - d') * m / a := div_nonneg (mul_nonneg (by linarith) hm) ha.le
  have h2 : (1 - d') * m / a ≤ (1 - d) * m / a :=
    div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right (by linarith) hm) ha.le
  exact one_div_le_one_div_of_le (by linarith) (by linarith)

/-- rndtst(stat = "ratio"): for any probability mass function f on
0..n, P(X >= k) + P(X <= k) = 1 + P(X = k), so the doubled smaller tail
min(1, 2 min(pg, pl)) is a probability. -/
theorem tails {n : ℕ} (f : ℕ → ℝ) (hs : ∑ i ∈ range (n + 1), f i = 1) (k : ℕ) (hk : k ≤ n) :
    ∑ i ∈ (range (n + 1)).filter (fun i => k ≤ i), f i +
      ∑ i ∈ (range (n + 1)).filter (fun i => i ≤ k), f i = 1 + f k := by
  have e : (range (n + 1)).filter (fun i => i ≤ k) =
      insert k ((range (n + 1)).filter fun i => ¬ k ≤ i) := by
    ext i
    simp only [mem_filter, mem_range, mem_insert, not_le]
    constructor
    · intro h; rcases h.2.lt_or_eq with h' | h'
      · right; exact ⟨h.1, h'⟩
      · left; exact h'
    · rintro (h | h)
      · subst h; exact ⟨by omega, le_rfl⟩
      · exact ⟨h.1, h.2.le⟩
  rw [e, sum_insert (by simp), ← hs, ← sum_filter_add_sum_filter_not (range (n + 1)) (fun i => k ≤ i)]
  ring

/-- rndtst(): the two-sided p-value min(1, 2 min(p_≥, p_≤)) lies in [0, 1]. -/
theorem two_sided_mem (pg pl : ℝ) (h0 : 0 ≤ pg) (h1 : 0 ≤ pl) :
    0 ≤ min 1 (2 * min pg pl) ∧ min 1 (2 * min pg pl) ≤ 1 :=
  ⟨le_min zero_le_one (by have := le_min h0 h1; linarith), min_le_left _ _⟩

/-- kinidx(), patidx() with theta: the sampling formula (m theta + (1 -
theta) p) / (1 + (n - 1) theta) is p at theta = 0. -/
theorem samp_zero (m p n : ℝ) : (m * 0 + (1 - 0) * p) / (1 + (n - 1) * 0) = p := by ring

/-- kinidx(), patidx(): over all alleles y, with counts m_y summing to the
n alleles seen and frequencies summing to 1, the sampling probabilities
sum to 1. -/
theorem samp_sum {k : ℕ} (m p : Fin k → ℝ) (n θ : ℝ) (hm : ∑ y, m y = n) (hp : ∑ y, p y = 1)
    (hd : 1 + (n - 1) * θ ≠ 0) : ∑ y, (m y * θ + (1 - θ) * p y) / (1 + (n - 1) * θ) = 1 := by
  rw [← sum_div, sum_add_distrib, ← sum_mul, ← mul_sum, hm, hp, div_eq_one_iff_eq hd]
  ring

/-- gtmp(f =): with inbreeding f the genotype probabilities p_i^2 + f p_i
(1 - p_i) and, for ordered pairs i /= j, p_i p_j (1 - f) (half of
2 p_i p_j (1 - f)) sum to 1. -/
theorem inbred_sum {k : ℕ} (p : Fin k → ℝ) (f : ℝ) (hp : ∑ i, p i = 1) :
    ∑ i, ∑ j, (if i = j then p i ^ 2 + f * p i * (1 - p i) else p i * p j * (1 - f)) = 1 := by
  have inner : ∀ i, ∑ j, (if i = j then p i ^ 2 + f * p i * (1 - p i) else p i * p j * (1 - f)) =
      p i := fun i => by
    rw [← add_sum_erase _ _ (mem_univ i), ite_eq_left rfl]
    have : ∑ j ∈ univ.erase i, (if i = j then p i ^ 2 + f * p i * (1 - p i) else p i * p j * (1 - f)) =
        ∑ j ∈ univ.erase i, p i * p j * (1 - f) :=
      sum_congr rfl fun j hj => ite_eq_right (Ne.symm (ne_of_mem_erase hj))
    rw [this, ← sum_mul, ← mul_sum]
    have hs : ∑ j ∈ univ.erase i, p j = 1 - p i := by
      rw [← hp, ← add_sum_erase _ _ (mem_univ i)]; ring
    rw [hs]; ring
  simp_rw [inner, hp]

/-- gtmp(rel =): the match probability of a relative, k0 P + k1 a + k2,
with IBD probabilities summing to 1 and P <= a <= 1, is at least that of
an unrelated person P. -/
theorem rel_ge (k0 k1 k2 P a : ℝ) (h1 : 0 ≤ k1) (h2 : 0 ≤ k2) (hs : k0 + k1 + k2 = 1)
    (hPa : P ≤ a) (ha : a ≤ 1) : P ≤ k0 * P + k1 * a + k2 := by
  have hP : P ≤ 1 := hPa.trans ha
  nlinarith [mul_le_mul_of_nonneg_left hPa h1, mul_le_mul_of_nonneg_left hP h2]

end Crimlab.Ext
