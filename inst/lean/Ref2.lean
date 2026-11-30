/-
  crimlab: inst/lean/Ref2.lean

  Functions of the refs2 branch: smacf(smooth =) (Groenen, Heiser and
  Meulman 1999), shpfit() (Van Deun and Groenen 2005), losord()
  (Rabinowitz 1976), patidx(mu =) (Buckleton, Bright and Taylor 2016),
  as coded in ~/tmp/rev4/wrefs2 (src/smx.cpp, src/core.cpp, R/losord.R).

    * h_e (hs): |t| ≤ h_e(t) ≤ |t| + e/2 (he_bounds); the tangent line at u
      minorises it, −h_e(t) ≤ −h_e(u) − h_e'(u)(t − u), touching at t = u
      (he_tangent): the linear majoriser of −h_e (eq. 13).
    * h_e² ≤ h_e(u)² + 2 h_e(u) h_e'(u)(t − u) + 2(t − u)² for all u, t (he_sq,
      from he_sq_out, he_sq_in, he_sq_mix); equality at t = u (eq. 14).
    * maj_step: if g ≥ f, g(x) = f(x) and g(y) ≤ g(x) then f(y) ≤ f(x), so
      every majorisation step never raises the loss.
    * shpfit(): the loss ∑ d² − (∑ d)²/n is ∑ (d − mean)² ≥ 0, the least
      squares over the radius at r = mean (sh_loss, Base.mean_minimises).
    * losord(): with ratings = distances to an ideal point, the object
      distance lies between |r_ij − r_ik| and r_ij + r_ik (los_sight); DENSE,
      DISCRIM and ADEQU lie in [0, 1] (los_adequ).
    * patidx(mu =): each mutation term is in [0, μ/2] and the sum of the
      sixteen 0.25-weighted terms is in [0, 2 max(μ, μm)] (pm_bounds).

  Not proved here: the Hölder and dominance majorisers of eqs. 10-12 (rpow
  Hölder bookkeeping), convergence of the algorithms.
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Ref2

/-- smx.cpp hs(): h_e(t) = t²/(2e) + e/2 for |t| < e, else |t|. -/
def hs (e t : ℝ) : ℝ := if |t| < e then t ^ 2 / (2 * e) + e / 2 else |t|

/-- smx.cpp hd(): the slope, t/e inside, sign t outside. -/
def hd (e t : ℝ) : ℝ := if |t| < e then t / e else if 0 < t then 1 else if t < 0 then -1 else 0

/-- smacf(smooth): |t| ≤ h_e(t) ≤ |t| + e/2 for e > 0; not the norm of h_e. -/
theorem he_bounds (e t : ℝ) (he : 0 < e) : |t| ≤ hs e t ∧ hs e t ≤ |t| + e / 2 := by
  by_cases h : |t| < e
  · simp only [hs, h, ite_true]
    rw [← sq_abs t]
    have ha := abs_nonneg t
    have k1 : |t| ^ 2 / (2 * e) + e / 2 - |t| = (|t| - e) ^ 2 / (2 * e) := by field_simp; ring
    have k2 : |t| ^ 2 / (2 * e) ≤ |t| := by rw [div_le_iff₀ (by positivity)]; nlinarith
    have k3 : 0 ≤ (|t| - e) ^ 2 / (2 * e) := by positivity
    constructor <;> linarith
  · simp only [hs, h, ite_false]; constructor <;> linarith

/-- smacf(smooth), eq. 13: the tangent of the convex h_e at u minorises it,
h_e(u) + h_e'(u)(t − u) ≤ h_e(t), with equality at t = u (so −h_e(t) ≤
−t h_e'(u) + c is a linear majoriser touching at u); e > 0. -/
theorem he_tangent (e u t : ℝ) (he : 0 < e) : hs e u + hd e u * (t - u) ≤ hs e t := by
  have hb := he_bounds e t he
  by_cases hu : |u| < e
  · simp only [hs, hd, hu, ite_true]
    by_cases ht : |t| < e
    · simp only [ht, ite_true]
      have k : t ^ 2 / (2 * e) + e / 2 - (u ^ 2 / (2 * e) + e / 2 + u / e * (t - u)) =
          (t - u) ^ 2 / (2 * e) := by field_simp; ring
      have : 0 ≤ (t - u) ^ 2 / (2 * e) := by positivity
      linarith
    · simp only [ht, ite_false]
      rw [not_lt] at ht
      have h1 : u * t ≤ |u| * |t| := by rw [← abs_mul]; exact le_abs_self _
      have h2 : 0 ≤ (e - |u|) * (2 * |t| - e - |u|) := mul_nonneg (by linarith) (by linarith)
      have h3 : u ^ 2 = |u| ^ 2 := (sq_abs u).symm
      rw [show u ^ 2 / (2 * e) + e / 2 + u / e * (t - u) = (e ^ 2 + 2 * u * t - u ^ 2) / (2 * e) by
        field_simp; ring, div_le_iff₀ (by positivity)]
      nlinarith
  · have hu' : e ≤ |u| := not_lt.1 hu
    have hlt := le_abs_self t
    have hlt' := neg_abs_le t
    rcases lt_or_gt_of_ne (show u ≠ 0 by intro h0; rw [h0, abs_zero] at hu'; linarith) with hn | hp
    · have e1 : hs e u = |u| := by simp only [hs, hu, ite_false]
      have e2 : hd e u = -1 := by simp only [hd, hu, ite_false, not_lt.2 hn.le, hn, ite_true]
      rw [e1, e2, abs_of_neg hn]; linarith [hb.1]
    · have e1 : hs e u = |u| := by simp only [hs, hu, ite_false]
      have e2 : hd e u = 1 := by simp only [hd, hu, ite_false, hp, ite_true]
      rw [e1, e2, abs_of_pos hp]; linarith [hb.1]

/-- smacf(smooth), eq. 14 for |u| ≥ e: h_e(t)² ≤ h_e(u)² + 2 h_e(u) h_e'(u)(t − u) + 2(t − u)²
(the quadratic majoriser of h_e² with coefficient 2), equality at t = u. -/
theorem he_sq_out (e u t : ℝ) (he : 0 < e) (hu : e ≤ |u|) :
    hs e t ^ 2 ≤ hs e u ^ 2 + 2 * hs e u * hd e u * (t - u) + 2 * (t - u) ^ 2 := by
  have hu0 : u ≠ 0 := by intro h0; rw [h0, abs_zero] at hu; linarith
  have hnot : ¬ |u| < e := not_lt.2 hu
  have key : hs e u ^ 2 + 2 * hs e u * hd e u * (t - u) + 2 * (t - u) ^ 2 = t ^ 2 + (t - u) ^ 2 := by
    have e1 : hs e u = |u| := by simp only [hs, hnot, ite_false]
    rcases lt_or_gt_of_ne hu0 with hn | hp
    · have e2 : hd e u = -1 := by simp only [hd, hnot, ite_false, not_lt.2 hn.le, hn, ite_true]
      rw [e1, e2, abs_of_neg hn]; ring
    · have e2 : hd e u = 1 := by simp only [hd, hnot, ite_false, hp, ite_true]
      rw [e1, e2, abs_of_pos hp]; ring
  rw [key]
  by_cases ht : |t| < e
  · simp only [hs, ht, ite_true]
    have ha := abs_nonneg t
    have hd1 : e - |t| ≤ |t - u| := by
      have := abs_sub_abs_le_abs_sub u t; rw [abs_sub_comm] at this; linarith
    have hd2 : (e - |t|) ^ 2 ≤ (t - u) ^ 2 := by
      rw [← sq_abs (t - u)]; exact pow_le_pow_left₀ (by linarith) hd1 2
    rw [← sq_abs t]
    have k : (|t| ^ 2 / (2 * e) + e / 2) ^ 2 = (|t| ^ 2 + e ^ 2) ^ 2 / (4 * e ^ 2) := by field_simp; ring
    have k2 : (|t| ^ 2 + e ^ 2) ^ 2 / (4 * e ^ 2) ≤ |t| ^ 2 + (e - |t|) ^ 2 := by
      rw [div_le_iff₀ (by positivity)]
      nlinarith [mul_nonneg (pow_nonneg (by linarith : (0 : ℝ) ≤ e - |t|) 3) (by linarith : (0 : ℝ) ≤ |t| + 3 * e)]
    linarith
  · simp only [hs, ht, ite_false]; rw [sq_abs]; nlinarith [sq_nonneg (t - u)]

/-- smacf(smooth), eq. 14 with |u|, |t| < e: the same bound; the gap is
(t − u)²(6e² − t² − 2tu − 3u²)/(4e²) ≥ 0. -/
theorem he_sq_in (e u t : ℝ) (he : 0 < e) (hu : |u| < e) (ht : |t| < e) :
    hs e t ^ 2 ≤ hs e u ^ 2 + 2 * hs e u * hd e u * (t - u) + 2 * (t - u) ^ 2 := by
  simp only [hs, hd, hu, ht, ite_true]
  have k : (u ^ 2 / (2 * e) + e / 2) ^ 2 + 2 * (u ^ 2 / (2 * e) + e / 2) * (u / e) * (t - u) +
      2 * (t - u) ^ 2 - (t ^ 2 / (2 * e) + e / 2) ^ 2 =
      (t - u) ^ 2 * (6 * e ^ 2 - t ^ 2 - 2 * t * u - 3 * u ^ 2) / (4 * e ^ 2) := by
    field_simp; ring
  have ht2 : t ^ 2 < e ^ 2 := by rw [← sq_abs t]; exact pow_lt_pow_left₀ ht (abs_nonneg t) two_ne_zero
  have hu2 : u ^ 2 < e ^ 2 := by rw [← sq_abs u]; exact pow_lt_pow_left₀ hu (abs_nonneg u) two_ne_zero
  have hq : 0 ≤ 6 * e ^ 2 - t ^ 2 - 2 * t * u - 3 * u ^ 2 := by nlinarith [sq_nonneg (t - u)]
  have : 0 ≤ (t - u) ^ 2 * (6 * e ^ 2 - t ^ 2 - 2 * t * u - 3 * u ^ 2) / (4 * e ^ 2) := by positivity
  linarith

/-- Majorisation (smacf, shpfit): if g ≥ f everywhere, g touches f at x and
the step y does not raise g, then f(y) ≤ f(x): the sandwich f(y) ≤ g(y) ≤
g(x) = f(x) (Van Deun and Groenen eq. 5). -/
theorem maj_step {α : Type*} (f g : α → ℝ) (x y : α) (hg : ∀ z, f z ≤ g z) (hx : g x = f x)
    (hy : g y ≤ g x) : f y ≤ f x := by
  linarith [hg y]

/-- smacf(smooth), eq. 14 with |u| < e ≤ |t|: the gap is
(t − (3ue² − u³)/(2e²))² + (e² − u²)³/(4e⁴) > 0. -/
theorem he_sq_mix (e u t : ℝ) (he : 0 < e) (hu : |u| < e) (ht : e ≤ |t|) :
    hs e t ^ 2 ≤ hs e u ^ 2 + 2 * hs e u * hd e u * (t - u) + 2 * (t - u) ^ 2 := by
  simp only [hs, hd, hu, not_lt.2 ht, ite_true, ite_false]
  rw [sq_abs]
  have k : (u ^ 2 / (2 * e) + e / 2) ^ 2 + 2 * (u ^ 2 / (2 * e) + e / 2) * (u / e) * (t - u) +
      2 * (t - u) ^ 2 - t ^ 2 =
      (t - (3 * u * e ^ 2 - u ^ 3) / (2 * e ^ 2)) ^ 2 + (e ^ 2 - u ^ 2) ^ 3 / (4 * e ^ 4) := by
    field_simp; ring
  have hu2 : u ^ 2 < e ^ 2 := by rw [← sq_abs u]; exact pow_lt_pow_left₀ hu (abs_nonneg u) two_ne_zero
  have : 0 ≤ (e ^ 2 - u ^ 2) ^ 3 / (4 * e ^ 4) := div_nonneg (pow_nonneg (by linarith) 3) (by positivity)
  nlinarith [sq_nonneg (t - (3 * u * e ^ 2 - u ^ 3) / (2 * e ^ 2))]

/-- smacf(smooth), eq. 14 in full: for e > 0 and all u, t,
h_e(t)² ≤ h_e(u)² + 2 h_e(u) h_e'(u)(t − u) + 2(t − u)², equality at t = u. -/
theorem he_sq (e u t : ℝ) (he : 0 < e) :
    hs e t ^ 2 ≤ hs e u ^ 2 + 2 * hs e u * hd e u * (t - u) + 2 * (t - u) ^ 2 := by
  by_cases hu : |u| < e
  · by_cases ht : |t| < e
    · exact he_sq_in e u t he hu ht
    · exact he_sq_mix e u t he hu (not_lt.1 ht)
  · exact he_sq_out e u t he (not_lt.1 hu)

/-- shpfit() loss: ∑ d² − (∑ d)²/n = ∑ (d − mean)² ≥ 0, the least squares over
the radius attained at r = mean d (Base.mean_minimises); not the centre,
rotation or weights. -/
theorem sh_loss {n : ℕ} (hn : 0 < n) (d : Fin n → ℝ) :
    ∑ i, d i ^ 2 - (∑ i, d i) ^ 2 / n = ∑ i, (d i - (∑ j, d j) / n) ^ 2 ∧
      0 ≤ ∑ i, d i ^ 2 - (∑ i, d i) ^ 2 / n := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  have e : ∑ i, (d i - (∑ j, d j) / n) ^ 2 = ∑ i, d i ^ 2 - (∑ i, d i) ^ 2 / n := by
    simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, card_univ, Fintype.card_fin,
      nsmul_eq_mul, ← sum_mul, ← mul_sum]
    field_simp; ring
  exact ⟨e.symm, e ▸ sum_nonneg fun i _ => sq_nonneg _⟩

/-- losord() line of sight: if the ratings are distances r_j = dist(x, y_j)
from an ideal point x, the object distance dist(y_j, y_k) lies between
d* = |r_j − r_k| and s* = r_j + r_k (Rabinowitz 1976), for every
individual; not the choice of the row g. -/
theorem los_sight {α : Type*} [PseudoMetricSpace α] (x yj yk : α) :
    |dist x yj - dist x yk| ≤ dist yj yk ∧ dist yj yk ≤ dist x yj + dist x yk := by
  have h1 := dist_triangle x yk yj
  have h2 := dist_triangle x yj yk
  rw [dist_comm yk yj] at h1
  refine ⟨abs_sub_le_iff.2 ⟨by linarith, by linarith⟩, ?_⟩
  calc dist yj yk ≤ dist yj x + dist x yk := dist_triangle _ _ _
      _ = dist x yj + dist x yk := by rw [dist_comm yj]

/-- losord() (smx.cpp): with 1 ≤ k ≤ M distinct values among M ≥ 2 pairs, a
0-based row g ≤ p − 1 (p ≥ 2) and EXPO ≥ 0, DISCRIM = (k − 1)/(M − 1),
DENSE = (p − 1 − g)/(p − 1) and ADEQU = DISCRIM · DENSE^EXPO lie in [0, 1]. -/
theorem los_adequ (k M g p : ℕ) (ex : ℝ) (hk : 1 ≤ k) (hkM : k ≤ M) (hM : 2 ≤ M) (hg : g + 1 ≤ p)
    (hp : 2 ≤ p) (hex : 0 ≤ ex) :
    0 ≤ ((k : ℝ) - 1) / (M - 1) * (((p : ℝ) - 1 - g) / (p - 1)) ^ ex ∧
      ((k : ℝ) - 1) / (M - 1) * (((p : ℝ) - 1 - g) / (p - 1)) ^ ex ≤ 1 := by
  have hk' : (1 : ℝ) ≤ k := by exact_mod_cast hk
  have hkM' : (k : ℝ) ≤ M := by exact_mod_cast hkM
  have hM' : (2 : ℝ) ≤ M := by exact_mod_cast hM
  have hg' : (g : ℝ) + 1 ≤ p := by exact_mod_cast hg
  have hp' : (2 : ℝ) ≤ p := by exact_mod_cast hp
  have hd0 : 0 ≤ ((k : ℝ) - 1) / (M - 1) := div_nonneg (by linarith) (by linarith)
  have hd1 : ((k : ℝ) - 1) / (M - 1) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
  have he0 : 0 ≤ ((p : ℝ) - 1 - g) / (p - 1) := div_nonneg (by linarith) (by linarith)
  have he1 : ((p : ℝ) - 1 - g) / (p - 1) ≤ 1 := by
    rw [div_le_one (by linarith)]; linarith [(Nat.cast_nonneg g : (0 : ℝ) ≤ g)]
  have hr0 := Real.rpow_nonneg he0 ex
  have hr1 := Real.rpow_le_one he0 he1 hex
  exact ⟨mul_nonneg hd0 hr0, by nlinarith⟩

/-- patidx(mu =) (core.cpp clab_patmu): a mutation rate r st_k/2 with r, st_k in
[0, 1] lies in [0, r/2]; the sixteen terms 0.25 · rate (four (g, h) pairs,
four cases) with rates in [0, M/2], M = max(μ, μm), sum to a value in
[0, 2M], so the index mn/den lies in [0, 2M/den]; not the paper's
approximation quality. -/
theorem pm_bounds (r st : ℝ) (hr0 : 0 ≤ r) (hs0 : 0 ≤ st) (hs1 : st ≤ 1) (M : ℝ)
    (f : Fin 16 → ℝ) (hf0 : ∀ i, 0 ≤ f i) (hf1 : ∀ i, f i ≤ M / 2) (den : ℝ) (hden : 0 < den) :
    (0 ≤ r * st / 2 ∧ r * st / 2 ≤ r / 2) ∧
      0 ≤ (∑ i, 0.25 * f i) / den ∧ (∑ i, 0.25 * f i) / den ≤ 2 * M / den := by
  refine ⟨⟨by positivity, by nlinarith⟩, div_nonneg (sum_nonneg fun i _ => by linarith [hf0 i]) hden.le, ?_⟩
  apply div_le_div_of_nonneg_right _ hden.le
  calc ∑ i, 0.25 * f i ≤ ∑ _i : Fin 16, 0.25 * (M / 2) := sum_le_sum fun i _ => by linarith [hf1 i]
    _ = 2 * M := by simp; ring

end Crimlab.Ref2
