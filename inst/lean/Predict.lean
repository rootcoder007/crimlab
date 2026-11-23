/-
  crimlab: inst/lean/Predict.lean

  Explaining and checking predictions (xpshap(), xppdp(), xpale(),
  hsacc(), lnroc(), lnsize(), calaud(), fairdf(), lipaud()).

    * For one order of the inputs and one reference row, the contributions
      v(j + 1) - v(j) of revealing the inputs one by one add up to the
      prediction at the person's values less that at the reference row:
      the sampled Shapley values add up, in expectation, to the prediction
      less the mean prediction.
    * For an additive model a(x_v) + b(rest), the partial dependence at g
      is a(g) plus the mean of b, and the accumulated local effects
      telescope to a(z_k) - a(z_0).
    * The accuracy index (n / N) / (a / A) is 1 when the whole map is hot
      and at most A / a; the efficiency index n / nmax lies in [0, 1].
    * A partial area sum (f_r - f_(r-1)) (h_r + h_(r-1)) / 2 under a curve
      with hit rates in [0, 1] and rising false alarm rates is at most
      the last false alarm rate.
    * Tredoux's effective size 1 / sum p^2 of k shares lies in [1, k].
    * Rank gaps Q - R sum to 0 when the two sets of ranks have the same
      sum.
    * A parity ratio against the base group inverts when the base is
      exchanged, and the difference changes sign.
    * Two people at distance 0 with different scores break a Lipschitz
      rule for every constant.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Predict

/-- The contributions along one order add up to the prediction at the
person's values, v(p), less that at the reference row, v(0). -/
theorem shap_efficiency (v : ℕ → ℝ) (p : ℕ) :
    ∑ j ∈ Finset.range p, (v (j + 1) - v j) = v p - v 0 :=
  Finset.sum_range_sub v p

/-- Partial dependence of an additive model a + b(rest) at a value whose
own term is a: a plus the mean of the rest. -/
theorem pdp_additive {n : ℕ} (a : ℝ) (b : Fin n → ℝ) (hn : 0 < n) :
    (∑ i, (a + b i)) / n = a + (∑ i, b i) / n := by
  have h : (n : ℝ) ≠ 0 := by positivity
  rw [Finset.sum_add_distrib]
  simp
  field_simp

/-- A local effect of an additive model is the change of its own term,
whatever the other inputs. -/
theorem ale_effect {m : ℕ} (a1 a0 : ℝ) (b : Fin m → ℝ) (hm : 0 < m) :
    (∑ i, ((a1 + b i) - (a0 + b i))) / m = a1 - a0 := by
  have h : (m : ℝ) ≠ 0 := by positivity
  simp
  field_simp

/-- Accumulated local effects telescope to a(z_k) - a(z_0). -/
theorem ale_additive (a : ℕ → ℝ) (k : ℕ) :
    ∑ l ∈ Finset.range k, (a (l + 1) - a l) = a k - a 0 :=
  Finset.sum_range_sub a k

/-- A map that is hot everywhere has an accuracy index of 1. -/
theorem pai_all (N A : ℝ) (hN : N ≠ 0) (hA : A ≠ 0) : N / N / (A / A) = 1 := by
  rw [div_self hN, div_self hA, div_one]

/-- The accuracy index is at most A / a. -/
theorem pai_le (nh N a A : ℝ) (hN : 0 < N) (ha : 0 < a) (hA : 0 < A) (h : nh ≤ N) :
    nh / N / (a / A) ≤ A / a := by
  rw [div_le_iff₀ (by positivity)]
  have e : A / a * (a / A) = 1 := by field_simp
  rw [e, div_le_one hN]
  exact h

/-- The efficiency index lies in [0, 1]. -/
theorem pei_mem (nh nmax : ℝ) (h0 : 0 ≤ nh) (h1 : nh ≤ nmax) :
    0 ≤ nh / nmax ∧ nh / nmax ≤ 1 :=
  ⟨div_nonneg h0 (h0.trans h1), div_le_one_of_le₀ h1 (h0.trans h1)⟩

/-- A partial area by trapezoids is at most the last false alarm rate. -/
theorem pauc_le (f h : ℕ → ℝ) (m : ℕ) (f0 : f 0 = 0) (hf : ∀ r, f r ≤ f (r + 1))
    (hh : ∀ r, h r ≤ 1) :
    ∑ r ∈ Finset.range m, (f (r + 1) - f r) * (h (r + 1) + h r) / 2 ≤ f m := by
  calc ∑ r ∈ Finset.range m, (f (r + 1) - f r) * (h (r + 1) + h r) / 2
      ≤ ∑ r ∈ Finset.range m, (f (r + 1) - f r) := by
        refine Finset.sum_le_sum fun r _ => ?_
        have := hf r
        nlinarith [hh r, hh (r + 1)]
    _ = f m := by rw [Finset.sum_range_sub, f0, sub_zero]

/-- Tredoux's effective size of a lineup of k members lies in [1, k]. -/
theorem etr_mem {k : ℕ} (p : Fin k → ℝ) (hk : 0 < k) (hp : ∀ i, 0 ≤ p i) (h1 : ∑ i, p i = 1) :
    1 ≤ 1 / ∑ i, p i ^ 2 ∧ 1 / ∑ i, p i ^ 2 ≤ k := by
  have hk' : (0 : ℝ) < k := by exact_mod_cast hk
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := p)
  simp only [Finset.card_univ, Fintype.card_fin, h1, one_pow] at hcs
  have hpos : 0 < ∑ i, p i ^ 2 := by nlinarith
  have hle : ∑ i, p i ^ 2 ≤ 1 := by
    rw [← h1]
    refine Finset.sum_le_sum fun i _ => ?_
    have : p i ≤ 1 := by
      rw [← h1]
      exact Finset.single_le_sum (fun j _ => hp j) (Finset.mem_univ i)
    nlinarith [hp i]
  constructor
  · rw [le_div_iff₀ hpos]
    linarith
  · rw [div_le_iff₀ hpos]
    linarith

/-- Rank gaps sum to 0 when both sets of ranks have the same sum. -/
theorem gap_sum_zero {m : ℕ} (Q R : Fin m → ℝ) (h : ∑ j, Q j = ∑ j, R j) :
    ∑ j, (Q j - R j) = 0 := by
  rw [Finset.sum_sub_distrib, h, sub_self]

/-- A parity ratio inverts and a parity difference changes sign when the
base group is exchanged. -/
theorem parity_swap (pg pb : ℝ) : pb / pg = (pg / pb)⁻¹ ∧ pb - pg = -(pg - pb) := by
  constructor
  · rw [inv_div]
  · ring

/-- Two people at distance 0 whose scores differ break the rule
|s1 - s2| <= L d for every constant L. -/
theorem lip_zero (s1 s2 : ℝ) (h : s1 ≠ s2) (L : ℝ) : ¬ |s1 - s2| ≤ L * 0 := by
  rw [mul_zero, not_le]
  exact abs_pos.mpr (sub_ne_zero.mpr h)

end Crimlab.Predict
