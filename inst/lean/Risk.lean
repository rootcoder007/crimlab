/-
  crimlab: inst/lean/Risk.lean

  Validation of a risk score and attrition weights (rskval(), panatt()).

    * The area under the curve, the mean over the m cases and n controls
      of psi = 1 (case above), 1/2 (tie), 0 (below), lies in [0, 1]; it is
      the mean of the cases' placement values and of the controls' (the
      two DeLong components); and reversing the score turns it into one
      less itself.
    * The Brier score of forecasts and outcomes in [0, 1] lies in [0, 1];
      for a 0/1 outcome the constant forecast ybar scores ybar (1 - ybar).
    * The worst-case bounds on a mean with missing outcomes contain the
      complete-case mean, and their width is the missing share times the
      outcome's range.
    * An attrition weight, the product of 1 / p over the waves with p in
      (0, 1], is at least 1 and does not fall from one wave to the next.
    * Bootstrap optimism (optbs(), from the specification): when every
      replicate's fit does at least as well on its resample as on the
      original rows the optimism is not negative and the corrected
      performance at most the apparent one; with no difference it is 0.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Risk

variable {m n : ℕ}

/-- The kernel of the area under the curve. -/
def psi (a b : ℝ) : ℝ := if b < a then 1 else if a = b then 1 / 2 else 0

/-- The area under the curve: the mean of psi over cases and controls. -/
def auc (s : Fin m → ℝ) (t : Fin n → ℝ) : ℝ := (∑ i, ∑ j, psi (s i) (t j)) / (m * n)

/-- The pair score ψ (1, 1/2 or 0) lies in [0, 1]. -/
theorem psi_mem (a b : ℝ) : 0 ≤ psi a b ∧ psi a b ≤ 1 := by
  unfold psi
  split_ifs <;> constructor <;> norm_num

/-- Swapping the two scores turns psi into 1 - psi. -/
theorem psi_flip (a b : ℝ) : psi (-a) (-b) = 1 - psi a b := by
  unfold psi
  rcases lt_trichotomy a b with h | h | h
  · have h1 : -b < -a := by linarith
    have h2 : ¬ b < a := by linarith
    have h3 : a ≠ b := h.ne
    simp [h1, h2, h3]
  · subst h
    norm_num
  · have h1 : ¬ -b < -a := by linarith
    have h3 : ¬ -a = -b := by
      intro hh
      linarith
    simp [h1, h, h3]

/-- The area under the curve lies in [0, 1]. -/
theorem auc_mem (s : Fin m → ℝ) (t : Fin n → ℝ) (hm : 0 < m) (hn : 0 < n) :
    0 ≤ auc s t ∧ auc s t ≤ 1 := by
  have hmn : (0 : ℝ) < m * n := by positivity
  unfold auc
  constructor
  · exact div_nonneg (Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => (psi_mem _ _).1)
      hmn.le
  · rw [div_le_one hmn]
    calc ∑ i, ∑ j, psi (s i) (t j) ≤ ∑ _i : Fin m, ∑ _j : Fin n, (1 : ℝ) :=
          Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => (psi_mem _ _).2
      _ = m * n := by simp

/-- Reversing the score gives one less the area under the curve. -/
theorem auc_flip (s : Fin m → ℝ) (t : Fin n → ℝ) (hm : 0 < m) (hn : 0 < n) :
    auc (fun i => -s i) (fun j => -t j) = 1 - auc s t := by
  have hmn : (m : ℝ) * n ≠ 0 := by positivity
  unfold auc
  simp_rw [psi_flip, Finset.sum_sub_distrib]
  simp
  field_simp

/-- The area under the curve is the mean over the cases of their placement
values, the share of controls each case beats. -/
theorem auc_cases (s : Fin m → ℝ) (t : Fin n → ℝ) :
    auc s t = (∑ i, (∑ j, psi (s i) (t j)) / n) / m := by
  unfold auc
  rw [← Finset.sum_div, div_div, mul_comm]

/-- It is also the mean over the controls of their placement values. -/
theorem auc_controls (s : Fin m → ℝ) (t : Fin n → ℝ) :
    auc s t = (∑ j, (∑ i, psi (s i) (t j)) / m) / n := by
  unfold auc
  rw [← Finset.sum_div, div_div, Finset.sum_comm]

/-- One term of the Brier score lies in [0, 1]. -/
theorem brier_term (p y : ℝ) (p0 : 0 ≤ p) (p1 : p ≤ 1) (y0 : 0 ≤ y) (y1 : y ≤ 1) :
    0 ≤ (p - y) ^ 2 ∧ (p - y) ^ 2 ≤ 1 := by
  constructor
  · positivity
  · have h1 : -1 ≤ p - y := by linarith
    have h2 : p - y ≤ 1 := by linarith
    nlinarith

/-- For a 0/1 outcome with mean ybar the constant forecast ybar has the
Brier score ybar (1 - ybar). -/
theorem brier_const (y : Fin n → ℝ) (hn : 0 < n) (hy : ∀ i, y i = 0 ∨ y i = 1) :
    (∑ i, ((∑ j, y j) / n - y i) ^ 2) / n = (∑ j, y j) / n * (1 - (∑ j, y j) / n) := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  have hsq : ∀ i, y i ^ 2 = y i := by
    intro i
    rcases hy i with h | h <;> rw [h] <;> norm_num
  have e : ∀ i, ((∑ j, y j) / n - y i) ^ 2 =
      ((∑ j, y j) / n) ^ 2 - 2 * ((∑ j, y j) / n) * y i + y i := by
    intro i
    linear_combination hsq i
  simp_rw [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  simp
  field_simp
  ring

/-- An attrition weight, a product of 1 / p with p in (0, 1], is at least
1. -/
theorem attr_ge_one (p : ℕ → ℝ) (t : ℕ) (h0 : ∀ s, 0 < p s) (h1 : ∀ s, p s ≤ 1) :
    1 ≤ ∏ s ∈ Finset.range t, (1 / p s) := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [Finset.prod_range_succ]
    have : 1 ≤ 1 / p t := by
      rw [le_div_iff₀ (h0 t)]
      linarith [h1 t]
    nlinarith

/-- The attrition weight does not fall from one wave to the next. -/
theorem attr_mono (p : ℕ → ℝ) (t : ℕ) (h0 : ∀ s, 0 < p s) (h1 : ∀ s, p s ≤ 1) :
    ∏ s ∈ Finset.range t, (1 / p s) ≤ ∏ s ∈ Finset.range (t + 1), (1 / p s) := by
  rw [Finset.prod_range_succ]
  have a := attr_ge_one p t h0 h1
  have : 1 ≤ 1 / p t := by
    rw [le_div_iff₀ (h0 t)]
    linarith [h1 t]
  nlinarith

/-- The worst-case bounds pi ybar + (1 - pi) L and pi ybar + (1 - pi) U on a
mean with a share 1 - pi of outcomes missing contain the complete-case
mean ybar when it lies in [L, U]. -/
theorem manski_contains (pi ybar L U : ℝ) (hp : pi ≤ 1) (hL : L ≤ ybar) (hU : ybar ≤ U) :
    pi * ybar + (1 - pi) * L ≤ ybar ∧ ybar ≤ pi * ybar + (1 - pi) * U := by
  constructor <;> nlinarith

/-- The width of the worst-case bounds is the missing share times the
range of the outcome. -/
theorem manski_width (pi ybar L U : ℝ) :
    (pi * ybar + (1 - pi) * U) - (pi * ybar + (1 - pi) * L) = (1 - pi) * (U - L) := by
  ring

/-- optbs() (from the specification): when the fit of every replicate b
performs at least as well on its own resample, bt b, as on the original
rows, og b, the optimism, the mean of bt b - og b, is not negative, and the
corrected performance, apparent less optimism, is at most the apparent. -/
theorem optim_nonneg {B : ℕ} (hB : 0 < B) (bt og : Fin B → ℝ) (a : ℝ)
    (h : ∀ b, og b ≤ bt b) :
    0 ≤ (∑ b, (bt b - og b)) / B ∧ a - (∑ b, (bt b - og b)) / B ≤ a := by
  have : 0 ≤ (∑ b, (bt b - og b)) / B :=
    div_nonneg (Finset.sum_nonneg fun b _ => sub_nonneg.2 (h b)) (by positivity)
  exact ⟨this, by linarith⟩

/-- optbs() (from the specification): when each replicate's fit performs
alike on its resample and on the original rows, as a model that cannot
overfit does in expectation, the corrected performance is the apparent. -/
theorem optim_zero {B : ℕ} (bt og : Fin B → ℝ) (a : ℝ) (h : ∀ b, og b = bt b) :
    a - (∑ b, (bt b - og b)) / B = a := by
  simp [h]

end Crimlab.Risk
