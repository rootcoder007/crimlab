/-
  crimlab: inst/lean/Dyn.lean

  Series as dynamic systems and decompositions (ousim(), fpdens(),
  lvfit(), arimfc(), lmdix(), cusrv()).

    * An Euler step of the Ornstein-Uhlenbeck drift, x + theta (mu - x) dt
      with 0 <= theta dt <= 1, lies between x and mu; mu = -a / b is the
      rest point of the fitted line; a gap halves in log 2 / theta.
    * A conservative scheme whose edge fluxes are 0 keeps the total
      probability: the changes -h (F(i+1) - F(i)) / d sum to 0.
    * With beta = alpha / med(y) and delta = gamma / med(x) the rest point
      of the fitted Lotka-Volterra system is (med(x), med(y)).
    * BIC written as AIC + (k + 1) (log n - 2) is -2 log L + (k + 1) log n.
    * A CUSUM max(0, s + z - k) is never negative and does not fall when
      the excess or the sum so far is larger.
    * The Kaya identity y = (y / q1) (q1 / q2) q2 holds, and the LMDI
      contributions L log(f_jT / f_jO), L the logarithmic mean of y_T and
      y_O, add up exactly to y_T - y_O.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Dyn

/-- An Euler step of the drift lies between the present value and the
long-run mean. -/
theorem ou_between (x mu k : ℝ) (k0 : 0 ≤ k) (k1 : k ≤ 1) :
    min x mu ≤ x + k * (mu - x) ∧ x + k * (mu - x) ≤ max x mu := by
  rcases le_total x mu with h | h
  · rw [min_eq_left h, max_eq_right h]
    constructor <;> nlinarith
  · rw [min_eq_right h, max_eq_left h]
    constructor <;> nlinarith

/-- The long-run mean -a / b is the rest point of the fitted line
y(t+1) - y(t) = a + b y(t). -/
theorem ou_fixed (a b : ℝ) (hb : b ≠ 0) : a + b * (-a / b) = 0 := by
  field_simp
  ring

/-- A gap from the mean halves in the time log 2 / theta. -/
theorem ou_halflife (theta : ℝ) (h : theta ≠ 0) :
    Real.exp (-theta * (Real.log 2 / theta)) = 1 / 2 := by
  have : -theta * (Real.log 2 / theta) = -Real.log 2 := by
    field_simp
  rw [this, Real.exp_neg, Real.exp_log (by norm_num)]
  norm_num

/-- With no flux through the edges a conservative scheme keeps the total:
the changes of the cells sum to 0. -/
theorem fp_conserve (F : ℕ → ℝ) (m : ℕ) (h d : ℝ) (h0 : F 0 = 0) (hm : F m = 0) :
    ∑ i ∈ Finset.range m, -h * (F (i + 1) - F i) / d = 0 := by
  rw [← Finset.sum_div, ← Finset.mul_sum, Finset.sum_range_sub, h0, hm]
  simp

/-- The rest point of the fitted Lotka-Volterra system is the pair of
medians: both derivatives vanish there. -/
theorem lv_rest (alpha gamma mx my : ℝ) (hx : mx ≠ 0) (hy : my ≠ 0) :
    alpha * mx - alpha / my * mx * my = 0 ∧ gamma / mx * mx * my - gamma * my = 0 := by
  constructor <;> field_simp <;> ring

/-- BIC as AIC + (k + 1) (log n - 2). -/
theorem bic_eq (ll k logn : ℝ) :
    (-2 * ll + 2 * (k + 1)) + (k + 1) * (logn - 2) = -2 * ll + (k + 1) * logn := by
  ring

/-- The Kaya identity with two quantities. -/
theorem kaya (y q1 q2 : ℝ) (h1 : q1 ≠ 0) (h2 : q2 ≠ 0) : y / q1 * (q1 / q2) * q2 = y := by
  field_simp

/-- The logarithmic mean times the log ratio is the difference. -/
theorem logmean (a b : ℝ) (h : Real.log a - Real.log b ≠ 0) :
    (a - b) / (Real.log a - Real.log b) * (Real.log a - Real.log b) = a - b :=
  div_mul_cancel₀ _ h

/-- LMDI: with y the product of its factors in both periods, the
contributions of the factors add up exactly to the change. -/
theorem lmdi_exact {m : ℕ} (fT fO : Fin m → ℝ) (hT : ∀ j, 0 < fT j) (hO : ∀ j, 0 < fO j)
    (h : Real.log (∏ j, fT j) - Real.log (∏ j, fO j) ≠ 0) :
    ∑ j, (∏ k, fT k - ∏ k, fO k) / (Real.log (∏ k, fT k) - Real.log (∏ k, fO k)) *
        Real.log (fT j / fO j) = ∏ k, fT k - ∏ k, fO k := by
  rw [← Finset.mul_sum]
  have e : ∑ j, Real.log (fT j / fO j) = Real.log (∏ j, fT j) - Real.log (∏ j, fO j) := by
    rw [Real.log_prod (fun j _ => (hT j).ne'), Real.log_prod (fun j _ => (hO j).ne'),
      ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => Real.log_div (hT j).ne' (hO j).ne'
  rw [e, div_mul_cancel₀ _ h]

/-- A CUSUM s(t) = max(0, s(t-1) + z - k) is never negative. -/
theorem cusum_nonneg (s z k : ℝ) : 0 ≤ max 0 (s + z - k) := le_max_left _ _

/-- A larger excess, or a larger sum so far, never gives a smaller
CUSUM. -/
theorem cusum_mono (s s' z z' k : ℝ) (hs : s ≤ s') (hz : z ≤ z') :
    max 0 (s + z - k) ≤ max 0 (s' + z' - k) :=
  max_le_max le_rfl (by linarith)

end Crimlab.Dyn
