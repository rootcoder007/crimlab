/-
  crimlab: inst/lean/Intg.lean

  Integrals of kdsurf2() and qsamp(), as coded.

    * kdsurf2(): the normal kernel exp(−((x − a)² + (y − b)²)/(2h²))/(2πh²)
      integrates to 1 over the plane (kde_one); a relative surface
      ∑ w_j K_j / ∑ w integrates to 1 and the difference of two relative
      surfaces to 0 (kde_rel).
    * qsamp(): with N(t) = #{n : A_n < t ≤ D_n} (a.e. the code's count of
      customers in the system), ∫_a^b N = ∑ (D_n − A_n) = ∑ W_n when every
      stay lies in [a, b] (qs_area).

  Not proved here: the grid sum approximating the integral, edge
  corrections.
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset MeasureTheory

namespace Crimlab.Intg

/-- The one-dimensional normal kernel exp(−(x − a)²/(2h²)) integrates to √(2πh²). -/
lemma g1 (a h : ℝ) (hh : 0 < h) :
    ∫ x, Real.exp (-(1 / (2 * h ^ 2)) * (x - a) ^ 2) = Real.sqrt (2 * Real.pi * h ^ 2) := by
  rw [integral_sub_right_eq_self (fun x => Real.exp (-(1 / (2 * h ^ 2)) * x ^ 2)) a, integral_gaussian]
  congr 1; field_simp

lemma g1i (a h : ℝ) (hh : 0 < h) :
    Integrable (fun x => Real.exp (-(1 / (2 * h ^ 2)) * (x - a) ^ 2)) :=
  (integrable_exp_neg_mul_sq (by positivity : (0 : ℝ) < 1 / (2 * h ^ 2))).comp_sub_right a

/-- The planar normal kernel of bandwidth h > 0 at (a, b). -/
def ker (h a b : ℝ) (z : ℝ × ℝ) : ℝ :=
  Real.exp (-(1 / (2 * h ^ 2)) * (z.1 - a) ^ 2) * Real.exp (-(1 / (2 * h ^ 2)) * (z.2 - b) ^ 2) /
    (2 * Real.pi * h ^ 2)

/-- kdsurf2(): the normal kernel integrates to 1 over the plane; not the grid. -/
theorem kde_one (h a b : ℝ) (hh : 0 < h) : ∫ z, ker h a b z = 1 := by
  unfold ker
  have hp := integral_prod_mul (μ := (volume : Measure ℝ)) (ν := (volume : Measure ℝ))
    (fun x : ℝ => Real.exp (-(1 / (2 * h ^ 2)) * (x - a) ^ 2))
    (fun y : ℝ => Real.exp (-(1 / (2 * h ^ 2)) * (y - b) ^ 2))
  rw [integral_div, Measure.volume_eq_prod, hp, g1 a h hh, g1 b h hh,
    Real.mul_self_sqrt (by positivity), div_self (by positivity)]

lemma ker_int (h a b : ℝ) (hh : 0 < h) : Integrable (ker h a b) := by
  unfold ker
  rw [Measure.volume_eq_prod]
  exact ((g1i a h hh).mul_prod (g1i b h hh)).div_const _

/-- kdsurf2(rel = TRUE, edge = "none"): ∑_j w_j K_j / ∑ w integrates to 1 for
weights with a non-zero total, so op = "diff" of two such surfaces
integrates to 0; not "ratio" or "logratio". -/
theorem kde_rel {m : ℕ} (h : ℝ) (hh : 0 < h) (w a b : Fin m → ℝ) (hw : ∑ j, w j ≠ 0) :
    ∫ z, (∑ j, w j * ker h (a j) (b j) z) / ∑ j, w j = 1 := by
  rw [integral_div, integral_finsetSum _ fun j _ => (ker_int h (a j) (b j) hh).const_mul (w j)]
  simp only [integral_const_mul, kde_one h _ _ hh, mul_one]
  exact div_self hw

lemma ind_ii (c a b : ℝ) : IntervalIntegrable ({x : ℝ | x ≤ c}.indicator (1 : ℝ → ℝ)) volume a b := by
  have h : IntervalIntegrable (1 : ℝ → ℝ) volume a b := intervalIntegrable_const
  rw [intervalIntegrable_iff] at h ⊢
  exact h.indicator measurableSet_Iic

/-- qsamp(): with N(t) = ∑_n (1[t ≤ D_n] − 1[t ≤ A_n]) = #{n : A_n < t ≤ D_n} and every
stay inside [a, b] (a ≤ A_n ≤ D_n ≤ b), ∫_a^b N = ∑ (D_n − A_n) = ∑ W_n, the
time-average identity behind lq = ∑ wq / h with waits in place of stays;
not the per-server split. -/
theorem qs_area {m : ℕ} (A D : Fin m → ℝ) (a b : ℝ) (h1 : ∀ n, a ≤ A n) (h2 : ∀ n, A n ≤ D n)
    (h3 : ∀ n, D n ≤ b) :
    ∫ t in a..b, ∑ n, ({x | x ≤ D n}.indicator (1 : ℝ → ℝ) t - {x | x ≤ A n}.indicator (1 : ℝ → ℝ) t) =
      ∑ n, (D n - A n) := by
  rw [intervalIntegral.integral_finsetSum fun n _ => (ind_ii _ a b).sub (ind_ii _ a b)]
  apply sum_congr rfl; intro n _
  rw [intervalIntegral.integral_sub (ind_ii _ a b) (ind_ii _ a b),
    intervalIntegral.integral_indicator ⟨(h1 n).trans (h2 n), h3 n⟩,
    intervalIntegral.integral_indicator ⟨h1 n, (h2 n).trans (h3 n)⟩]
  simp only [Pi.one_apply, intervalIntegral.integral_const, smul_eq_mul, mul_one]
  ring

end Crimlab.Intg
