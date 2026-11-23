/-
  crimlab: inst/lean/Krige.lean

  Variograms, kriging and distance weights (vgemp(), vgfit(), okrge(),
  bkrig(), krigcv(), idwint(), gtwreg()).

    * The empirical semivariance, a mean of squared differences over 2, is
      not negative and does not change when a constant is added to every
      value.
    * The spherical model 1.5 h / a - 0.5 (h / a)^3 is 0 at h = 0, reaches
      the sill (1) at the range h = a, where the two branches meet, and
      lies in [0, 1] between; the exponential and Gaussian models lie in
      [0, 1).
    * Ordinary kriging: weights that sum to 1 make the prediction follow a
      shift of the data, and with the kriging equations the prediction
      variance - sum sum l_i l_j g_ij + 2 sum l_i g_i0 equals
      sum l_i g_i0 + m, the kriging variance the code reports.
    * Inverse-distance weights with power 0 give the plain mean; the
      Gaussian kernel exp(-d^2 / h^2) lies in (0, 1] and is 1 at d = 0.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Krige

/-- The empirical semivariance is not negative. -/
theorem semivar_nonneg {k : ℕ} (u v : Fin k → ℝ) : 0 ≤ (∑ p, (u p - v p) ^ 2) / (2 * k) :=
  div_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _) (by positivity)

/-- The empirical semivariance does not change when a constant is added to
every value. -/
theorem semivar_shift {k : ℕ} (u v : Fin k → ℝ) (c : ℝ) :
    (∑ p, ((u p + c) - (v p + c)) ^ 2) / (2 * k) = (∑ p, (u p - v p) ^ 2) / (2 * k) := by
  congr 1
  exact Finset.sum_congr rfl fun p _ => by ring

/-- The spherical model below the range. -/
def sph (h a : ℝ) : ℝ := 3 / 2 * (h / a) - 1 / 2 * (h / a) ^ 3

/-- The spherical model is 0 at distance 0. -/
theorem sph_zero (a : ℝ) : sph 0 a = 0 := by
  unfold sph
  simp

/-- The spherical model reaches the sill at the range: the two branches
meet. -/
theorem sph_range (a : ℝ) (ha : a ≠ 0) : sph a a = 1 := by
  unfold sph
  rw [div_self ha]
  norm_num

/-- Below the range the spherical model lies in [0, 1]. -/
theorem sph_mem (h a : ℝ) (ha : 0 < a) (h0 : 0 ≤ h) (h1 : h ≤ a) : 0 ≤ sph h a ∧ sph h a ≤ 1 := by
  have u0 : 0 ≤ h / a := by positivity
  have u1 : h / a ≤ 1 := (div_le_one ha).mpr h1
  unfold sph
  constructor
  · nlinarith [mul_nonneg u0 (mul_nonneg u0 u0), mul_nonneg u0 (sub_nonneg.mpr u1),
      mul_nonneg (mul_nonneg u0 u0) (sub_nonneg.mpr u1)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr u1) (sub_nonneg.mpr u1), mul_nonneg u0
      (mul_nonneg (sub_nonneg.mpr u1) (sub_nonneg.mpr u1))]

/-- The exponential model 1 - exp(-h / a) lies in [0, 1). -/
theorem expm_mem (h a : ℝ) (ha : 0 < a) (h0 : 0 ≤ h) :
    0 ≤ 1 - Real.exp (-h / a) ∧ 1 - Real.exp (-h / a) < 1 := by
  have h1 : Real.exp (-h / a) ≤ 1 := by
    apply Real.exp_le_one_iff.mpr
    have : 0 ≤ h / a := by positivity
    rw [neg_div]
    linarith
  have h2 := Real.exp_pos (-h / a)
  constructor <;> linarith

/-- The Gaussian model 1 - exp(-(h / a)^2) lies in [0, 1). -/
theorem gaum_mem (h a : ℝ) : 0 ≤ 1 - Real.exp (-(h / a) ^ 2) ∧ 1 - Real.exp (-(h / a) ^ 2) < 1 := by
  have h1 : Real.exp (-(h / a) ^ 2) ≤ 1 :=
    Real.exp_le_one_iff.mpr (by nlinarith [sq_nonneg (h / a)])
  have h2 := Real.exp_pos (-(h / a) ^ 2)
  constructor <;> linarith

/-- Kriging weights sum to 1, so a constant added to the data is added to
the prediction. -/
theorem krige_shift {n : ℕ} (l z : Fin n → ℝ) (c : ℝ) (hs : ∑ i, l i = 1) :
    ∑ i, l i * (z i + c) = ∑ i, l i * z i + c := by
  simp_rw [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, hs, one_mul]

/-- With the kriging equations sum_j l_j g_ij + m = g_i0 and weights that
sum to 1, the variance of the prediction error, - sum sum l_i l_j g_ij +
2 sum l_i g_i0, is the reported kriging variance sum l_i g_i0 + m. -/
theorem krige_var {n : ℕ} (l g0 : Fin n → ℝ) (g : Fin n → Fin n → ℝ) (m : ℝ)
    (hs : ∑ i, l i = 1) (he : ∀ i, ∑ j, l j * g i j + m = g0 i) :
    -(∑ i, ∑ j, l i * l j * g i j) + 2 * ∑ i, l i * g0 i = ∑ i, l i * g0 i + m := by
  have h : ∑ i, ∑ j, l i * l j * g i j = ∑ i, l i * g0 i - m := by
    have e : ∀ i, ∑ j, l i * l j * g i j = l i * g0 i - l i * m := by
      intro i
      rw [← he i, mul_add, Finset.mul_sum]
      have : ∑ j, l i * l j * g i j = ∑ j, l i * (l j * g i j) :=
        Finset.sum_congr rfl fun j _ => by ring
      rw [this]
      ring
    rw [Finset.sum_congr rfl fun i _ => e i, Finset.sum_sub_distrib, ← Finset.sum_mul, hs,
      one_mul]
  rw [h]
  ring

/-- Inverse-distance weights with power 0 give the plain mean. -/
theorem idw_p0 {k : ℕ} (d v : Fin k → ℝ) :
    (∑ m, d m ^ (-(0 : ℝ)) * v m) / ∑ m, d m ^ (-(0 : ℝ)) = (∑ m, v m) / k := by
  simp

/-- The Gaussian kernel weight exp(-d2 / h^2) of a squared distance d2 from
0 lies in (0, 1]. -/
theorem gauss_weight_mem (d2 h : ℝ) (hd : 0 ≤ d2) :
    0 < Real.exp (-d2 / h ^ 2) ∧ Real.exp (-d2 / h ^ 2) ≤ 1 := by
  refine ⟨Real.exp_pos _, Real.exp_le_one_iff.mpr ?_⟩
  have : 0 ≤ d2 / h ^ 2 := by positivity
  rw [neg_div]
  linarith

/-- An observation at distance 0 has the full weight 1. -/
theorem gauss_weight_zero (h : ℝ) : Real.exp (-0 / h ^ 2) = 1 := by
  simp

end Crimlab.Krige
