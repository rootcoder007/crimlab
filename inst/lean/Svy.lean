/-
  crimlab: inst/lean/Svy.lean

  Design-based estimation (svymx(), ncvrt(), ncvpc(), ncvdf(), ncvgvf(),
  svyrep(), svyglr(), svystd(), clssmp(), strsmp()).

    * The linearised values of a weighted mean, w (y - mu) / sum w, and of a
      ratio, w (y - R x) / sum w x, total 0 over the domain; so do those of
      a standardised rate within each cell.
    * The linearisation variance of a stratum with two first-stage units is
      the squared difference of their totals, and balanced half-samples
      give the same: with signs e(g, h) whose columns are orthogonal over
      the G half-samples, sum_g (sum_h e(g, h) d(h))^2 = G sum_h d(h)^2.
    * A replication variance c sum s_r (theta_r - theta)^2 is not negative
      and is multiplied by a^2 when the statistic is; a mean bootstrap of
      C samples has the scale of Fay's method with factor 1 - 1 / sqrt(C).
    * The variance of a difference from the differences of the linearised
      values is V(a) + V(b) - 2 C(a, b).
    * The log interval theta exp(-q s / theta), theta exp(q s / theta)
      contains theta and stays above 0.
    * A generalised variance function a t^2 + b t + c t sqrt(t) is the
      relative variance a + b / t + c / sqrt(t) times t^2.
    * Kish's effective size (sum w)^2 / sum w^2 is at most n.
    * With an intercept only, the weighted estimating equation
      sum w (y - mu) = 0 gives the weighted mean.
    * The design effect 1 + (m - 1) rho is at least 1; the chances g M_i / M
      of a draw with probability proportional to size add up to g; an
      allocation n a_h / sum a adds up to n, and stratum weights N_h / n_h
      over the n_h units drawn add up to N_h.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Svy

variable {n : ℕ}

/-- The linearised values of a weighted mean total 0. -/
theorem lin_mean_sum (w y : Fin n → ℝ) (hW : ∑ i, w i ≠ 0) :
    ∑ i, w i * (y i - (∑ j, w j * y j) / ∑ j, w j) / ∑ j, w j = 0 := by
  rw [← Finset.sum_div]
  simp_rw [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul]
  rw [mul_div_cancel₀ _ hW, sub_self, zero_div]

/-- The linearised values of a ratio R = sum w y / sum w x total 0. -/
theorem lin_ratio_sum (w y x : Fin n → ℝ) (hX : ∑ i, w i * x i ≠ 0) :
    ∑ i, w i * (y i - (∑ j, w j * y j) / (∑ j, w j * x j) * x i) / ∑ j, w j * x j = 0 := by
  rw [← Finset.sum_div]
  have e : ∀ i, w i * (y i - (∑ j, w j * y j) / (∑ j, w j * x j) * x i) =
      w i * y i - (∑ j, w j * y j) / (∑ j, w j * x j) * (w i * x i) := fun i => by ring
  simp_rw [e, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [div_mul_cancel₀ _ hX, sub_self, zero_div]

/-- With two first-stage units of totals z1 and z2 in a stratum, the
linearisation variance n / (n - 1) sum (z - zbar)^2 is (z1 - z2)^2. -/
theorem two_unit_var (z1 z2 : ℝ) :
    (2 : ℝ) / (2 - 1) * ((z1 - (z1 + z2) / 2) ^ 2 + (z2 - (z1 + z2) / 2) ^ 2) = (z1 - z2) ^ 2 := by
  ring

/-- Balanced half-samples: with signs whose columns are orthogonal over
the G half-samples, the squared deviations sum to G sum d^2. -/
theorem brr_exact {G H : ℕ} (e : Fin G → Fin H → ℝ) (d : Fin H → ℝ)
    (ho : ∀ h k, ∑ g, e g h * e g k = if h = k then (G : ℝ) else 0) :
    ∑ g, (∑ h, e g h * d h) ^ 2 = G * ∑ h, d h ^ 2 := by
  have e1 : ∑ g, (∑ h, e g h * d h) ^ 2 = ∑ h, ∑ k, d h * d k * ∑ g, e g h * e g k := by
    simp_rw [sq, Finset.sum_mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun h _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun g _ => by ring
  rw [e1, Finset.mul_sum]
  refine Finset.sum_congr rfl fun h _ => ?_
  simp_rw [ho]
  simp
  ring

/-- The half-sample variance sum_g (theta_g - theta)^2 / (G (1 - k)^2), with
theta_g - theta = (1 - k) sum_h e(g, h) d(h), is sum_h d(h)^2 whatever
Fay's factor k: the linearisation variance of two-unit strata. -/
theorem brr_var {G H : ℕ} (e : Fin G → Fin H → ℝ) (d : Fin H → ℝ) (k : ℝ) (hG : 0 < G)
    (hk : k ≠ 1)
    (ho : ∀ h l, ∑ g, e g h * e g l = if h = l then (G : ℝ) else 0) :
    (∑ g, ((1 - k) * ∑ h, e g h * d h) ^ 2) / (G * (1 - k) ^ 2) = ∑ h, d h ^ 2 := by
  have hG' : (G : ℝ) ≠ 0 := by positivity
  have hk' : 1 - k ≠ 0 := sub_ne_zero.mpr (Ne.symm hk)
  simp_rw [mul_pow]
  rw [← Finset.mul_sum, brr_exact e d ho]
  field_simp

/-- A replication variance with scales from 0 is not negative. -/
theorem rep_var_nonneg {R : ℕ} (c theta : ℝ) (s th : Fin R → ℝ) (hc : 0 ≤ c)
    (hs : ∀ r, 0 ≤ s r) : 0 ≤ c * ∑ r, s r * (th r - theta) ^ 2 :=
  mul_nonneg hc (Finset.sum_nonneg fun r _ => mul_nonneg (hs r) (sq_nonneg _))

/-- A statistic rescaled as a theta + b has its replication variance
multiplied by a^2. -/
theorem rep_var_affine {R : ℕ} (c theta a b : ℝ) (s th : Fin R → ℝ) :
    c * ∑ r, s r * ((a * th r + b) - (a * theta + b)) ^ 2 =
      a ^ 2 * (c * ∑ r, s r * (th r - theta) ^ 2) := by
  rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
  exact Finset.sum_congr rfl fun r _ => by ring

/-- A mean bootstrap of C samples has the scale C / R of Fay's method,
1 / (R (1 - rho)^2), at rho = 1 - 1 / sqrt(C). -/
theorem fay_mean_boot (R C : ℝ) (hC : 0 < C) :
    1 / (R * (1 - (1 - 1 / Real.sqrt C)) ^ 2) = C / R := by
  have h : 1 - (1 - 1 / Real.sqrt C) = 1 / Real.sqrt C := by ring
  rw [h, div_pow, one_pow, Real.sq_sqrt hC.le]
  field_simp

/-- The variance of a difference from the differences of the linearised
values is V(a) + V(b) - 2 C(a, b). -/
theorem var_diff (u v : Fin n → ℝ) :
    ∑ i, (u i - v i) ^ 2 = ∑ i, u i ^ 2 + ∑ i, v i ^ 2 - 2 * ∑ i, u i * v i := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The log interval of a positive estimate contains it and stays above
0. -/
theorem log_ci (theta q s : ℝ) (ht : 0 < theta) (hq : 0 ≤ q * s) :
    0 < theta * Real.exp (-(q * s) / theta) ∧ theta * Real.exp (-(q * s) / theta) ≤ theta ∧
      theta ≤ theta * Real.exp (q * s / theta) := by
  have h1 : Real.exp (-(q * s) / theta) ≤ 1 := by
    apply Real.exp_le_one_iff.mpr
    have : 0 ≤ q * s / theta := by positivity
    rw [neg_div]
    linarith
  have h2 : 1 ≤ Real.exp (q * s / theta) := Real.one_le_exp (by positivity)
  have h3 := Real.exp_pos (-(q * s) / theta)
  refine ⟨by positivity, by nlinarith, by nlinarith⟩

/-- A generalised variance function a t^2 + b t + c t sqrt(t) is t^2 times
the relative variance a + b / t + c / sqrt(t). -/
theorem gvf_relvar (a b c t : ℝ) (ht : 0 < t) :
    a * t ^ 2 + b * t + c * (t * Real.sqrt t) = t ^ 2 * (a + b / t + c / Real.sqrt t) := by
  have hs : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht
  have h2 : Real.sqrt t * Real.sqrt t = t := Real.mul_self_sqrt ht.le
  field_simp
  linear_combination c * h2

/-- Kish's effective size (sum w)^2 / sum w^2 is at most n. -/
theorem kish_le (w : Fin n → ℝ) (h : 0 < ∑ i, w i ^ 2) :
    (∑ i, w i) ^ 2 / ∑ i, w i ^ 2 ≤ n := by
  rw [div_le_iff₀ h]
  have := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := w)
  simpa using this

/-- With an intercept only, the weighted estimating equation
sum w (y - mu) = 0 holds exactly at the weighted mean. -/
theorem score_mean (w y : Fin n → ℝ) (mu : ℝ) (hW : ∑ i, w i ≠ 0) :
    ∑ i, w i * (y i - mu) = 0 ↔ mu = (∑ i, w i * y i) / ∑ i, w i := by
  simp_rw [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul]
  rw [eq_div_iff hW]
  constructor <;> intro h <;> linarith

/-- The linearised values s w (y - R) / N of one cell of a standardised
rate, R the cell's weighted mean, total 0. -/
theorem std_cell_sum (w y : Fin n → ℝ) (s N : ℝ) :
    ∑ i, s * (w i * (y i - (∑ j, w j * y j) / ∑ j, w j)) / N = 0 ∨ ∑ j, w j = 0 := by
  by_cases hW : ∑ j, w j = 0
  · exact Or.inr hW
  · left
    rw [← Finset.sum_div, ← Finset.mul_sum]
    have : ∑ i, w i * (y i - (∑ j, w j * y j) / ∑ j, w j) = 0 := by
      simp_rw [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul]
      rw [mul_div_cancel₀ _ hW, sub_self]
    rw [this, mul_zero, zero_div]

/-- The design effect 1 + (m - 1) rho of clusters of mean take m from 1
and intracluster correlation rho from 0 is at least 1, and exactly 1 for
clusters of one unit. -/
theorem deff_ge_one (m rho : ℝ) (hm : 1 ≤ m) (hr : 0 ≤ rho) :
    1 ≤ 1 + (m - 1) * rho ∧ 1 + ((1 : ℝ) - 1) * rho = 1 := by
  constructor
  · nlinarith
  · ring

/-- The chances g M_i / M of selection with probability proportional to
size add up to the number of clusters drawn. -/
theorem pps_sum {G : ℕ} (M : Fin G → ℝ) (g : ℝ) (h : ∑ i, M i ≠ 0) :
    ∑ i, g * M i / ∑ j, M j = g := by
  rw [← Finset.sum_div, ← Finset.mul_sum]
  field_simp

/-- An allocation n a_h / sum a adds up to n. -/
theorem alloc_sum {H : ℕ} (a : Fin H → ℝ) (m : ℝ) (h : ∑ i, a i ≠ 0) :
    ∑ i, m * a i / ∑ j, a j = m := by
  rw [← Finset.sum_div, ← Finset.mul_sum]
  field_simp

/-- The weights N_h / n_h of the n_h units drawn in a stratum add up to
N_h. -/
theorem stratum_weight (Nh nh : ℝ) (h : nh ≠ 0) : nh * (Nh / nh) = Nh := by
  field_simp

end Crimlab.Svy
