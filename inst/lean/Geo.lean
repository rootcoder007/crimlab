/-
  crimlab: inst/lean/Geo.lean

  Geometry behind the point-pattern functions.

    * hvdist(): the distance r atan2(s, c) with s >= 0 lies between 0 and
      pi r, half the circumference.
    * eqproj(), eqinv(): the centre of the equal-area projection maps to
      the origin, and a point at angular distance c from the centre (cos c
      = sin phi0 sin phi + cos phi0 cos phi cos lambda) lands at squared
      distance 2 r^2 (1 - cos c) from it: the chord, whatever the bearing.
    * kmpart(): the sum of squared distances of points to their mean is at
      most that to any other centre, so moving a centre to the mean of its
      points never raises the within-group sum of squares.
    * nnidx(): the standard error sqrt((4 - pi) / (4 pi lambda n)) is the
      variance 1 / (pi lambda) - E^2 of a nearest-neighbour distance,
      E = 1 / (2 sqrt(lambda)), over n.
    * ripk(): under complete spatial randomness K(r) = pi r^2 gives
      L(r) = r.
    * jtdecay(): the negative exponential decay A exp(-b d) is positive
      and does not rise with distance; the truncated form is continuous
      at its peak; the linear form is never negative.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Geo

/-- The angle atan2(s, c), the argument of c + s i, lies in [0, pi] for
s from 0: a great-circle distance is between 0 and pi r. -/
theorem hav_range (s c r : ℝ) (hs : 0 ≤ s) (hr : 0 ≤ r) :
    0 ≤ r * Complex.arg (⟨c, s⟩ : ℂ) ∧ r * Complex.arg (⟨c, s⟩ : ℂ) ≤ Real.pi * r := by
  have h0 : 0 ≤ Complex.arg (⟨c, s⟩ : ℂ) := Complex.arg_nonneg_iff.mpr hs
  have h1 : Complex.arg (⟨c, s⟩ : ℂ) ≤ Real.pi := Complex.arg_le_pi _
  constructor
  · positivity
  · nlinarith

/-- The trigonometric identity behind the projection: the squared length
of the projected direction is 1 - cos(c)^2. -/
theorem proj_dir (s0 c0 s c sl cl : ℝ) (h0 : s0 ^ 2 + c0 ^ 2 = 1) (h : s ^ 2 + c ^ 2 = 1)
    (hl : sl ^ 2 + cl ^ 2 = 1) :
    (c * sl) ^ 2 + (c0 * s - s0 * c * cl) ^ 2 = 1 - (s0 * s + c0 * c * cl) ^ 2 := by
  linear_combination (s ^ 2 + c ^ 2 * cl ^ 2) * h0 + c ^ 2 * hl + h

/-- A point at angular distance c from the centre is projected to squared
distance 2 r^2 (1 - cos c) from the origin; C = cos c, k2 = 2 / (1 + C)
the square of the scale factor. -/
theorem proj_radius (s0 c0 s c sl cl r : ℝ) (h0 : s0 ^ 2 + c0 ^ 2 = 1) (h : s ^ 2 + c ^ 2 = 1)
    (hl : sl ^ 2 + cl ^ 2 = 1) (hC : 0 < 1 + (s0 * s + c0 * c * cl)) :
    r ^ 2 * (2 / (1 + (s0 * s + c0 * c * cl))) * ((c * sl) ^ 2 + (c0 * s - s0 * c * cl) ^ 2) =
      2 * r ^ 2 * (1 - (s0 * s + c0 * c * cl)) := by
  rw [proj_dir s0 c0 s c sl cl h0 h hl]
  field_simp
  ring

/-- The centre of the projection maps to the origin with scale 1. -/
theorem proj_centre (s0 c0 : ℝ) (h0 : s0 ^ 2 + c0 ^ 2 = 1) :
    2 / (1 + s0 * s0 + c0 * c0 * 1) = 1 ∧ c0 * s0 - s0 * c0 * 1 = 0 := by
  constructor
  · rw [show 1 + s0 * s0 + c0 * c0 * 1 = 1 + (s0 ^ 2 + c0 ^ 2) by ring, h0]
    norm_num
  · ring

/-- The sum of squares about the mean m is at most that about any other
centre. -/
theorem ss_mean_le {n : ℕ} (x : Fin n → ℝ) (m c : ℝ) (hm : ∑ i, x i = n * m) :
    ∑ i, (x i - m) ^ 2 ≤ ∑ i, (x i - c) ^ 2 := by
  have h : ∀ i, (x i - c) ^ 2 = (x i - m) ^ 2 + 2 * (m - c) * (x i - m) + (m - c) ^ 2 :=
    fun i => by ring
  have e : ∑ i, (x i - c) ^ 2 = ∑ i, (x i - m) ^ 2 + n * (m - c) ^ 2 := by
    simp_rw [h, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, hm]
    simp
  rw [e]
  nlinarith [sq_nonneg (m - c), Nat.cast_nonneg (α := ℝ) n]

/-- In the plane: the points of a group are closest in squared distance to
their mean centre, so the K-means update never raises the within-group
sum of squares. -/
theorem kmeans_step {n : ℕ} (x y : Fin n → ℝ) (mx my cx cy : ℝ) (hx : ∑ i, x i = n * mx)
    (hy : ∑ i, y i = n * my) :
    ∑ i, ((x i - mx) ^ 2 + (y i - my) ^ 2) ≤ ∑ i, ((x i - cx) ^ 2 + (y i - cy) ^ 2) := by
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
  exact add_le_add (ss_mean_le x mx cx hx) (ss_mean_le y my cy hy)

/-- The squared standard error of the mean nearest-neighbour distance is
the variance 1 / (pi lambda) - E^2, E = 1 / (2 sqrt(lambda)), over n. -/
theorem nn_se_sq (lam n : ℝ) (hl : 0 < lam) (hn : 0 < n) :
    (1 / (Real.pi * lam) - (1 / (2 * Real.sqrt lam)) ^ 2) / n =
      (4 - Real.pi) / (4 * Real.pi * lam * n) := by
  have hp := Real.pi_pos
  rw [div_pow, mul_pow, Real.sq_sqrt hl.le]
  field_simp
  ring

/-- That variance is positive: pi is less than 4. -/
theorem nn_var_pos (lam n : ℝ) (hl : 0 < lam) (hn : 0 < n) :
    0 < (4 - Real.pi) / (4 * Real.pi * lam * n) := by
  have hp := Real.pi_pos
  have h4 := Real.pi_lt_four
  have : 0 < 4 - Real.pi := by linarith
  positivity

/-- Under complete spatial randomness, K(r) = pi r^2, Besag's L is r. -/
theorem l_csr (r : ℝ) (hr : 0 ≤ r) : Real.sqrt (Real.pi * r ^ 2 / Real.pi) = r := by
  rw [mul_div_cancel_left₀ _ Real.pi_pos.ne', Real.sqrt_sq hr]

/-- The negative exponential decay is positive. -/
theorem negexp_pos (A b d : ℝ) (hA : 0 < A) : 0 < A * Real.exp (-b * d) :=
  mul_pos hA (Real.exp_pos _)

/-- The negative exponential decay does not rise with distance. -/
theorem negexp_antitone (A b : ℝ) (hA : 0 ≤ A) (hb : 0 ≤ b) {d e : ℝ} (h : d ≤ e) :
    A * Real.exp (-b * e) ≤ A * Real.exp (-b * d) := by
  apply mul_le_mul_of_nonneg_left _ hA
  apply Real.exp_le_exp.mpr
  nlinarith

/-- The truncated negative exponential is continuous at its peak: both
branches give P at d = dp. -/
theorem trunc_join (P dp C : ℝ) (h : dp ≠ 0) :
    P * dp / dp = P * Real.exp (-C * (dp - dp)) := by
  rw [mul_div_assoc, div_self h, sub_self, mul_zero, Real.exp_zero]

/-- The linear decay max(0, A + B d) is never negative. -/
theorem lin_nonneg (A B d : ℝ) : 0 ≤ max 0 (A + B * d) := le_max_left _ _

end Crimlab.Geo
