/-
  crimlab: inst/lean/Plume.lean

  Dispersion screening models (pgsig(), briggs(), gplume(), gspuff(),
  plmfld(), dwnexp()).

    * Briggs's lateral spread a x (1 + c x)^(-1/2) is positive downwind.
    * The buoyancy flux g v d^2 (Ts - Ta) / (4 Ts) is not negative for a
      stack at least as warm as the air.
    * A Gaussian plume is not negative, largest on the centreline (y = 0)
      and proportional to the emission rate; at ground level the direct
      and the reflected terms are equal.
    * The angle between two directions, min(m, 360 - m) with m in
      [0, 360), lies in [0, 180].
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Plume

/-- Briggs's lateral spread is positive downwind of the source. -/
theorem sigma_pos (a c x : ℝ) (ha : 0 < a) (hc : 0 ≤ c) (hx : 0 < x) :
    0 < a * x * (1 + c * x) ^ (-(1 / 2 : ℝ)) := by
  have : 0 < 1 + c * x := by nlinarith [mul_nonneg hc hx.le]
  have := Real.rpow_pos_of_pos this (-(1 / 2 : ℝ))
  positivity

/-- The buoyancy flux of a stack at least as warm as the air is not
negative. -/
theorem flux_nonneg (g v d Ts Ta : ℝ) (hg : 0 ≤ g) (hv : 0 ≤ v) (hT : Ta ≤ Ts) (hs : 0 < Ts) :
    0 ≤ g * v * d ^ 2 * (Ts - Ta) / (4 * Ts) := by
  have : 0 ≤ Ts - Ta := by linarith
  positivity

/-- The concentration at crosswind distance y is at most the centreline
value and not negative; A = Q / (2 pi u sigma_y sigma_z) V >= 0. -/
theorem plume_centre (A y sy : ℝ) (hA : 0 ≤ A) :
    0 ≤ A * Real.exp (-y ^ 2 / (2 * sy ^ 2)) ∧
      A * Real.exp (-y ^ 2 / (2 * sy ^ 2)) ≤ A * Real.exp (-0 ^ 2 / (2 * sy ^ 2)) := by
  constructor
  · exact mul_nonneg hA (Real.exp_pos _).le
  · apply mul_le_mul_of_nonneg_left _ hA
    apply Real.exp_le_exp.mpr
    have : 0 ≤ y ^ 2 / (2 * sy ^ 2) := by positivity
    have e : -y ^ 2 / (2 * sy ^ 2) = -(y ^ 2 / (2 * sy ^ 2)) := by ring
    rw [e]
    have z : -(0 : ℝ) ^ 2 / (2 * sy ^ 2) = 0 := by simp
    rw [z]
    linarith

/-- The concentration is proportional to the emission rate. -/
theorem plume_linear (Q c B : ℝ) : c * Q * B = c * (Q * B) := by
  ring

/-- At ground level the direct and the reflected terms are equal. -/
theorem ground_reflect (h s : ℝ) :
    Real.exp (-(0 - h) ^ 2 / (2 * s)) + Real.exp (-(0 + h) ^ 2 / (2 * s)) =
      2 * Real.exp (-h ^ 2 / (2 * s)) := by
  have e1 : -(0 - h) ^ 2 / (2 * s) = -h ^ 2 / (2 * s) := by ring
  have e2 : -(0 + h) ^ 2 / (2 * s) = -h ^ 2 / (2 * s) := by ring
  rw [e1, e2]
  ring

/-- The angle between two directions lies in [0, 180]. -/
theorem angle_mem (m : ℝ) (h0 : 0 ≤ m) (h1 : m < 360) :
    0 ≤ min m (360 - m) ∧ min m (360 - m) ≤ 180 := by
  constructor
  · exact le_min h0 (by linarith)
  · rcases le_total m 180 with h | h
    · exact (min_le_left _ _).trans h
    · exact (min_le_right _ _).trans (by linarith)

end Crimlab.Plume
