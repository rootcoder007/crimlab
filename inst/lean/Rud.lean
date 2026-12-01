/-
  crimlab: inst/lean/Rud.lean

  runtst(type = "ud") (R/runtst.R, .rtud()): the null moments of the number R
  of runs up and down among m distinct values.

    * G n (m = n + 2 values) is the generating polynomial ∑_r P(R = r) X^r of
      the code's recursion: nx_coeff, nx_coeff1 and G_coeff0 show its
      coefficients are exactly p_j(r) = (r p(r) + 2 p(r−1) + (j−r) p(r−2)) / j
      from p = 1 at r = 1 for m = 2 (the vectors a, b, cc of .rtud()).
    * ud_mean: mass 1 and E R = (2m − 1)/3 (the code's `mu`), every m ≥ 2.
    * ud_var: Var R = (16m − 29)/90 for m ≥ 4 and 2/9 for m = 3 (ud_var3),
      the code's `v`, via the factorial moment E R(R−1) (ud_f2).
    * Rud2.lean proves that the recursion counts the permutations of m values
      by their number of runs up and down (ud_count), so these are the null
      moments of R when every ordering is equally likely.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Polynomial

namespace Crimlab.Rud

/-- One step of .rtud() on generating polynomials, j values:
G_j = (X G' + 2 X G + (j − 2) X² G − X³ G') / j. -/
def nx (j : ℚ) (g : ℚ[X]) : ℚ[X] :=
  C (1 / j) * (X * derivative g + C 2 * X * g + C (j - 2) * X ^ 2 * g - X ^ 3 * derivative g)

/-- The code's null distribution of the number of runs up and down for m = n + 2 values:
G n = ∑_r P(R = r) X^r, from P = 1 at r = 1 for m = 2. -/
def G : ℕ → ℚ[X]
  | 0 => X
  | n + 1 => nx ((n : ℚ) + 3) (G n)

lemma nx_ev (j : ℚ) (hj : j ≠ 0) (g : ℚ[X]) :
    eval 1 (nx j g) = eval 1 g ∧
    eval 1 (derivative (nx j g)) = ((j - 2) * eval 1 (derivative g) + (2 * j - 2) * eval 1 g) / j ∧
    eval 1 (derivative (derivative (nx j g))) = ((j - 4) * eval 1 (derivative (derivative g)) +
      (4 * j - 10) * eval 1 (derivative g) + 2 * (j - 2) * eval 1 g) / j := by
  refine ⟨?_, ?_, ?_⟩ <;>
  · simp only [nx, derivative_mul, derivative_sub, derivative_add, derivative_C, derivative_X,
      derivative_X_pow, eval_mul, eval_add, eval_sub, eval_C, eval_X, eval_pow,
      zero_mul, zero_add, one_pow, mul_one, one_mul]
    field_simp
    push_cast
    ring

/-- The code's distribution has total mass 1 and mean (2m − 1)/3, m = n + 2 values. -/
theorem ud_mean : ∀ n : ℕ, eval 1 (G n) = 1 ∧
    eval 1 (derivative (G n)) = (2 * ((n : ℚ) + 2) - 1) / 3
  | 0 => by simp [G]; norm_num
  | n + 1 => by
    obtain ⟨h0, h1⟩ := ud_mean n
    have hj : (n : ℚ) + 3 ≠ 0 := by positivity
    obtain ⟨e0, e1, -⟩ := nx_ev _ hj (G n)
    refine ⟨by rw [G, e0, h0], ?_⟩
    rw [G, e1, h0, h1]; push_cast; field_simp; ring

lemma f2_one : eval 1 (derivative (derivative (G 1))) = 4 / 3 := by
  have e : G 1 = nx 3 X := by simp only [G]; norm_num
  rw [e, (nx_ev 3 (by norm_num) X).2.2]; simp; norm_num

/-- The second factorial moment E R(R − 1) = (40 m² − 84 m + 11) / 90 for m = n + 4 ≥ 4. -/
theorem ud_f2 : ∀ n : ℕ, eval 1 (derivative (derivative (G (n + 2)))) =
    (40 * ((n : ℚ) + 4) ^ 2 - 84 * ((n : ℚ) + 4) + 11) / 90
  | 0 => by
    have e : G 2 = nx 4 (G 1) := by simp only [G]; norm_num
    have m1 := (ud_mean 1)
    rw [e, (nx_ev 4 (by norm_num) (G 1)).2.2, f2_one, m1.1, m1.2]; norm_num
  | n + 1 => by
    have ih := ud_f2 n
    obtain ⟨h0, h1⟩ := ud_mean (n + 2)
    have hj : ((n + 2 : ℕ) : ℚ) + 3 ≠ 0 := by positivity
    rw [show n + 1 + 2 = (n + 2) + 1 by ring, G, (nx_ev _ hj (G (n + 2))).2.2, ih, h0, h1]
    push_cast; field_simp; ring

/-- runtst(type = "ud"): the variance of the code's null distribution is
(16 m − 29) / 90 for m ≥ 4 values (the code's `v`); for m = 3 it is 2/9. -/
theorem ud_var (n : ℕ) :
    eval 1 (derivative (derivative (G (n + 2)))) + eval 1 (derivative (G (n + 2))) -
      eval 1 (derivative (G (n + 2))) ^ 2 = (16 * ((n : ℚ) + 4) - 29) / 90 := by
  rw [ud_f2 n, (ud_mean (n + 2)).2]; push_cast; ring

theorem ud_var3 : eval 1 (derivative (derivative (G 1))) + eval 1 (derivative (G 1)) -
    eval 1 (derivative (G 1)) ^ 2 = 2 / 9 := by
  rw [f2_one, (ud_mean 1).2]; norm_num

/-- The coefficients of nx follow .rtud(): for r ≥ 2,
p_j(r) = (r p(r) + 2 p(r − 1) + (j − r) p(r − 2)) / j. -/
theorem nx_coeff (j : ℚ) (g : ℚ[X]) (r : ℕ) :
    (nx j g).coeff (r + 2) = (((r : ℚ) + 2) * g.coeff (r + 2) + 2 * g.coeff (r + 1) +
      (j - ((r : ℚ) + 2)) * g.coeff r) / j := by
  rcases r with _ | r
  · simp [nx, coeff_derivative, coeff_X_pow_mul', mul_assoc, coeff_C_mul, coeff_X_mul, coeff_sub, sub_mul]
    ring
  · simp [nx, coeff_derivative, coeff_X_pow_mul', mul_assoc, coeff_C_mul, coeff_X_mul, coeff_sub, sub_mul]
    ring

/-- and p_j(1) = (p(1) + 2 p(0)) / j, with p(0) = 0 (no constant term). -/
lemma nx_coeff1 (j : ℚ) (g : ℚ[X]) :
    (nx j g).coeff 1 = (g.coeff 1 + 2 * g.coeff 0) / j := by
  simp [nx, coeff_derivative, coeff_X_pow_mul', mul_assoc, coeff_C_mul, coeff_X_mul, coeff_sub, sub_mul]
  ring

lemma G_coeff0 : ∀ n, (G n).coeff 0 = 0
  | 0 => by simp [G]
  | n + 1 => by simp [G, nx, mul_assoc]

end Crimlab.Rud
