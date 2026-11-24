/-
  crimlab: inst/lean/Sep.lean

  Spatial epidemiology and point-process formulas, read from the C
  kernels (kerexp(), lerprc(), bym2sc(), hwkres(), xpimp(), xpcp()).

    * kerexp(): the Gaussian kernel exp(-u^2/2) / (2 pi) is positive and
      largest at distance 0; the quartic kernel 3/pi (1 - u^2)^2 is not
      negative and 0 from u = 1 on.
    * lerprc(): the Leroux precision tau (rho L + (1 - rho) I) is tau I at
      rho = 0 and tau L at rho = 1.
    * bym2sc(): dividing the marginal variances g_ii by their geometric
      mean s = exp(mean log g_ii) gives geometric mean 1.
    * hwkres(): the transform 1 - exp(-tau) of the rescaled gaps lies in
      [0, 1) and inverts u to -log(1 - u): exponential gaps map to uniform
      ones.
    * xpimp(), xpcp(): a prediction function that does not use column j
      has importance 0 for any permutation of that column and a flat
      ceteris paribus profile.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Sep

open Finset

/-- kerexp(): the Gaussian kernel is positive and largest at distance 0. -/
theorem gauss_ker (u : ℝ) :
    0 < Real.exp (-u * u / 2) / (2 * Real.pi) ∧
      Real.exp (-u * u / 2) / (2 * Real.pi) ≤ Real.exp (-0 * 0 / 2) / (2 * Real.pi) := by
  have hp : 0 < 2 * Real.pi := by positivity
  refine ⟨div_pos (Real.exp_pos _) hp, div_le_div_of_nonneg_right ?_ hp.le⟩
  apply Real.exp_le_exp.2
  nlinarith [mul_self_nonneg u]

/-- kerexp(): the quartic kernel, 3/pi (1 - u^2)^2 below 1 and 0 from 1. -/
def quart (u : ℝ) : ℝ := if u < 1 then 3 / Real.pi * (1 - u * u) * (1 - u * u) else 0

theorem quart_nonneg (u : ℝ) : 0 ≤ quart u := by
  unfold quart
  split_ifs
  · have : 0 ≤ 3 / Real.pi := by positivity
    have := mul_self_nonneg (1 - u * u)
    nlinarith
  · exact le_rfl

/-- lerprc(): the two ends of the Leroux precision. -/
theorem ler_ends {n : ℕ} (tau : ℝ) (L : Matrix (Fin n) (Fin n) ℝ) :
    tau • ((0 : ℝ) • L + (1 - 0 : ℝ) • (1 : Matrix (Fin n) (Fin n) ℝ)) = tau • 1 ∧
      tau • ((1 : ℝ) • L + (1 - 1 : ℝ) • (1 : Matrix (Fin n) (Fin n) ℝ)) = tau • L := by
  constructor <;> simp

/-- bym2sc(): the scaled variances g_ii / s have geometric mean 1. -/
theorem gm_one {n : ℕ} (hn : 0 < n) (g : Fin n → ℝ) (hg : ∀ i, 0 < g i) :
    Real.exp ((∑ i, Real.log (g i / Real.exp ((∑ j, Real.log (g j)) / n))) / n) = 1 := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  simp_rw [Real.log_div (hg _).ne' (Real.exp_pos _).ne', Real.log_exp]
  rw [sum_sub_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [show (∑ i, Real.log (g i)) - n * ((∑ j, Real.log (g j)) / n) = 0 by field_simp; ring]
  simp

/-- hwkres(): the transform of a rescaled gap lies in [0, 1). -/
theorem unif_mem (t : ℝ) (ht : 0 ≤ t) : 0 ≤ 1 - Real.exp (-t) ∧ 1 - Real.exp (-t) < 1 := by
  constructor
  · have := Real.exp_le_one_iff.2 (by linarith : -t ≤ 0)
    linarith
  · have := Real.exp_pos (-t)
    linarith

/-- hwkres(): the transform inverts u to -log(1 - u), so P(1 - exp(-tau) <= u)
= P(tau <= -log(1 - u)) = u for a unit exponential tau. -/
theorem unif_inv (u : ℝ) (h1 : u < 1) : 1 - Real.exp (-(-Real.log (1 - u))) = u := by
  rw [neg_neg, Real.exp_log (by linarith)]
  ring

/-- xpimp(): if the prediction does not depend on column j, permuting that
column leaves every prediction, hence the loss and the importance, as
they were. -/
theorem perm_free {p m : ℕ} (f : (Fin p → ℝ) → ℝ) (j : Fin p)
    (hf : ∀ x v, f (Function.update x j v) = f x) (X : Fin m → Fin p → ℝ) (σ : Equiv.Perm (Fin m))
    (L : ℝ → ℝ) :
    ∑ i, L (f (Function.update (X i) j (X (σ i) j))) = ∑ i, L (f (X i)) := by
  simp_rw [hf]

/-- xpcp(): the ceteris paribus profile of such a function is flat. -/
theorem cp_flat {p : ℕ} (f : (Fin p → ℝ) → ℝ) (j : Fin p)
    (hf : ∀ x v, f (Function.update x j v) = f x) (x : Fin p → ℝ) (v w : ℝ) :
    f (Function.update x j v) = f (Function.update x j w) := by
  rw [hf, hf]

end Crimlab.Sep
