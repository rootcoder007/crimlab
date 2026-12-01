/-
  crimlab: inst/lean/Hld.lean

  Hölder-type facts: convexity of log-sum-exp behind clgt()'s concave log
  likelihood, and the supporting-hyperplane bound of smacf(p =) (Groenen,
  Heiser and Meulman 1999, eq. 9 for p ≥ 1).

    * lse_convex: log ∑ e^(t a + (1 − t) b) ≤ t log ∑ e^a + (1 − t) log ∑ e^b,
      t in [0, 1]; with scores linear in the coefficients, each choice set's
      log ∑ e^(x'β) is convex and the clgt() log likelihood
      ∑ (x_chosen'β − log ∑ e^(x'β)) is concave in β.
    * mink_dual: for p > 1 and z ≠ 0, ∑ x_s sign(z_s)|z_s|^(p−1) ≤
      ‖x‖_p ‖z‖_p^(p−1) (Hölder with q = p/(p − 1)), with equality at x = z:
      −‖x‖_p ≤ −∑ x_s sign(z_s)|z_s|^(p−1)/‖z‖_p^(p−1), the linear majoriser of
      −d (mink_dual, equality mink_touch).
    * mink_quad: for 1 ≤ p < 2 and z with no zero coordinate,
      ‖x‖_p² ≤ ‖z‖_p^(2−p) ∑ |z_s|^(p−2) x_s² (eq. 10, Hölder with 2/p, 2/(2 − p)).

  Source for lse_convex: S. Boyd and L. Vandenberghe, Convex Optimization,
  Cambridge University Press, 2004, section 3.1.5, p. 72 (log-sum-exp is
  convex on ℝⁿ; Hessian proof p. 74).
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Hld

/-- clgt(): log-sum-exp is convex: for t in (0, 1) and score vectors a, b over
a non-empty choice set, log ∑ e^(t a + (1 − t) b) ≤ t log ∑ e^a + (1 − t) log ∑ e^b
(Hölder with p = 1/t); not strict concavity or existence of the maximum. -/
theorem lse_convex {n : ℕ} (hn : 0 < n) (a b : Fin n → ℝ) (t : ℝ) (h0 : 0 < t) (h1 : t < 1) :
    Real.log (∑ i, Real.exp (t * a i + (1 - t) * b i)) ≤
      t * Real.log (∑ i, Real.exp (a i)) + (1 - t) * Real.log (∑ i, Real.exp (b i)) := by
  have hne : (univ : Finset (Fin n)).Nonempty := ⟨⟨0, hn⟩, mem_univ _⟩
  have hc : (1 / t).HolderConjugate (1 / (1 - t)) := by
    rw [Real.holderConjugate_iff]
    refine ⟨by rw [lt_div_iff₀ h0]; linarith, by field_simp; ring⟩
  have hH := Real.inner_le_Lp_mul_Lq_of_nonneg univ hc (f := fun i => Real.exp (t * a i))
    (g := fun i => Real.exp ((1 - t) * b i)) (fun i _ => (Real.exp_pos _).le) (fun i _ => (Real.exp_pos _).le)
  have e1 : ∀ i, Real.exp (t * a i) ^ (1 / t) = Real.exp (a i) := fun i => by
    rw [← Real.exp_mul]; congr 1; field_simp
  have e2 : ∀ i, Real.exp ((1 - t) * b i) ^ (1 / (1 - t)) = Real.exp (b i) := fun i => by
    rw [← Real.exp_mul]; congr 1; field_simp [(by linarith : (1 : ℝ) - t ≠ 0)]
  simp only [e1, e2, ← Real.exp_add, one_div_one_div] at hH
  have hA : 0 < ∑ i, Real.exp (a i) := sum_pos (fun i _ => Real.exp_pos _) hne
  have hB : 0 < ∑ i, Real.exp (b i) := sum_pos (fun i _ => Real.exp_pos _) hne
  have hL : 0 < ∑ i, Real.exp (t * a i + (1 - t) * b i) := sum_pos (fun i _ => Real.exp_pos _) hne
  calc Real.log (∑ i, Real.exp (t * a i + (1 - t) * b i))
      ≤ Real.log ((∑ i, Real.exp (a i)) ^ t * (∑ i, Real.exp (b i)) ^ (1 - t)) :=
        Real.log_le_log hL hH
    _ = t * Real.log (∑ i, Real.exp (a i)) + (1 - t) * Real.log (∑ i, Real.exp (b i)) := by
        rw [Real.log_mul (Real.rpow_pos_of_pos hA t).ne' (Real.rpow_pos_of_pos hB _).ne',
          Real.log_rpow hA, Real.log_rpow hB]

/-- smacf(p =), Minkowski p > 1: if |w_s| = |z_s|^(p−1) (w = sign(z)|z|^(p−1)),
∑ x_s w_s ≤ ‖x‖_p ‖z‖_p^(p−1) for every x (Hölder, q = p/(p − 1)); with
z_s w_s = |z_s|^p equality holds at x = z, so the bound supports the norm
at the current configuration; not p = 1 or p = ∞. -/
theorem mink_dual {m : ℕ} (p : ℝ) (hp : 1 < p) (x z w : Fin m → ℝ) (hw : ∀ s, |w s| = |z s| ^ (p - 1)) :
    ∑ s, x s * w s ≤ (∑ s, |x s| ^ p) ^ (1 / p) * ((∑ s, |z s| ^ p) ^ (1 / p)) ^ (p - 1) := by
  have hq : p.HolderConjugate (p / (p - 1)) := by
    rw [Real.holderConjugate_iff]; refine ⟨hp, ?_⟩
    have : p - 1 ≠ 0 := by linarith
    field_simp; ring
  have hH := Real.inner_le_Lp_mul_Lq_of_nonneg univ hq (f := fun s => |x s|) (g := fun s => |w s|)
    (fun s _ => abs_nonneg _) (fun s _ => abs_nonneg _)
  have e1 : ∀ s, |w s| ^ (p / (p - 1)) = |z s| ^ p := fun s => by
    rw [hw, ← Real.rpow_mul (abs_nonneg _)]; congr 1; field_simp [(by linarith : p - 1 ≠ 0)]
  simp only [e1] at hH
  have hS : 0 ≤ ∑ s, |z s| ^ p := sum_nonneg fun s _ => Real.rpow_nonneg (abs_nonneg _) _
  have e2 : (∑ s, |z s| ^ p) ^ (1 / (p / (p - 1))) = ((∑ s, |z s| ^ p) ^ (1 / p)) ^ (p - 1) := by
    rw [← Real.rpow_mul hS]; congr 1; field_simp
  rw [e2] at hH
  calc ∑ s, x s * w s ≤ ∑ s, |x s| * |w s| := sum_le_sum fun s _ => by
        rw [← abs_mul]; exact le_abs_self _
    _ ≤ _ := hH

/-- smacf(p =): with z_s w_s = |z_s|^p, the bound of mink_dual is attained at
x = z (z not all 0): ∑ z_s w_s = ‖z‖_p ‖z‖_p^(p−1). -/
theorem mink_touch {m : ℕ} (p : ℝ) (hp : 1 < p) (z w : Fin m → ℝ) (hzw : ∀ s, z s * w s = |z s| ^ p) :
    ∑ s, z s * w s = (∑ s, |z s| ^ p) ^ (1 / p) * ((∑ s, |z s| ^ p) ^ (1 / p)) ^ (p - 1) := by
  have hS : 0 ≤ ∑ s, |z s| ^ p := sum_nonneg fun s _ => Real.rpow_nonneg (abs_nonneg _) _
  have e : 1 / p + 1 / p * (p - 1) = 1 := by field_simp; ring
  rw [← Real.rpow_mul hS, ← Real.rpow_add' hS (by rw [e]; norm_num), e, Real.rpow_one]
  exact sum_congr rfl fun s _ => hzw s


/-- smacf(p =), 1 ≤ p < 2 (eq. 10): for z with no zero coordinate,
‖x‖_p² ≤ ‖z‖_p^(2−p) ∑ |z_s|^(p−2) x_s², i.e.
(∑|x|^p)^(2/p) ≤ (∑|z|^p)^((2−p)/p) ∑ |z|^(p−2) x² (Hölder with exponents
2/p and 2/(2 − p)); equality at x = z is direct; not p = 2 (identity). -/
theorem mink_quad {m : ℕ} (p : ℝ) (hp1 : 1 ≤ p) (hp2 : p < 2) (x z : Fin m → ℝ) (hz : ∀ s, z s ≠ 0) :
    (∑ s, |x s| ^ p) ^ (2 / p) ≤ (∑ s, |z s| ^ p) ^ ((2 - p) / p) * ∑ s, |z s| ^ (p - 2) * x s ^ 2 := by
  have hp0 : 0 < p := by linarith
  have h2p : 0 < 2 - p := by linarith
  set a := p * (2 - p) / 2
  have hz0 : ∀ s, 0 < |z s| := fun s => abs_pos.2 (hz s)
  have hc : (2 / p).HolderConjugate (2 / (2 - p)) := by
    rw [Real.holderConjugate_iff]
    exact ⟨by rw [lt_div_iff₀ hp0]; linarith, by field_simp; ring⟩
  have hH := Real.inner_le_Lp_mul_Lq_of_nonneg univ hc (f := fun s => |x s| ^ p * |z s| ^ (-a))
    (g := fun s => |z s| ^ a) (fun s _ => by positivity) (fun s _ => by positivity)
  have efg : ∀ s, |x s| ^ p * |z s| ^ (-a) * |z s| ^ a = |x s| ^ p := fun s => by
    rw [mul_assoc, ← Real.rpow_add (hz0 s), neg_add_cancel, Real.rpow_zero, mul_one]
  have ef : ∀ s, (|x s| ^ p * |z s| ^ (-a)) ^ (2 / p) = |z s| ^ (p - 2) * x s ^ 2 := fun s => by
    rw [Real.mul_rpow (by positivity) (by positivity), ← Real.rpow_mul (abs_nonneg _),
      ← Real.rpow_mul (abs_nonneg _), show p * (2 / p) = 2 by field_simp,
      show -a * (2 / p) = p - 2 by simp only [a]; field_simp; ring, Real.rpow_two, sq_abs, mul_comm]
  have eg : ∀ s, (|z s| ^ a) ^ (2 / (2 - p)) = |z s| ^ p := fun s => by
    rw [← Real.rpow_mul (abs_nonneg _), show a * (2 / (2 - p)) = p by simp only [a]; field_simp]
  simp only [efg, ef, eg, one_div_div] at hH
  have hA : 0 ≤ ∑ s, |z s| ^ (p - 2) * x s ^ 2 := sum_nonneg fun s _ => by positivity
  have hB : 0 ≤ ∑ s, |z s| ^ p := sum_nonneg fun s _ => by positivity
  have hL : 0 ≤ ∑ s, |x s| ^ p := sum_nonneg fun s _ => by positivity
  have := Real.rpow_le_rpow hL hH (by positivity : (0 : ℝ) ≤ 2 / p)
  rw [Real.mul_rpow (by positivity) (by positivity), ← Real.rpow_mul hA, ← Real.rpow_mul hB,
    show p / 2 * (2 / p) = 1 by field_simp, Real.rpow_one,
    show (2 - p) / 2 * (2 / p) = (2 - p) / p by field_simp] at this
  linarith

end Crimlab.Hld
