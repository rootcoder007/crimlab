/-
  crimlab: inst/lean/Que.lean

  Queueing and change-point functions of the book packages: mgq(), bdq(),
  jacknw(), fluidq(), qsamp(), cpelt(), prepri(), as coded.

    * mgq(): with c = 1 the recursion of .w6erc gives P(wait) = r (mg_pw1),
      and the Allen-Cunneen wait with ca2 = 1 is the Pollaczek-Khinchine
      λ E[S²] / (2(1 − ρ)) (mg_pk).
    * bdq(): beyond N0 the law p ρ^(n − N0) has tail mass p/(1 − ρ) for
      0 ≤ ρ < 1 (bd_tail).
    * jacknw(): with I − R invertible, λ = γ (I − R)⁻¹ solves λ = γ + λ R
      and is its only solution (jk_sol).
    * fluidq(): on a linear piece the trapezoid (b − a)(Q_a + Q_b)/2 is the
      exact integral (fl_trap).
    * qsamp(c = 1): U_{n+1} = max(D_n, A_{n+1}) is Lindley's
      W_{n+1} = max(W_n + S_n − T_n, 0) (lindley).
    * cpelt(): a candidate s dropped at t (F(s) + C(s..t) > F(t)) loses to t
      at every later T when costs are superadditive (pelt_prune).
    * prepri(): with one class the formula is the Pollaczek-Khinchine L
      (pp_one).

  Not proved here: convexity of the M/M/c mean queue in c (erlcost(),
  Dyer and Proll 1977), λ ≥ γ entrywise (Neumann series), the
  time-average identity ∫ N = ∑ W of qsamp(), the normalisation of bdq().
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Que

/-- mgq() .w6erc, c = 1: b = r·1/(1 + r·1), then P(wait) = b/(1 − r(1 − b)) = r
(r ≥ 0); not c > 1. -/
theorem mg_pw1 (r : ℝ) (hr : 0 ≤ r) :
    (r * 1 / (1 + r * 1)) / (1 - r / 1 * (1 - r * 1 / (1 + r * 1))) = r := by
  have : (1 : ℝ) + r ≠ 0 := by linarith
  field_simp; ring

/-- mgq(c = 1, ca2 = 1): (1 + cs2)/2 · ρ/(1 − ρ)/μ with ρ = λ/μ equals the
Pollaczek-Khinchine mean wait λ E[S²]/(2(1 − ρ)), E[S²] = (1 + cs2)/μ². -/
theorem mg_pk (lam mu cs2 : ℝ) (hmu : mu ≠ 0) (hr : lam / mu ≠ 1) :
    (1 + cs2) / 2 * (lam / mu) / (1 * (1 - lam / mu)) / mu =
      lam * ((1 + cs2) / mu ^ 2) / (2 * (1 - lam / mu)) := by
  have : 1 - lam / mu ≠ 0 := sub_ne_zero.mpr (Ne.symm hr)
  field_simp

/-- bdq(): the geometric tail ∑_{k ≥ 0} p ρ^k of the state law beyond N0 has
mass p/(1 − ρ) for 0 ≤ ρ < 1; not bdq()'s finite-source branch. -/
theorem bd_tail (p ρ : ℝ) (h0 : 0 ≤ ρ) (h1 : ρ < 1) : ∑' k : ℕ, p * ρ ^ k = p / (1 - ρ) := by
  rw [tsum_mul_left, tsum_geometric_of_lt_one h0 h1, div_eq_mul_inv]

/-- jacknw(): if I − R is invertible, λ = γ (I − R)⁻¹ satisfies λ = γ + λ R,
and any μ with μ = γ + μ R equals it; not λ ≥ γ. -/
theorem jk_sol {n : ℕ} (R : Matrix (Fin n) (Fin n) ℝ) (γ : Fin n → ℝ) (h : IsUnit (1 - R).det) :
    Matrix.vecMul γ (1 - R)⁻¹ = γ + Matrix.vecMul (Matrix.vecMul γ (1 - R)⁻¹) R ∧
      ∀ μ, μ = γ + Matrix.vecMul μ R → μ = Matrix.vecMul γ (1 - R)⁻¹ := by
  have key : ∀ μ : Fin n → ℝ, μ = γ + Matrix.vecMul μ R ↔ Matrix.vecMul μ (1 - R) = γ := by
    intro μ
    rw [Matrix.vecMul_sub, Matrix.vecMul_one]
    constructor <;> intro e
    · nth_rewrite 1 [e]; abel
    · rw [← e]; abel
  refine ⟨(key _).2 ?_, fun μ hμ => ?_⟩
  · rw [Matrix.vecMul_vecMul, Matrix.nonsing_inv_mul _ h, Matrix.vecMul_one]
  · have e := (key μ).1 hμ
    rw [← e, Matrix.vecMul_vecMul, Matrix.mul_nonsing_inv _ h, Matrix.vecMul_one]

/-- fluidq(): on a piece where Q runs linearly from Q_a at a to Q_b at b,
∫_a^b Q = (b − a)(Q_a + Q_b)/2, the trapezoid the code sums; not the
vertex construction. -/
theorem fl_trap (a b qa qb : ℝ) (hab : a ≠ b) :
    ∫ x in a..b, (qa + (qb - qa) * (x - a) / (b - a)) = (b - a) * (qa + qb) / 2 := by
  have hb : b - a ≠ 0 := sub_ne_zero.mpr (Ne.symm hab)
  have e : (fun x => qa + (qb - qa) * (x - a) / (b - a)) =
      fun x => (qa - (qb - qa) * a / (b - a)) + (qb - qa) / (b - a) * x := by
    funext x; field_simp; ring
  rw [e, intervalIntegral.integral_add (f := fun _ => qa - (qb - qa) * a / (b - a))
    (g := fun x => (qb - qa) / (b - a) * x) intervalIntegrable_const
    (intervalIntegral.intervalIntegrable_id.const_mul _),
    intervalIntegral.integral_const, intervalIntegral.integral_const_mul, integral_id, smul_eq_mul]
  field_simp; ring

/-- qsamp(c = 1): with D_n = U_n + S_n and U_{n+1} = max(D_n, A_{n+1}), the wait
W_{n+1} = U_{n+1} − A_{n+1} is max(W_n + S_n − T_n, 0), W_n = U_n − A_n,
T_n = A_{n+1} − A_n (Lindley); not c > 1. -/
theorem lindley (U A S A' : ℝ) :
    max (U + S) A' - A' = max ((U - A) + S - (A' - A)) 0 := by
  rw [← max_sub_sub_right, sub_self]; congr 1; ring

/-- cpelt(): if s was dropped at t, F(s) + C(s..t) > F(t), and costs satisfy
C(s..T) ≥ C(s..t) + C(t..T), then at every T > t the candidate s costs
more than t, so pruning never drops the optimal last change. -/
theorem pelt_prune (Fs Ft Cst CsT CtT pen : ℝ) (hp : Fs + Cst > Ft) (hc : CsT ≥ Cst + CtT) :
    Fs + CsT + pen > Ft + CtT + pen := by linarith

/-- prepri(), one class: ρ/(1 − 0) + λ(λ E[S²])/(2(1 − 0)(1 − ρ)) is the
Pollaczek-Khinchine L = ρ + λ² E[S²]/(2(1 − ρ)). -/
theorem pp_one (lam rho es2 : ℝ) :
    rho / (1 - 0) + lam * (lam * es2) / (2 * (1 - 0) * (1 - rho)) =
      rho + lam ^ 2 * es2 / (2 * (1 - rho)) := by
  ring

end Crimlab.Que
