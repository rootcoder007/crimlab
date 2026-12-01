/-
  crimlab: inst/lean/Svc.lean

  Sampling and causal functions of the book packages: ppssmp(), gform(),
  ebwt(), as coded.

    * ppssmp(method = "pivot"/"lpm") .ppduel: both branches keep
      π_a + π_b and E[π_a'] = π_a (duel_lo for s < 1, duel_hi for 1 ≤ s < 2).
    * ppssmp(method = "cube"): the step ps + λ1 v with probability
      λ2/(λ1 + λ2), else ps − λ2 v, has mean ps (cube_mean) and keeps every
      balance total ∑ z π when z'v = 0 (cube_bal).
    * gform(): a solution ψ of the normal equations M ψ = v,
      M = ∑ A(A − π) q q', v = ∑ Y(A − π) q, solves the g-estimating equation
      ∑ (Y − A ψ'q)(A − π) q = 0 (gf_solves).
    * ebwt(): at a zero of the dual gradient ∑ q e^(l'G) G = 0 the
      normalised weights are non-negative, sum to 1 and balance G (eb_mom).

  Not proved here: convexity of the entropy-balancing dual, Lohr's variance
  in svyrat(). The runs-test laws of runtst() are in Runs, Rud and Rud2; the
  law of evfac(), Fisher's method (τ = 1) included, in Tpm2.
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Svc

/-- ppssmp() .ppduel, s = a + b < 1: (s, 0) with probability a/s, else (0, s);
the sum stays s and E[a'] = a; not the order of the duels. -/
theorem duel_lo (a b : ℝ) (hs : 0 < a + b) :
    a / (a + b) * (a + b) + (1 - a / (a + b)) * 0 = a ∧
      a / (a + b) * 0 + (1 - a / (a + b)) * (a + b) = b := by
  constructor <;> field_simp <;> ring

/-- ppssmp() .ppduel, 1 ≤ s = a + b < 2: (1, s − 1) with probability
(1 − b)/(2 − s), else (s − 1, 1); each branch sums to s and E[a'] = a,
E[b'] = b. -/
theorem duel_hi (a b : ℝ) (hs : a + b < 2) :
    (1 - b) / (2 - (a + b)) * 1 + (1 - (1 - b) / (2 - (a + b))) * (a + b - 1) = a ∧
      (1 - b) / (2 - (a + b)) * (a + b - 1) + (1 - (1 - b) / (2 - (a + b))) * 1 = b := by
  have : 2 - (a + b) ≠ 0 := by linarith
  constructor <;> field_simp <;> ring

/-- ppssmp() .ppcube: with λ1, λ2 > 0 the move ps + λ1 v (probability
λ2/(λ1 + λ2)) or ps − λ2 v has mean ps, coordinatewise; not the landing. -/
theorem cube_mean (ps v l1 l2 : ℝ) (h1 : 0 < l1) (h2 : 0 < l2) :
    l2 / (l1 + l2) * (ps + l1 * v) + (1 - l2 / (l1 + l2)) * (ps - l2 * v) = ps := by
  have : l1 + l2 ≠ 0 := by linarith
  field_simp; ring

/-- ppssmp() .ppcube: v in the null space of the constraint rows (∑ z_s v_s = 0)
leaves the balance total ∑ z_s π_s unchanged for any step t v. -/
theorem cube_bal {m : ℕ} (z p v : Fin m → ℝ) (hv : ∑ s, z s * v s = 0) (t : ℝ) :
    ∑ s, z s * (p s + t * v s) = ∑ s, z s * p s := by
  have : ∑ s, z s * (p s + t * v s) = ∑ s, z s * p s + t * ∑ s, z s * v s := by
    rw [mul_sum, ← sum_add_distrib]; apply sum_congr rfl; intro s _; ring
  rw [this, hv, mul_zero, add_zero]

/-- gform() g-estimation: if ψ solves ∑_l M_kl ψ_l = v_k with
M_kl = ∑_i A_i(A_i − π_i) q_ik q_il and v_k = ∑_i Y_i(A_i − π_i) q_ik, then
∑_i (Y_i − A_i ψ'q_i)(A_i − π_i) q_ik = 0 for every k; not the invertibility
or the model for π. -/
theorem gf_solves {n p : ℕ} (Y A pi : Fin n → ℝ) (q : Fin n → Fin p → ℝ) (ψ : Fin p → ℝ)
    (h : ∀ k, ∑ l, (∑ i, A i * (A i - pi i) * q i k * q i l) * ψ l = ∑ i, Y i * (A i - pi i) * q i k)
    (k : Fin p) :
    ∑ i, (Y i - A i * ∑ l, ψ l * q i l) * (A i - pi i) * q i k = 0 := by
  have e2 : ∀ i, (Y i - A i * ∑ l, ψ l * q i l) * (A i - pi i) * q i k =
      Y i * (A i - pi i) * q i k - ∑ l, A i * (A i - pi i) * q i k * q i l * ψ l := by
    intro i
    have : ∑ l, A i * (A i - pi i) * q i k * q i l * ψ l =
        A i * (A i - pi i) * q i k * ∑ l, ψ l * q i l := by
      rw [mul_sum]; apply sum_congr rfl; intro l _; ring
    rw [this]; ring
  rw [sum_congr rfl fun i _ => e2 i, sum_sub_distrib, ← h k, sub_eq_zero]
  simp only [sum_mul]
  exact sum_comm

/-- ebwt(): if the dual gradient vanishes, ∑ q_i e^(s_i) G_i = 0 (s_i = l'G_i),
the weights w_i = q_i e^(s_i)/∑ q e^s (q ≥ 0, some q > 0) are non-negative,
sum to 1 and satisfy the moment constraint ∑ w G = 0; not convexity or
existence of the zero. -/
theorem eb_mom {n : ℕ} (q s G : Fin n → ℝ) (hq : ∀ i, 0 ≤ q i) (hpos : 0 < ∑ i, q i * Real.exp (s i))
    (hg : ∑ i, q i * Real.exp (s i) * G i = 0) :
    (∀ i, 0 ≤ q i * Real.exp (s i) / ∑ j, q j * Real.exp (s j)) ∧
      ∑ i, q i * Real.exp (s i) / ∑ j, q j * Real.exp (s j) = 1 ∧
      ∑ i, q i * Real.exp (s i) / (∑ j, q j * Real.exp (s j)) * G i = 0 := by
  refine ⟨fun i => div_nonneg (mul_nonneg (hq i) (Real.exp_pos _).le) hpos.le,
    by rw [← sum_div, div_self hpos.ne'], ?_⟩
  simp only [div_mul_eq_mul_div, ← sum_div, hg, zero_div]

end Crimlab.Svc
