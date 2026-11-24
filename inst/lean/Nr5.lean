/-
  crimlab: inst/lean/Nr5.lean

  The draws of cxsim() (R's rbinom, rnbinom(size, mu =), rpois and
  sample(prob =), as the C++ port of the cxsim branch draws them) and the
  forest forecasts of predict.rfcls() (used by rfprd()).

    * rbinom: for p > 1/2 the code draws with 1 - p and reports n - x; the
      binomial probabilities agree: P(n - X = k) under 1 - p equals
      P(X = k) under p.
    * rnbinom(size, mu): a Poisson draw at a gamma mean of shape size and
      scale mu/size has mean mu and variance mu + mu^2/size.
    * rpois (mu < 10): the inversion table p_k = p_(k-1) mu/k from exp(-mu)
      holds the Poisson probabilities, and its running sum the
      distribution function.
    * sample(prob =): the scaled probabilities sum to 1; the alias table
      starts from n p_i, which total n.
    * predict.rfcls(type = "clogit"): the centred log votes sum to 0, do
      not change when the votes are rescaled, and keep the order of the
      votes.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Nr5

open Finset

/-- cxsim() (rbinom): the reflection the code uses for p > 1/2:
C(n, n - k) (1 - p)^(n - k) (1 - (1 - p))^(n - (n - k)) = C(n, k) p^k (1 - p)^(n - k). -/
theorem binom_refl (n k : ℕ) (hk : k ≤ n) (p : ℝ) :
    (n.choose (n - k) : ℝ) * (1 - p) ^ (n - k) * (1 - (1 - p)) ^ (n - (n - k)) =
      n.choose k * p ^ k * (1 - p) ^ (n - k) := by
  rw [Nat.sub_sub_self hk, Nat.choose_symm hk, sub_sub_cancel]
  ring

/-- cxsim() (rnbinom(size, mu =)): the gamma mean of shape size and scale
mu/size has mean size (mu/size) = mu, and the Poisson mixture has variance
E G + Var G = mu + mu^2/size (NB2, theta = size). -/
theorem nb_moments (size mu : ℝ) (hs : 0 < size) :
    size * (mu / size) = mu ∧ size * (mu / size) + size * (mu / size) ^ 2 = mu + mu ^ 2 / size := by
  have h : size ≠ 0 := hs.ne'
  constructor
  · field_simp
  · field_simp

/-- cxsim() (rpois, mu < 10): the table recursion p_0 = exp(-mu),
p_k = p_(k-1) mu/k. -/
def pt (mu : ℝ) : ℕ → ℝ
  | 0 => Real.exp (-mu)
  | k + 1 => pt mu k * (mu / (k + 1))

/-- cxsim() (rpois): the table holds the Poisson probabilities. -/
theorem pt_eq (mu : ℝ) (k : ℕ) : pt mu k = Real.exp (-mu) * mu ^ k / k.factorial := by
  induction k with
  | zero => simp [pt]
  | succ k ih =>
    rw [pt, ih, Nat.factorial_succ]
    push_cast
    field_simp
    ring

/-- cxsim() (rpois): the running sum q_k of the table is the distribution
function sum_(i <= k) exp(-mu) mu^i / i!, which does not fall with k for
mu >= 0. -/
theorem pt_cdf (mu : ℝ) (hmu : 0 ≤ mu) (k : ℕ) :
    ∑ i ∈ range (k + 1), pt mu i = ∑ i ∈ range (k + 1), Real.exp (-mu) * mu ^ i / i.factorial ∧
      ∑ i ∈ range (k + 1), pt mu i ≤ ∑ i ∈ range (k + 2), pt mu i := by
  refine ⟨sum_congr rfl fun i _ => pt_eq mu i, ?_⟩
  rw [sum_range_succ _ (k + 1), pt_eq]
  have : 0 ≤ Real.exp (-mu) * mu ^ (k + 1) / ((k + 1).factorial : ℝ) := by positivity
  linarith

/-- cxsim() (sample(prob =)): the probabilities scaled by their total sum
to 1. -/
theorem norm_sum {n : ℕ} (p : Fin n → ℝ) (hs : 0 < ∑ i, p i) : ∑ i, p i / ∑ j, p j = 1 := by
  rw [← sum_div, div_self hs.ne']

/-- cxsim() (sample(prob =), Walker's alias method): the starting values
q_i = n p_i of the table total n. -/
theorem alias_tot {n : ℕ} (p : Fin n → ℝ) (h1 : ∑ i, p i = 1) : ∑ i, p i * n = n := by
  rw [← sum_mul, h1, one_mul]

/-- predict.rfcls(type = "clogit"): the centred logits l_k - mean(l) sum to
0. -/
theorem clog_sum {K : ℕ} (hK : 0 < K) (l : Fin K → ℝ) : ∑ k, (l k - (∑ j, l j) / K) = 0 := by
  have hK' : (K : ℝ) ≠ 0 := by positivity
  rw [sum_sub_distrib]
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [mul_div_cancel₀ _ hK', sub_self]

/-- predict.rfcls(type = "clogit"): rescaling the votes by c > 0 (counts
or shares) leaves the centred logits unchanged. -/
theorem clog_scale {K : ℕ} (v : Fin K → ℝ) (hv : ∀ k, 0 < v k) (c : ℝ) (hc : 0 < c) (k : Fin K) :
    Real.log (c * v k) - (∑ j, Real.log (c * v j)) / K = Real.log (v k) - (∑ j, Real.log (v j)) / K := by
  rcases Nat.eq_zero_or_pos K with hK | hK
  · subst hK
    exact k.elim0
  have hK' : (K : ℝ) ≠ 0 := by positivity
  simp only [Real.log_mul hc.ne' (hv _).ne', sum_add_distrib, sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  field_simp
  ring

/-- predict.rfcls(): the centred logits keep the order of the votes, so the
class with most votes has the largest centred logit. -/
theorem clog_order (va vb m : ℝ) (ha : 0 < va) (h : va ≤ vb) : Real.log va - m ≤ Real.log vb - m := by
  have := Real.log_le_log ha h
  linarith

end Crimlab.Nr5
