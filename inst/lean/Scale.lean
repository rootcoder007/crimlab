/-
  crimlab: inst/lean/Scale.lean

  Scaling of votes and distances (dblctr(), cmdsf(), mdsfit(), nomutl(),
  nompr(), nomll(), irtlik(), smacf(), unfstr()).

    * Double centring b(i, j) = -(d(i, j) - r(i) - r(j) + g) / 2, r the row
      means and g the grand mean of the squared distances d, gives rows
      that sum to 0; and for points x on a line with mean 0, d(i, j) =
      (x(i) - x(j))^2, it gives the products x(i) x(j): classical scaling
      recovers the configuration from its distances.
    * The share max(lambda_k, 0) / sum |lambda| of an eigenvalue lies in
      [0, 1], and the shares together are at most 1.
    * The NOMINATE utility beta exp(-s / 2), s a weighted squared distance,
      lies in (0, beta]; the logistic probabilities of a yea and a nay sum
      to 1.
    * A Bernoulli log-likelihood sum y log q + (1 - y) log(1 - q) with q
      in (0, 1) is at most 0.
    * A stress, a weighted sum of squared differences between fitted and
      given distances, is not negative and is 0 for an exact fit.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Scale

variable {n : ℕ}

/-- The double-centred matrix of d. -/
def dc (d : Fin n → Fin n → ℝ) (i j : Fin n) : ℝ :=
  -(d i j - (∑ k, d i k) / n - (∑ k, d j k) / n + (∑ k, ∑ l, d k l) / (n * n)) / 2

/-- Every row of a double-centred matrix sums to 0. -/
theorem dc_row_sum (d : Fin n → Fin n → ℝ) (i : Fin n) (hn : 0 < n) : ∑ j, dc d i j = 0 := by
  have h : (n : ℝ) ≠ 0 := by positivity
  unfold dc
  rw [← Finset.sum_div, Finset.sum_neg_distrib]
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul, ← Finset.sum_div]
  field_simp
  ring

/-- For points on a line with mean 0, the squared distances from point i
sum to n x(i)^2 + sum x^2. -/
theorem sqdist_row (x : Fin n → ℝ) (i : Fin n) (h0 : ∑ j, x j = 0) :
    ∑ j, (x i - x j) ^ 2 = n * x i ^ 2 + ∑ j, x j ^ 2 := by
  have e : ∀ j, (x i - x j) ^ 2 = x i ^ 2 - 2 * x i * x j + x j ^ 2 := fun j => by ring
  simp_rw [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, h0]
  simp

/-- Double centring the squared distances of points on a line with mean 0
gives their products: classical scaling recovers the configuration. -/
theorem dc_gram (x : Fin n → ℝ) (i j : Fin n) (hn : 0 < n) (h0 : ∑ k, x k = 0) :
    dc (fun a b => (x a - x b) ^ 2) i j = x i * x j := by
  have h : (n : ℝ) ≠ 0 := by positivity
  unfold dc
  have g : ∑ k, ∑ l, (x k - x l) ^ 2 = 2 * n * ∑ l, x l ^ 2 := by
    simp_rw [fun k => sqdist_row x k h0, Finset.sum_add_distrib, ← Finset.mul_sum]
    simp
    ring
  rw [sqdist_row x i h0, sqdist_row x j h0, g]
  field_simp
  ring

/-- The share of one eigenvalue lies in [0, 1]. -/
theorem eig_share_mem {k : ℕ} (lam : Fin k → ℝ) (i : Fin k) (h : 0 < ∑ l, |lam l|) :
    0 ≤ max (lam i) 0 / ∑ l, |lam l| ∧ max (lam i) 0 / ∑ l, |lam l| ≤ 1 := by
  constructor
  · exact div_nonneg (le_max_right _ _) h.le
  · rw [div_le_one h]
    calc max (lam i) 0 ≤ |lam i| := max_le (le_abs_self _) (abs_nonneg _)
      _ ≤ ∑ l, |lam l| := Finset.single_le_sum (fun l _ => abs_nonneg (lam l)) (Finset.mem_univ i)

/-- The shares of all eigenvalues together are at most 1. -/
theorem eig_share_sum {k : ℕ} (lam : Fin k → ℝ) (h : 0 < ∑ l, |lam l|) :
    ∑ i, max (lam i) 0 / ∑ l, |lam l| ≤ 1 := by
  rw [← Finset.sum_div, div_le_one h]
  exact Finset.sum_le_sum fun i _ => max_le (le_abs_self _) (abs_nonneg _)

/-- The Gaussian utility beta exp(-s / 2) of a squared distance s from 0
lies in (0, beta]. -/
theorem utility_mem (beta s : ℝ) (hb : 0 < beta) (hs : 0 ≤ s) :
    0 < beta * Real.exp (-s / 2) ∧ beta * Real.exp (-s / 2) ≤ beta := by
  have h1 : Real.exp (-s / 2) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have h2 := Real.exp_pos (-s / 2)
  constructor
  · positivity
  · nlinarith

/-- The logistic probabilities of a yea and of a nay sum to 1. -/
theorem yea_nay (u : ℝ) : 1 / (1 + Real.exp (-u)) + 1 / (1 + Real.exp u) = 1 := by
  have h1 := Real.exp_pos u
  have h2 := Real.exp_pos (-u)
  have h3 : Real.exp u * Real.exp (-u) = 1 := by rw [← Real.exp_add]; simp
  field_simp
  nlinarith

/-- One term of a Bernoulli log-likelihood is at most 0. -/
theorem bern_term (y q : ℝ) (hy0 : 0 ≤ y) (hy1 : y ≤ 1) (hq0 : 0 < q) (hq1 : q < 1) :
    y * Real.log q + (1 - y) * Real.log (1 - q) ≤ 0 := by
  have a : Real.log q ≤ 0 := Real.log_nonpos hq0.le hq1.le
  have b : Real.log (1 - q) ≤ 0 := Real.log_nonpos (by linarith) (by linarith)
  nlinarith [mul_nonneg hy0 (neg_nonneg.mpr a), mul_nonneg (sub_nonneg.mpr hy1) (neg_nonneg.mpr b)]

/-- A Bernoulli log-likelihood is at most 0, so the geometric mean
probability exp(LL / N) is at most 1. -/
theorem bern_ll {m : ℕ} (y q : Fin m → ℝ) (hy0 : ∀ i, 0 ≤ y i) (hy1 : ∀ i, y i ≤ 1)
    (hq0 : ∀ i, 0 < q i) (hq1 : ∀ i, q i < 1) :
    ∑ i, (y i * Real.log (q i) + (1 - y i) * Real.log (1 - q i)) ≤ 0 :=
  Finset.sum_nonpos fun i _ => bern_term (y i) (q i) (hy0 i) (hy1 i) (hq0 i) (hq1 i)

/-- A stress with weights from 0 is not negative. -/
theorem stress_nonneg {m : ℕ} (w dhat delta : Fin m → ℝ) (hw : ∀ p, 0 ≤ w p) :
    0 ≤ ∑ p, w p * (dhat p - delta p) ^ 2 :=
  Finset.sum_nonneg fun p _ => mul_nonneg (hw p) (sq_nonneg _)

/-- A configuration that reproduces every given distance has stress 0. -/
theorem stress_exact {m : ℕ} (w delta : Fin m → ℝ) : ∑ p, w p * (delta p - delta p) ^ 2 = 0 := by
  simp

end Crimlab.Scale
