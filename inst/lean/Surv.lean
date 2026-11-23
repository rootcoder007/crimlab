/-
  crimlab: inst/lean/Surv.lean

  Hazard regression and competing risks (coxphr(), cmprk()).

    * For one event time with d events whose covariates sum to c and a
      risk set of covariates x, the Breslow term c b - d log sum exp(x b)
      has the derivative c - d (sum x exp(x b)) / (sum exp(x b)): the
      score the Newton steps use. At b = 0 the weighted mean is the plain
      mean of the risk set, so the score is observed less expected: for a
      0/1 covariate, the numerator of the log-rank test.
    * Adding a constant to the covariate leaves the term unchanged: the
      partial likelihood has no intercept to estimate.
    * The increments of Breslow's baseline hazard are not negative.
    * Aalen-Johansen: with S(j) = S(j-1) (1 - d(j) / n(j)) and
      F_k(j) = F_k(j-1) + S(j-1) d_k(j) / n(j), d = sum_k d_k, the
      cumulative incidences and the survival sum to 1 at every time.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Surv

variable {n : ℕ}

/-- The derivative of the Breslow term of one event time. -/
theorem breslow_score (x : Fin n → ℝ) (c d b : ℝ) (hn : 0 < n) :
    HasDerivAt (fun t => c * t - d * Real.log (∑ i, Real.exp (x i * t)))
      (c - d * ((∑ i, x i * Real.exp (x i * b)) / ∑ i, Real.exp (x i * b))) b := by
  have h1 : ∀ i ∈ (Finset.univ : Finset (Fin n)),
      HasDerivAt (fun t => Real.exp (x i * t)) (x i * Real.exp (x i * b)) b := by
    intro i _
    have := ((hasDerivAt_id b).const_mul (x i)).exp
    simpa [mul_comm] using this
  have h2 := HasDerivAt.fun_sum h1
  have hpos : 0 < ∑ i, Real.exp (x i * b) :=
    Finset.sum_pos (fun i _ => Real.exp_pos _) ⟨⟨0, hn⟩, Finset.mem_univ _⟩
  have h3 := (h2.log hpos.ne').const_mul d
  have h4 := ((hasDerivAt_id b).const_mul c).sub h3
  convert h4 using 1
  · funext t
    simp
  · simp

/-- At b = 0 the weighted mean of the risk set is its plain mean: the
score is the events' covariate total less d times the mean at risk. -/
theorem score_null (x : Fin n → ℝ) :
    (∑ i, x i * Real.exp (x i * 0)) / ∑ i, Real.exp (x i * 0) = (∑ i, x i) / n := by
  simp

/-- For a 0/1 covariate with n1 of the n at risk in group 1 and o1 of the
d events there, the score at 0 is observed less expected, o1 - d n1 / n. -/
theorem logrank_num (o1 d n1 nn : ℝ) : o1 - d * (n1 / nn) = o1 - d * n1 / nn := by
  ring

/-- Adding a constant a to the covariate leaves the Breslow term
unchanged. -/
theorem breslow_shift (x : Fin n → ℝ) (d a b : ℝ) (cD : ℝ) (hn : 0 < n) :
    (cD + d * a) * b - d * Real.log (∑ i, Real.exp ((x i + a) * b)) =
      cD * b - d * Real.log (∑ i, Real.exp (x i * b)) := by
  have hpos : 0 < ∑ i, Real.exp (x i * b) :=
    Finset.sum_pos (fun i _ => Real.exp_pos _) ⟨⟨0, hn⟩, Finset.mem_univ _⟩
  have e : ∑ i, Real.exp ((x i + a) * b) = Real.exp (a * b) * ∑ i, Real.exp (x i * b) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by rw [← Real.exp_add]; ring_nf
  rw [e, Real.log_mul (Real.exp_pos _).ne' hpos.ne', Real.log_exp]
  ring

/-- Aalen-Johansen: the cumulative incidences of the K causes and the
all-cause survival sum to 1 at every event time. -/
theorem aj_sum {K : ℕ} (S : ℕ → ℝ) (F : Fin K → ℕ → ℝ) (dk : Fin K → ℕ → ℝ) (nr : ℕ → ℝ)
    (hS0 : S 0 = 1) (hF0 : ∀ k, F k 0 = 0)
    (hS : ∀ j, S (j + 1) = S j * (1 - (∑ k, dk k j) / nr j))
    (hF : ∀ k j, F k (j + 1) = F k j + S j * dk k j / nr j) (j : ℕ) :
    S j + ∑ k, F k j = 1 := by
  induction j with
  | zero => simp [hS0, hF0]
  | succ j ih =>
    rw [hS j]
    simp_rw [hF _ j]
    rw [Finset.sum_add_distrib, ← Finset.sum_div, ← Finset.mul_sum]
    linear_combination ih

/-- A cumulative incidence does not fall from one event time to the next
while survival, events and the number at risk are not negative. -/
theorem cif_mono (Fk S d nr : ℝ) (hS : 0 ≤ S) (hd : 0 ≤ d) (hn : 0 ≤ nr) :
    Fk ≤ Fk + S * d / nr := by
  have : 0 ≤ S * d / nr := by positivity
  linarith

/-- An increment d / sum r of Breslow's baseline hazard, d events over the
summed relative risks exp(x b) of those at risk, is not negative. -/
theorem breslow_incr_nonneg (x : Fin n → ℝ) (d b : ℝ) (hd : 0 ≤ d) :
    0 ≤ d / ∑ i, Real.exp (x i * b) :=
  div_nonneg hd (Finset.sum_nonneg fun i _ => (Real.exp_pos _).le)

end Crimlab.Surv
