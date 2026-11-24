/-
  crimlab: inst/lean/Sir.lean

  Read from the C kernels of spsir() and jtcal().

    * spsir(): the derivatives -beta a f, beta a f - gamma b and gamma b of
      the susceptible, infected and removed shares sum to 0, so every
      Runge-Kutta stage, and hence each RK4 step the code takes, keeps
      S + I + R of each area unchanged.
    * jtcal(refl = TRUE): with a symmetric kernel K the reflected density
      sum (K((t - d)/h) + K((t + d)/h)) / (h W) takes the same value at t
      and -t: the mass the plain estimate puts below 0 is folded back.
    * rdloc(): the triangular weight max(1 - |u|, 0) lies in [0, 1], is 0
      from |u| = 1 on and is symmetric; the Epanechnikov weight
      max(0.75 (1 - u^2), 0) lies in [0, 3/4].
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Sir

open Finset

/-- spsir(): the three derivatives of an area sum to 0. -/
theorem deriv_sum (beta gamma a f b : ℝ) :
    -beta * a * f + (beta * a * f - gamma * b) + gamma * b = 0 := by ring

/-- spsir(): an RK4 step whose four stages each have derivatives summing
to 0 keeps S + I + R. -/
theorem rk_conserve (s i r dt : ℝ) (ks ki kr : Fin 4 → ℝ) (h : ∀ q, ks q + ki q + kr q = 0) :
    (s + dt * (ks 0 + 2 * ks 1 + 2 * ks 2 + ks 3) / 6) +
      (i + dt * (ki 0 + 2 * ki 1 + 2 * ki 2 + ki 3) / 6) +
      (r + dt * (kr 0 + 2 * kr 1 + 2 * kr 2 + kr 3) / 6) = s + i + r := by
  have h0 := h 0; have h1 := h 1; have h2 := h 2; have h3 := h 3
  linear_combination dt / 6 * h0 + dt / 3 * h1 + dt / 3 * h2 + dt / 6 * h3

/-- jtcal(refl = TRUE): with K even the reflected estimate is even in t. -/
theorem refl_even {m : ℕ} (K : ℝ → ℝ) (hK : ∀ u, K (-u) = K u) (d : Fin m → ℝ) (h W t : ℝ) :
    (∑ i, (K ((-t - d i) / h) + K ((-t + d i) / h))) / (h * W) =
      (∑ i, (K ((t - d i) / h) + K ((t + d i) / h))) / (h * W) := by
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [show (-t - d i) / h = -((t + d i) / h) by ring, show (-t + d i) / h = -((t - d i) / h) by ring,
    hK, hK, add_comm]

/-- rdloc(kern = "tri"): the weight lies in [0, 1], vanishes from |u| = 1
on and is symmetric in u. -/
theorem tri_mem (u : ℝ) :
    (0 ≤ max (1 - |u|) 0 ∧ max (1 - |u|) 0 ≤ 1) ∧ (1 ≤ |u| → max (1 - |u|) 0 = 0) ∧
      max (1 - |-u|) 0 = max (1 - |u|) 0 := by
  refine ⟨⟨le_max_right _ _, max_le (by linarith [abs_nonneg u]) zero_le_one⟩, fun h => ?_, by rw [abs_neg]⟩
  exact max_eq_right (by linarith)

/-- rdloc(kern = "epa"): the weight lies in [0, 3/4]. -/
theorem epa_mem (u : ℝ) : 0 ≤ max (0.75 * (1 - u ^ 2)) 0 ∧ max (0.75 * (1 - u ^ 2)) 0 ≤ 3 / 4 :=
  ⟨le_max_right _ _, max_le (by nlinarith [sq_nonneg u]) (by norm_num)⟩

end Crimlab.Sir
