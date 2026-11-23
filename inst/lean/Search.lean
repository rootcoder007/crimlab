/-
  crimlab: inst/lean/Search.lean

  Search theory as srchpod(), srchscs(), optcrcsrch() and opteffort()
  compute it (Koopman 1956).

    * Random search detects with probability 1 - exp(-C) at coverage C:
      in [0, 1), rising with C, and never above the definite range law
      min(C, 1). The M-Beta law 1 - (1 - M)^(C / M) joins the linear part
      at C = M and stays in [0, 1].
    * The probability of success sum POC POD is at most sum POC; the
      update POC (1 - POD) / (1 - POS) after a failed search keeps a total
      of 1 when the prior total is 1; the cumulative detection
      1 - prod(1 - POD) lies in [0, 1].
    * The optimal circle succeeds with probability 1 - (1 + u) exp(-u), in
      [0, 1).
    * The optimal effort z = (A / W) log(r / lambda), r = POC W / A, is not
      negative where r >= lambda and leaves every searched cell with the
      same marginal rate of detection, lambda.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Search

/-- Random search: 1 - exp(-C) lies in [0, 1) for coverage from 0. -/
theorem pod_random_mem (C : ℝ) (hC : 0 ≤ C) :
    0 ≤ 1 - Real.exp (-C) ∧ 1 - Real.exp (-C) < 1 := by
  have h1 : Real.exp (-C) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have h2 := Real.exp_pos (-C)
  constructor <;> linarith

/-- Random search detects more at a larger coverage. -/
theorem pod_random_mono {C D : ℝ} (h : C ≤ D) : 1 - Real.exp (-C) ≤ 1 - Real.exp (-D) := by
  have : Real.exp (-D) ≤ Real.exp (-C) := Real.exp_le_exp.mpr (by linarith)
  linarith

/-- Random search never detects more than the definite range law
min(C, 1). -/
theorem pod_random_le_definite (C : ℝ) : 1 - Real.exp (-C) ≤ min C 1 := by
  have h1 := Real.add_one_le_exp (-C)
  have h2 := Real.exp_pos (-C)
  exact le_min (by linarith) (by linarith)

/-- The M-Beta law joins its linear part at C = M. -/
theorem pod_mbeta_join (M : ℝ) (hM : M ≠ 0) : 1 - (1 - M) ^ (M / M) = M := by
  rw [div_self hM, Real.rpow_one]
  ring

/-- The M-Beta law lies in [0, 1]. -/
theorem pod_mbeta_mem (M C : ℝ) (h0 : 0 < M) (h1 : M ≤ 1) (hC : 0 ≤ C) :
    0 ≤ 1 - (1 - M) ^ (C / M) ∧ 1 - (1 - M) ^ (C / M) ≤ 1 := by
  have hb : 0 ≤ 1 - M := by linarith
  have he : 0 ≤ C / M := by positivity
  have h2 : (1 - M) ^ (C / M) ≤ 1 := Real.rpow_le_one hb (by linarith) he
  have h3 : 0 ≤ (1 - M) ^ (C / M) := Real.rpow_nonneg hb _
  constructor <;> linarith

/-- The probability of success is at most the probability of containment. -/
theorem pos_le_poc {k : ℕ} (poc pod : Fin k → ℝ) (hc : ∀ i, 0 ≤ poc i) (hd : ∀ i, pod i ≤ 1) :
    ∑ i, poc i * pod i ≤ ∑ i, poc i :=
  Finset.sum_le_sum fun i _ => by nlinarith [hc i, hd i]

/-- After a failed search the updated containment probabilities total 1
when the prior ones do. -/
theorem posterior_sum {k : ℕ} (poc pod : Fin k → ℝ) (h1 : ∑ i, poc i = 1)
    (hs : ∑ i, poc i * pod i ≠ 1) :
    ∑ i, poc i * (1 - pod i) / (1 - ∑ j, poc j * pod j) = 1 := by
  have h : 1 - ∑ j, poc j * pod j ≠ 0 := sub_ne_zero.mpr (Ne.symm hs)
  rw [← Finset.sum_div]
  have : ∑ i, poc i * (1 - pod i) = 1 - ∑ j, poc j * pod j := by
    simp_rw [mul_sub, mul_one, Finset.sum_sub_distrib, h1]
  rw [this, div_self h]

/-- The cumulative detection 1 - prod(1 - POD) over searches lies in
[0, 1]. -/
theorem cum_pod_mem {k : ℕ} (pod : Fin k → ℝ) (h0 : ∀ s, 0 ≤ pod s) (h1 : ∀ s, pod s ≤ 1) :
    0 ≤ 1 - ∏ s, (1 - pod s) ∧ 1 - ∏ s, (1 - pod s) ≤ 1 := by
  have hp : 0 ≤ ∏ s, (1 - pod s) := Finset.prod_nonneg fun s _ => by linarith [h1 s]
  have hq : ∏ s, (1 - pod s) ≤ 1 :=
    Finset.prod_le_one₀ (fun s _ => by linarith [h1 s]) fun s _ => by linarith [h0 s]
  constructor <;> linarith

/-- The optimal circle succeeds with probability 1 - (1 + u) exp(-u), in
[0, 1). -/
theorem circle_mem (u : ℝ) (hu : 0 ≤ u) :
    0 ≤ 1 - (1 + u) * Real.exp (-u) ∧ 1 - (1 + u) * Real.exp (-u) < 1 := by
  have h1 := Real.add_one_le_exp u
  have h2 := Real.exp_pos (-u)
  have h3 : Real.exp u * Real.exp (-u) = 1 := by rw [← Real.exp_add]; simp
  constructor
  · nlinarith
  · nlinarith

/-- The optimal effort in a cell is not negative where the cell's rate r
is at least lambda. -/
theorem effort_nonneg (A W r lam : ℝ) (hA : 0 < A) (hW : 0 < W) (hl : 0 < lam) (h : lam ≤ r) :
    0 ≤ A / W * Real.log (r / lam) :=
  mul_nonneg (by positivity) (Real.log_nonneg (by rw [le_div_iff₀ hl]; linarith))

/-- At the optimal effort z = (A / W) log(r / lambda) the marginal rate of
detection r exp(-W z / A) is lambda in every searched cell. -/
theorem effort_equalises (A W r lam : ℝ) (hA : 0 < A) (hW : 0 < W) (hl : 0 < lam) (hr : 0 < r) :
    r * Real.exp (-(W * (A / W * Real.log (r / lam)) / A)) = lam := by
  have e : -(W * (A / W * Real.log (r / lam)) / A) = Real.log (lam / r) := by
    rw [Real.log_div hr.ne' hl.ne', Real.log_div hl.ne' hr.ne']
    field_simp
    ring
  rw [e, Real.exp_log (by positivity)]
  field_simp

end Crimlab.Search
