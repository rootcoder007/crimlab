/-
  crimlab: inst/lean/Central.lean

  Centrality and components (ntcls(), ntbtw(), ntevc(), ntcmp(), coofg()).

    * Normalised closeness |R| / sum d over the nodes reached, each at
      distance 1 or more, lies in (0, 1]; harmonic closeness sum 1 / d is
      at most the number of other nodes.
    * Betweenness sums, over pairs, shares of shortest paths, each in
      [0, 1]: it is between 0 and the number of pairs.
    * A rescaled eigenvector is an eigenvector for the same eigenvalue, so
      scaling the scores to a largest value of 1 keeps A x = lambda x.
    * Being joined by a path is an equivalence relation: the components
      partition the nodes.
    * The co-offending weight |I_a and I_b| is symmetric and at most the
      number of incidents of either offender.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Central

/-- Normalised closeness lies in (0, 1] when every reached node is at
distance 1 or more. -/
theorem ncls_mem {k : ℕ} (d : Fin k → ℝ) (hk : 0 < k) (hd : ∀ u, 1 ≤ d u) :
    0 < (k : ℝ) / ∑ u, d u ∧ (k : ℝ) / ∑ u, d u ≤ 1 := by
  have hk' : (0 : ℝ) < k := by exact_mod_cast hk
  have hs : (k : ℝ) ≤ ∑ u, d u := by
    calc (k : ℝ) = ∑ _u : Fin k, (1 : ℝ) := by simp
      _ ≤ ∑ u, d u := Finset.sum_le_sum fun u _ => hd u
  have hp : 0 < ∑ u, d u := lt_of_lt_of_le hk' hs
  exact ⟨div_pos hk' hp, (div_le_one hp).mpr hs⟩

/-- Harmonic closeness is at most the number of other nodes. -/
theorem hrm_le {k : ℕ} (d : Fin k → ℝ) (hd : ∀ u, 1 ≤ d u) : ∑ u, 1 / d u ≤ k := by
  calc ∑ u, 1 / d u ≤ ∑ _u : Fin k, (1 : ℝ) :=
        Finset.sum_le_sum fun u _ => by
          rw [div_le_one (by linarith [hd u])]
          exact hd u
    _ = k := by simp

/-- Betweenness, a sum over p pairs of shares in [0, 1], lies in [0, p]. -/
theorem btw_mem {p : ℕ} (f : Fin p → ℝ) (h0 : ∀ s, 0 ≤ f s) (h1 : ∀ s, f s ≤ 1) :
    0 ≤ ∑ s, f s ∧ ∑ s, f s ≤ p := by
  constructor
  · exact Finset.sum_nonneg fun s _ => h0 s
  · calc ∑ s, f s ≤ ∑ _s : Fin p, (1 : ℝ) := Finset.sum_le_sum fun s _ => h1 s
      _ = p := by simp

/-- A rescaled eigenvector is an eigenvector for the same eigenvalue. -/
theorem evc_scale {k : ℕ} (A : Fin k → Fin k → ℝ) (x : Fin k → ℝ) (lam c : ℝ)
    (h : ∀ v, ∑ u, A v u * x u = lam * x v) (v : Fin k) :
    ∑ u, A v u * (c * x u) = lam * (c * x v) := by
  have : ∑ u, A v u * (c * x u) = c * ∑ u, A v u * x u := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun u _ => by ring
  rw [this, h v]
  ring

/-- Being joined by a path is an equivalence relation on the nodes. -/
theorem cmp_equiv {V : Type*} (G : SimpleGraph V) : Equivalence G.Reachable :=
  G.reachable_is_equivalence

/-- The co-offending weight is symmetric and at most the number of
incidents of the first offender. -/
theorem coof_weight {α : Type*} [DecidableEq α] (a b : Finset α) :
    (a ∩ b).card = (b ∩ a).card ∧ (a ∩ b).card ≤ a.card :=
  ⟨by rw [Finset.inter_comm], Finset.card_le_card Finset.inter_subset_left⟩

end Crimlab.Central
