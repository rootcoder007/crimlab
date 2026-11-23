/-
  crimlab: inst/lean/Trees.lean

  Trees, votes, boosting and other learners (cartr(), rfcls(), sgbst(),
  svmfit(), bartfx(), lrncmp(), ctrhon(), cfrst()).

    * The Gini impurity 1 - sum p^2 of K class shares lies in
      [0, 1 - 1 / K] and is 0 for a pure node.
    * A split never raises the weighted impurity: with class counts a and
      b in the two children, sum (a + b)^2 / (A + B) <= sum a^2 / A +
      sum b^2 / B.
    * A vote margin v_true - v_other lies in [-1, 1]; with two classes it
      is 2 v - 1.
    * A boosting step for squared error that adds shr times the mean
      residual of a leaf, 0 <= shr <= 2, does not raise the leaf's sum of
      squared residuals.
    * The hinge loss max(0, 1 - y f) is convex in f and at least the 0-1
      loss.
    * BART's conjugate leaf: sum (r - mu)^2 / s2 + mu^2 / t2 is P (mu -
      m)^2 plus a term free of mu, P = n / s2 + 1 / t2 and m = (R / s2) /
      P, the posterior precision and mean; m is the leaf's mean residual
      shrunk by a factor in (0, 1).
    * A split of the rows by any rule gives two disjoint halves that
      together are all the rows (honest estimation); fold labels put
      every row in exactly one fold.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Trees

variable {K : ℕ}

/-- The Gini impurity of class shares is not negative. -/
theorem gini_nonneg (p : Fin K → ℝ) (hp : ∀ k, 0 ≤ p k) (h1 : ∑ k, p k = 1) :
    0 ≤ 1 - ∑ k, p k ^ 2 := by
  have : ∑ k, p k ^ 2 ≤ ∑ k, p k := by
    refine Finset.sum_le_sum fun k _ => ?_
    have hk : p k ≤ 1 := by
      rw [← h1]
      exact Finset.single_le_sum (fun j _ => hp j) (Finset.mem_univ k)
    nlinarith [hp k]
  linarith

/-- The Gini impurity of K classes is at most 1 - 1 / K. -/
theorem gini_le (p : Fin K → ℝ) (hK : 0 < K) (h1 : ∑ k, p k = 1) :
    1 - ∑ k, p k ^ 2 ≤ 1 - 1 / (K : ℝ) := by
  have hK' : (0 : ℝ) < K := by exact_mod_cast hK
  have h := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := p)
  simp only [Finset.card_univ, Fintype.card_fin, h1, one_pow] at h
  have : 1 / (K : ℝ) ≤ ∑ k, p k ^ 2 := by
    rw [div_le_iff₀ hK']
    linarith
  linarith

/-- A pure node, every case in class c, has impurity 0. -/
theorem gini_pure (c : Fin K) : 1 - ∑ k, (if k = c then (1 : ℝ) else 0) ^ 2 = 0 := by
  simp

/-- One class of the split inequality. -/
theorem split_term (a b A B : ℝ) (hA : 0 < A) (hB : 0 < B) :
    (a + b) ^ 2 / (A + B) ≤ a ^ 2 / A + b ^ 2 / B := by
  rw [div_add_div _ _ hA.ne' hB.ne', div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [sq_nonneg (a * B - b * A), mul_pos hA hB]

/-- A split never raises the weighted impurity of the node. -/
theorem split_gain (a b : Fin K → ℝ) (A B : ℝ) (hA : 0 < A) (hB : 0 < B) :
    (A + B) - ∑ k, (a k + b k) ^ 2 / (A + B) ≥
      (A - ∑ k, a k ^ 2 / A) + (B - ∑ k, b k ^ 2 / B) := by
  have : ∑ k, (a k + b k) ^ 2 / (A + B) ≤ ∑ k, a k ^ 2 / A + ∑ k, b k ^ 2 / B := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun k _ => split_term (a k) (b k) A B hA hB
  linarith

/-- A vote margin lies in [-1, 1]. -/
theorem margin_mem (v u : ℝ) (v0 : 0 ≤ v) (v1 : v ≤ 1) (u0 : 0 ≤ u) (u1 : u ≤ 1) :
    -1 ≤ v - u ∧ v - u ≤ 1 := by
  constructor <;> linarith

/-- With two classes the margin is 2 v - 1. -/
theorem margin_two (v : ℝ) : v - (1 - v) = 2 * v - 1 := by
  ring

/-- A boosting step that adds shr times the mean residual of a leaf does
not raise the leaf's sum of squared residuals, for shr in [0, 2]. -/
theorem boost_step {n : ℕ} (r : Fin n → ℝ) (m shr : ℝ) (hm : ∑ i, r i = n * m) (h0 : 0 ≤ shr)
    (h2 : shr ≤ 2) : ∑ i, (r i - shr * m) ^ 2 ≤ ∑ i, r i ^ 2 := by
  have e : ∑ i, (r i - shr * m) ^ 2 = ∑ i, r i ^ 2 - n * m ^ 2 * (shr * (2 - shr)) := by
    have : ∀ i, (r i - shr * m) ^ 2 = r i ^ 2 - 2 * shr * m * r i + shr ^ 2 * m ^ 2 :=
      fun i => by ring
    simp_rw [this, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hm]
    simp
    ring
  rw [e]
  have : 0 ≤ (n : ℝ) * m ^ 2 * (shr * (2 - shr)) := by
    have : 0 ≤ shr * (2 - shr) := mul_nonneg h0 (by linarith)
    positivity
  linarith

/-- The hinge loss. -/
def hinge (y f : ℝ) : ℝ := max 0 (1 - y * f)

/-- The hinge loss is at least the 0-1 loss: at least 1 when the sign is
wrong (y f <= 0), and never negative. -/
theorem hinge_ge (y f : ℝ) : 0 ≤ hinge y f ∧ (y * f ≤ 0 → 1 ≤ hinge y f) := by
  unfold hinge
  exact ⟨le_max_left _ _, fun h => le_max_of_le_right (by linarith)⟩

/-- The hinge loss is convex in the score. -/
theorem hinge_convex (y f g t : ℝ) (t0 : 0 ≤ t) (t1 : t ≤ 1) :
    hinge y (t * f + (1 - t) * g) ≤ t * hinge y f + (1 - t) * hinge y g := by
  unfold hinge
  have a1 : 0 ≤ max 0 (1 - y * f) := le_max_left _ _
  have a2 : 1 - y * f ≤ max 0 (1 - y * f) := le_max_right _ _
  have b1 : 0 ≤ max 0 (1 - y * g) := le_max_left _ _
  have b2 : 1 - y * g ≤ max 0 (1 - y * g) := le_max_right _ _
  have s : 0 ≤ 1 - t := by linarith
  apply max_le
  · positivity
  · nlinarith

/-- Completing the square for a leaf with n residuals summing to R and
squares summing to Q, error variance s2 and prior variance t2: the
exponent is P (mu - m)^2 plus a term free of mu. -/
theorem leaf_posterior (nn R Q s2 t2 mu : ℝ) (hs : 0 < s2) (ht : 0 < t2) (hn : 0 ≤ nn) :
    (Q - 2 * mu * R + nn * mu ^ 2) / s2 + mu ^ 2 / t2 =
      (nn / s2 + 1 / t2) * (mu - R / s2 / (nn / s2 + 1 / t2)) ^ 2 +
        (Q / s2 - (R / s2) ^ 2 / (nn / s2 + 1 / t2)) := by
  have hP : 0 < nn / s2 + 1 / t2 := by positivity
  field_simp
  ring

/-- The posterior mean of a leaf is its mean residual R / n times a factor
in (0, 1). -/
theorem leaf_shrink (nn R s2 t2 : ℝ) (hs : 0 < s2) (ht : 0 < t2) (hn : 0 < nn) :
    R / s2 / (nn / s2 + 1 / t2) = R / nn * (nn / s2 / (nn / s2 + 1 / t2)) ∧
      0 < nn / s2 / (nn / s2 + 1 / t2) ∧ nn / s2 / (nn / s2 + 1 / t2) < 1 := by
  have hP : 0 < nn / s2 + 1 / t2 := by positivity
  have h1 : 0 < nn / s2 := by positivity
  have h2 : 0 < 1 / t2 := by positivity
  refine ⟨?_, by positivity, ?_⟩
  · field_simp
  · rw [div_lt_one hP]
    linarith

/-- Splitting the rows by any rule gives two disjoint parts that together
are all the rows. -/
theorem honest_split {α : Type*} [DecidableEq α] (s : Finset α) (p : α → Prop) [DecidablePred p] :
    Disjoint (s.filter p) (s.filter fun a => ¬ p a) ∧
      s.filter p ∪ s.filter (fun a => ¬ p a) = s :=
  ⟨Finset.disjoint_filter_filter_not s s p, Finset.filter_union_filter_not_eq p s⟩

/-- Fold labels put every row in exactly one fold: the fold sizes add up
to the number of rows. -/
theorem folds_partition {n F : ℕ} (fold : Fin n → Fin F) :
    ∑ k, (Finset.univ.filter fun i => fold i = k).card = n := by
  have := Finset.card_eq_sum_card_fiberwise (f := fold) (s := Finset.univ) (t := Finset.univ)
    (fun i _ => Finset.mem_univ _)
  simpa using this.symm

end Crimlab.Trees
