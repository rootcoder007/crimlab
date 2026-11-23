/-
  crimlab: inst/lean/Release.lean

  Release rules against the decisions made (cntrct(), rerank(), jdgbal(),
  jdgdm(), flgcmp()).

    * Contraction: jailing one more of the lenient group's released lowers
      the release rate R - k / n and cannot raise the failures per
      defendant heard; random jailing gives C (1 - k / (n R)), which is C
      with nobody jailed and 0 when all the released are.
    * The imputed risk min(1, alpha v) of a detained case lies in [0, 1],
      does not fall as alpha rises and is v at alpha = 1.
    * An F statistic, a ratio of mean squares, is not negative.
    * The three shares of the gap between the judges' and the rule's crime
      rate sum to 1.
    * Two flagged sets: the overlap is symmetric and at most either set,
      and each set splits into the cases flagged by both and by it alone.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Release

/-- Jailing one more case lowers the release rate. -/
theorem release_step (R k n : ℝ) (hn : 0 < n) : R - (k + 1) / n ≤ R - k / n := by
  have : k / n ≤ (k + 1) / n := div_le_div_of_nonneg_right (by linarith) hn.le
  linarith

/-- Jailing one more case cannot raise the failures per defendant heard:
the failures f(k), ..., f(m-1) of those still released lose the term
f(k). -/
theorem contract_mono (f : ℕ → ℝ) (k m : ℕ) (n : ℝ) (hk : k < m) (hn : 0 < n)
    (hf : ∀ i, 0 ≤ f i) :
    (∑ i ∈ Finset.Ico (k + 1) m, f i) / n ≤ (∑ i ∈ Finset.Ico k m, f i) / n := by
  apply div_le_div_of_nonneg_right _ hn.le
  rw [Finset.sum_eq_sum_Ico_succ_bot hk]
  linarith [hf k]

/-- The random-jailing baseline is C with nobody jailed and 0 when all the
released are jailed. -/
theorem random_base (C n R : ℝ) (h : n * R ≠ 0) :
    C * (1 - 0 / (n * R)) = C ∧ C * (1 - n * R / (n * R)) = 0 := by
  constructor
  · simp
  · rw [div_self h]
    ring

/-- The imputed risk min(1, alpha v) lies in [0, 1]. -/
theorem impute_mem (alpha v : ℝ) (ha : 0 ≤ alpha) (hv : 0 ≤ v) :
    0 ≤ min 1 (alpha * v) ∧ min 1 (alpha * v) ≤ 1 :=
  ⟨le_min zero_le_one (mul_nonneg ha hv), min_le_left _ _⟩

/-- The imputed risk does not fall as alpha rises. -/
theorem impute_mono (a b v : ℝ) (hab : a ≤ b) (hv : 0 ≤ v) : min 1 (a * v) ≤ min 1 (b * v) :=
  min_le_min le_rfl (mul_le_mul_of_nonneg_right hab hv)

/-- At alpha = 1 the imputed risk is the predicted risk. -/
theorem impute_one (v : ℝ) (hv : v ≤ 1) : min 1 (1 * v) = v := by
  rw [one_mul, min_eq_right hv]

/-- An F statistic is not negative. -/
theorem f_nonneg (ssb ssw d1 d2 : ℝ) (hb : 0 ≤ ssb) (hw : 0 ≤ ssw) (h1 : 0 < d1) (h2 : 0 < d2) :
    0 ≤ ssb / d1 / (ssw / d2) := by
  positivity

/-- The three shares of the gap sum to 1. -/
theorem shares_one (cj cJ cG cd : ℝ) (h : cj - cd ≠ 0) :
    (cj - cJ) / (cj - cd) + (cJ - cG) / (cj - cd) + (cG - cd) / (cj - cd) = 1 := by
  field_simp
  ring

/-- The overlap of two flagged sets is symmetric and at most either set. -/
theorem overlap {α : Type*} [DecidableEq α] (a b : Finset α) :
    (a ∩ b).card = (b ∩ a).card ∧ (a ∩ b).card ≤ a.card ∧ (a ∩ b).card ≤ b.card :=
  ⟨by rw [Finset.inter_comm], Finset.card_le_card Finset.inter_subset_left,
    Finset.card_le_card Finset.inter_subset_right⟩

/-- A flagged set splits into the cases the other score flags too and
those it flags alone. -/
theorem flag_split {α : Type*} [DecidableEq α] (a b : Finset α) :
    (a \ b).card + (a ∩ b).card = a.card :=
  Finset.card_sdiff_add_card_inter a b

end Crimlab.Release
