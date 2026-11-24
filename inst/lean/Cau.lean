/-
  crimlab: inst/lean/Cau.lean

  Matching, weighting and classification rules, read from the code
  (cemtch(), gensw(), trnsp(), rcours(), svyqual(), mmshr()).

    * cemtch(): the control weights (nt_s / nc_s) (mc / mt) over matched
      strata add up to mc, the number of matched controls.
    * gensw(), trnsp(): a trial member with selection probability p
      weighted by the odds (1 - p) / p stands for the 1 - p of the target
      sample at its covariates; weighted by 1 / p, for the whole
      population.
    * rcours(): moving feature j by d changes the linear score b + x' w by
      w_j d, so d = (t - s) / w_j reaches the cut t exactly.
    * svyqual(): the label 1 + (cv > lo) + (cv > hi) does not improve as
      the coefficient of variation rises.
    * mmshr(): the shares at, below and above the minimum sum to 1.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Cau

open Finset

/-- cemtch(): the control weights of the matched strata add up to mc. -/
theorem cem_sum {k : ℕ} (nt nc : Fin k → ℝ) (mt mc : ℝ) (hc : ∀ s, nc s ≠ 0)
    (ht : ∑ s, nt s = mt) (hmt : mt ≠ 0) : ∑ s, nc s * (nt s / nc s * (mc / mt)) = mc := by
  have : ∀ s, nc s * (nt s / nc s * (mc / mt)) = nt s * (mc / mt) := fun s => by
    field_simp [hc s]
  simp_rw [this]
  rw [← sum_mul, ht]
  field_simp

/-- gensw(target = "transport"), trnsp(): odds weighting of the trial
reproduces the target share at each covariate value. -/
theorem iow_cell (p : ℝ) (hp : p ≠ 0) : p * ((1 - p) / p) = 1 - p := by field_simp

/-- gensw(target = "generalise"): inverse probability weighting of the
trial reproduces the whole population at each covariate value. -/
theorem ipw_cell (p : ℝ) (hp : p ≠ 0) : p * (1 / p) = 1 := by field_simp

/-- rcours(): the linear score after moving feature j by d. -/
theorem score_move {p : ℕ} (b : ℝ) (x w : Fin p → ℝ) (j : Fin p) (d : ℝ) :
    b + ∑ i, (x i + if i = j then d else 0) * w i = (b + ∑ i, x i * w i) + w j * d := by
  simp only [add_mul, sum_add_distrib, ite_mul, zero_mul, sum_ite_eq', mem_univ, if_true]
  ring

/-- rcours(): the change d = (t - s) / w_j of one feature reaches the cut. -/
theorem reach (s t wj : ℝ) (h : wj ≠ 0) : s + wj * ((t - s) / wj) = t := by
  field_simp; ring

/-- svyqual(): the label index 1 + (cv > lo) + (cv > hi). -/
def lab (lo hi cv : ℝ) : ℕ := 1 + (if lo < cv then 1 else 0) + (if hi < cv then 1 else 0)

/-- svyqual(): the label does not improve as cv rises. -/
theorem lab_mono (lo hi a b : ℝ) (h : a ≤ b) : lab lo hi a ≤ lab lo hi b := by
  unfold lab
  split_ifs <;> first | omega | (exfalso; linarith)

/-- mmshr(): every sentence is at, below or above its minimum, once. -/
theorem three_way {n : ℕ} (e : Fin n → ℝ) :
    (univ.filter fun i => e i = 0).card + (univ.filter fun i => e i < 0).card +
      (univ.filter fun i => 0 < e i).card = n := by
  simp only [card_filter]
  rw [← sum_add_distrib, ← sum_add_distrib]
  have h : ∀ i, ((if e i = 0 then 1 else 0) + (if e i < 0 then 1 else 0) +
      (if 0 < e i then 1 else 0) : ℕ) = 1 := fun i => by
    rcases lt_trichotomy (e i) 0 with h | h | h <;> split_ifs <;>
      first | rfl | (exfalso; linarith) | simp_all
  simp_rw [h, sum_const, card_univ, Fintype.card_fin, smul_eq_mul, mul_one]

/-- mmshr(): hence the three shares sum to 1. -/
theorem shares_one {n : ℕ} (hn : 0 < n) (e : Fin n → ℝ) :
    ((univ.filter fun i => e i = 0).card : ℝ) / n + ((univ.filter fun i => e i < 0).card : ℝ) / n +
      ((univ.filter fun i => 0 < e i).card : ℝ) / n = 1 := by
  have h := three_way e
  have hn' : (n : ℝ) ≠ 0 := by positivity
  rw [← add_div, ← add_div, div_eq_one_iff_eq hn']
  exact_mod_cast h

end Crimlab.Cau
