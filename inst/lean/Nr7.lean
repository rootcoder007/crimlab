/-
  crimlab: inst/lean/Nr7.lean

  Functions added or corrected after the table of Nr1..Nr6.

    * lrprd(), rfprd() on a read model: the reader accepts a tree only
      when each child lies after its node and inside the tree, so the walk
      of any row from any node ends at a leaf within N steps (walk_ends).
    * missgrid(): the shade of a block of k rows with m missing cells is
      (4 m + k − 1) div k = ⌈4 m / k⌉ (shade_ceil); it is 0 exactly when no
      cell is missing (shade_zero_iff), at most 4 (shade_le) and does not
      decrease in m (shade_mono).
    * bkrig(): the grid points lo + (i + 1/2)(hi − lo)/k, i < k, lie inside
      the box (cell_in) and their mean is the box centre (cell_mean): the
      midpoint rule.
    * anchv(): for vignette ratings z_1, ..., z_J the conditions of King's C,
      1: y < z_1; 2j: y = z_j; 2j + 1: z_j < y < z_{j+1}; 2J + 1: y > z_J,
      always hold for some c in 1..2J + 1 (anc_some), so the interval
      [Cs, Ce] is never empty; with strictly increasing ratings exactly one
      holds (anc_one), so C is a single number in 1..2J + 1.

  Not proved here: the tree forecasts themselves (they are table look-ups),
  the kriging weights of bkrig() (Krige.lean), and any property of the
  vignette order chosen from the column means.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section
open Finset

namespace Crimlab.Nr7

/-- The walk of one row: from node k follow `nxt` (the child the row goes
to, `none` at a leaf) for at most `f` steps. -/
def walk (nxt : ℕ → Option ℕ) : ℕ → ℕ → ℕ
  | 0, k => k
  | f + 1, k => match nxt k with
    | none => k
    | some j => walk nxt f j

/-- lrprd(), rfprd(): if every child j of a node k satisfies k < j < N
(what the model reader checks), the walk from any node k < N reaches a
leaf within N − k steps, whichever child each split sends the row to. -/
theorem walk_ends (nxt : ℕ → Option ℕ) (N : ℕ) (h : ∀ k j, nxt k = some j → k < j ∧ j < N) :
    ∀ f k, k < N → N - k ≤ f → nxt (walk nxt f k) = none := by
  intro f
  induction f with
  | zero => intro k hk hf; omega
  | succ f ih =>
    intro k hk hf
    cases hn : nxt k with
    | none => simp [walk, hn]
    | some j =>
      obtain ⟨h1, h2⟩ := h k j hn
      simp only [walk, hn]
      exact ih j h2 (by omega)

/-- missgrid(): the shade (4 m + k − 1) div k is the ceiling of 4 m / k:
k (s − 1) < 4 m ≤ k s, written without subtraction. -/
theorem shade_ceil (m k : ℕ) (hk : 0 < k) :
    4 * m ≤ k * ((4 * m + k - 1) / k) ∧ k * ((4 * m + k - 1) / k) < 4 * m + k := by
  have h1 := Nat.div_add_mod (4 * m + k - 1) k
  have h2 := Nat.mod_lt (4 * m + k - 1) hk
  constructor <;> omega

/-- missgrid(): the shade is 0 exactly when no cell of the block is missing. -/
theorem shade_zero_iff (m k : ℕ) (hk : 0 < k) : (4 * m + k - 1) / k = 0 ↔ m = 0 := by
  rw [Nat.div_eq_zero_iff]
  omega

/-- missgrid(): with at most k missing cells of k the shade is at most 4. -/
theorem shade_le (m k : ℕ) (hk : 0 < k) (hm : m ≤ k) : (4 * m + k - 1) / k ≤ 4 := by
  have := (shade_ceil m k hk).2
  by_contra h
  have : k * 5 ≤ k * ((4 * m + k - 1) / k) := Nat.mul_le_mul_left k (by omega)
  omega

/-- missgrid(): more missing cells never give a lighter shade. -/
theorem shade_mono (m m' k : ℕ) (h : m ≤ m') : (4 * m + k - 1) / k ≤ (4 * m' + k - 1) / k :=
  Nat.div_le_div_right (by omega)

/-- bkrig(): the midpoint-rule points lo + (i + 1/2)(hi − lo)/k, i < k, lie
strictly inside (lo, hi). -/
theorem cell_in (lo hi : ℝ) (k i : ℕ) (hl : lo < hi) (hi' : i < k) :
    lo < lo + (i + 1 / 2) * ((hi - lo) / k) ∧ lo + (i + 1 / 2) * ((hi - lo) / k) < hi := by
  have hk : (0 : ℝ) < k := by exact_mod_cast (Nat.zero_lt_of_lt hi')
  have hik : (i : ℝ) + 1 / 2 < k := by
    have : (i : ℝ) + 1 ≤ k := by exact_mod_cast hi'
    linarith
  have hd : 0 < (hi - lo) / k := div_pos (by linarith) hk
  constructor
  · have : 0 < (i + 1 / 2 : ℝ) * ((hi - lo) / k) := mul_pos (by positivity) hd
    linarith
  · have : (i + 1 / 2 : ℝ) * ((hi - lo) / k) < k * ((hi - lo) / k) :=
      mul_lt_mul_of_pos_right hik hd
    rw [mul_div_cancel₀ _ hk.ne'] at this
    linarith

/-- bkrig(): the k midpoint-rule points of [lo, hi] average to the centre
(lo + hi) / 2. -/
theorem cell_mean (lo hi : ℝ) (k : ℕ) (hk : 0 < k) :
    (∑ i ∈ range k, (lo + (i + 1 / 2) * ((hi - lo) / k))) / k = (lo + hi) / 2 := by
  have hk' : (k : ℝ) ≠ 0 := by positivity
  have hs : ∑ i ∈ range k, ((i : ℝ) + 1 / 2) = (k : ℝ) ^ 2 / 2 := by
    have h := Finset.sum_range_id_mul_two k
    have : (∑ i ∈ range k, (i : ℝ)) = ((k : ℝ) * (k - 1)) / 2 := by
      have e : ((∑ i ∈ range k, i : ℕ) : ℝ) * 2 = (k : ℝ) * ((k : ℝ) - 1) := by
        rw [← Nat.cast_ofNat, ← Nat.cast_mul, h, Nat.cast_mul, Nat.cast_sub (by omega)]
        simp
      push_cast at e
      linarith
    rw [sum_add_distrib, this, sum_const, card_range, nsmul_eq_mul]
    ring
  rw [sum_add_distrib, sum_const, card_range, nsmul_eq_mul, ← sum_mul, hs]
  field_simp
  ring

/-- anchv(): condition c of King's C for the rating y against vignette
ratings z 1, ..., z J (odd c = 2j + 1: between z j and z (j+1), with the
ends open; even c = 2j: equal to z j). -/
def anc (z : ℕ → ℝ) (J : ℕ) (y : ℝ) (c : ℕ) : Prop :=
  (c % 2 = 0 ∧ y = z (c / 2)) ∨
    (c % 2 = 1 ∧ (c / 2 = 0 ∨ z (c / 2) < y) ∧ (c / 2 = J ∨ y < z (c / 2 + 1)))

/-- anchv(): whatever the vignette ratings, some condition c in 1..2J + 1
holds, so the interval [Cs, Ce] of the code is never empty. -/
theorem anc_some (z : ℕ → ℝ) (J : ℕ) (y : ℝ) : ∃ c, 1 ≤ c ∧ c ≤ 2 * J + 1 ∧ anc z J y c := by
  classical
  -- the largest j ≤ J with j = 0 or z j ≤ y
  let S := (range (J + 1)).filter (fun j => j = 0 ∨ z j ≤ y)
  have hS : S.Nonempty := ⟨0, by simp [S]⟩
  set j := S.max' hS with hj
  have hjS : j ∈ S := max'_mem S hS
  have hjJ : j ≤ J := by simp [S] at hjS; omega
  have hjz : j = 0 ∨ z j ≤ y := (mem_filter.mp hjS).2
  have hmax : ∀ i, j < i → i ≤ J → y < z i := by
    intro i hi hiJ
    by_contra hc
    have : i ∈ S := mem_filter.mpr ⟨mem_range.mpr (by omega), Or.inr (not_lt.mp hc)⟩
    have := le_max' S i this
    omega
  rcases hjz with h0 | hz
  · -- j = 0: y is below every rating
    refine ⟨1, le_rfl, by omega, Or.inr ⟨rfl, Or.inl rfl, ?_⟩⟩
    rcases Nat.eq_zero_or_pos J with hJ | hJ
    · exact Or.inl (by simp [hJ])
    · exact Or.inr (by simpa using hmax 1 (by omega) hJ)
  · rcases hz.lt_or_eq with hl | he
    · refine ⟨2 * j + 1, by omega, by omega, Or.inr ⟨by omega, ?_, ?_⟩⟩
      · right; simpa [Nat.add_mul_div_left, show (2 * j + 1) / 2 = j by omega] using hl
      · rw [show (2 * j + 1) / 2 = j by omega]
        rcases Nat.lt_or_ge j J with hjJ' | hjJ'
        · exact Or.inr (hmax (j + 1) (by omega) (by omega))
        · exact Or.inl (by omega)
    · rcases Nat.eq_zero_or_pos j with hj0 | hj0
      · refine ⟨1, le_rfl, by omega, Or.inr ⟨rfl, Or.inl rfl, ?_⟩⟩
        rcases Nat.eq_zero_or_pos J with hJ | hJ
        · exact Or.inl (by simp [hJ])
        · exact Or.inr (by simpa using hmax 1 (by omega) hJ)
      · refine ⟨2 * j, by omega, by omega, Or.inl ⟨by omega, ?_⟩⟩
        rw [show 2 * j / 2 = j by omega]
        exact he.symm

/-- anchv(): with strictly increasing vignette ratings z 1 < ... < z J at
most one condition c in 1..2J + 1 holds, so with anc_some C is a single
number (Cs = Ce). -/
theorem anc_one (z : ℕ → ℝ) (J : ℕ) (y : ℝ)
    (hz : ∀ i j, 1 ≤ i → i < j → j ≤ J → z i < z j) (c d : ℕ)
    (hc : 1 ≤ c ∧ c ≤ 2 * J + 1) (hd : 1 ≤ d ∧ d ≤ 2 * J + 1)
    (hac : anc z J y c) (had : anc z J y d) : c = d := by
  -- each condition pins y to a position relative to the ratings
  wlog hlt : c < d generalizing c d
  · rcases Nat.lt_or_ge d c with h | h
    · exact (this d c hd hc had hac h).symm
    · omega
  exfalso
  unfold anc at hac had
  rcases hac with ⟨hc2, hyc⟩ | ⟨hc2, hcl, hcu⟩ <;> rcases had with ⟨hd2, hyd⟩ | ⟨hd2, hdl, hdu⟩
  · -- y = z (c/2) = z (d/2), c/2 < d/2
    have := hz (c / 2) (d / 2) (by omega) (by omega) (by omega)
    linarith
  · -- y = z (c/2) and z (d/2) < y with c/2 < d/2, or d/2 = 0 impossible
    rcases hdl with h0 | h
    · omega
    · rcases Nat.lt_or_ge (c / 2) (d / 2) with hl | hl
      · have := hz (c / 2) (d / 2) (by omega) hl (by omega); linarith
      · have : c / 2 = d / 2 := by omega
        rw [this] at hyc; linarith
  · -- c odd, d even: y < z (c/2 + 1) ≤ z (d/2) = y
    rcases hcu with h0 | h
    · omega
    · rcases Nat.lt_or_ge (c / 2 + 1) (d / 2) with hl | hl
      · have := hz (c / 2 + 1) (d / 2) (by omega) hl (by omega); linarith
      · have : c / 2 + 1 = d / 2 := by omega
        rw [this] at h; linarith
  · -- both odd: y < z (c/2 + 1) ≤ z (d/2) < y
    rcases hcu with h0 | h
    · omega
    rcases hdl with h0' | h'
    · omega
    rcases Nat.lt_or_ge (c / 2 + 1) (d / 2) with hl | hl
    · have := hz (c / 2 + 1) (d / 2) (by omega) hl (by omega); linarith
    · have : c / 2 + 1 = d / 2 := by omega
      rw [this] at h; linarith

end Crimlab.Nr7
