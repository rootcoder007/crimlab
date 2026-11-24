/-
  crimlab: inst/lean/Misc.lean

  Bands, blocks, flags and sectors, read from the code (rvwtim(),
  entcmp(), rndalc(), hvydrk(), lrdg(), windiv()).

    * rvwtim(), entcmp(): the band 1 + #{cuts below x} does not fall as
      x rises.
    * rndalc(): a permuted block holding ratio_a m copies of each arm a
      gives arm a exactly ratio_a m places, whatever the permutation.
    * hvydrk(), lrdg(): the flag drinks >= t (or > t) is kept when the
      drinks rise; with the default thresholds a heavy-drinking day
      (>= 4 or >= 5) is above the low-risk guideline (> 2 or > 3).
    * windiv(): sector membership (dir - s1) mod 360 < width does not
      change when 360 degrees are added to the direction.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Misc

open Finset

/-- rvwtim(), entcmp(): the number of cuts below x does not fall as x
rises, so neither does the band 1 + that number. -/
theorem band_mono (cuts : Finset ℝ) (a b : ℝ) (h : a ≤ b) :
    (cuts.filter fun c => c < a).card ≤ (cuts.filter fun c => c < b).card :=
  card_le_card fun c hc => by
    simp only [mem_filter] at hc ⊢
    exact ⟨hc.1, lt_of_lt_of_le hc.2 h⟩

/-- rndalc(): the block before shuffling: ratio a * m copies of each arm a
of the k arms. -/
def block (k m : ℕ) (r : ℕ → ℕ) : List ℕ := (List.range k).flatMap fun a => List.replicate (r a * m) a

/-- rndalc(): arm a appears r a * m times in the block if a < k, else not. -/
theorem block_count_aux (k m : ℕ) (r : ℕ → ℕ) (a : ℕ) :
    (block k m r).count a = if a < k then r a * m else 0 := by
  induction k with
  | zero => simp [block]
  | succ k ih =>
    have e : block (k + 1) m r = block k m r ++ List.replicate (r k * m) k := by
      simp [block, List.range_succ, List.flatMap_append]
    rw [e, List.count_append, ih, List.count_replicate]
    by_cases h1 : a < k
    · have : a ≠ k := by omega
      simp [h1, this, Ne.symm this, show a < k + 1 by omega]
    · by_cases h2 : a = k
      · subst h2; simp
      · have : a ≠ k := h2
        simp [h1, Ne.symm this, show ¬ a < k + 1 by omega]

/-- rndalc(): any permutation of the block gives arm a < k exactly
r a * m places. -/
theorem block_count (k m : ℕ) (r : ℕ → ℕ) (l : List ℕ) (hl : l.Perm (block k m r)) (a : ℕ)
    (ha : a < k) : l.count a = r a * m := by
  rw [hl.count_eq, block_count_aux, if_pos ha]

/-- hvydrk(), lrdg(): the flag t <= d is kept when the drinks rise. -/
theorem flag_mono (t d e : ℝ) (h : d ≤ e) (hf : t ≤ d) : t ≤ e := le_trans hf h

/-- hvydrk(), lrdg(): with the defaults (women 4 and 2, men 5 and 3) a
heavy-drinking day is above the low-risk guideline. -/
theorem heavy_above (d : ℝ) : (4 ≤ d → 2 < d) ∧ (5 ≤ d → 3 < d) :=
  ⟨fun h => by linarith, fun h => by linarith⟩

/-- windiv(): R's x %% 360, x - 360 floor(x / 360). -/
def rmod (x : ℝ) : ℝ := x - 360 * ⌊x / 360⌋

/-- windiv(): adding 360 degrees to the direction leaves (dir - s1) %% 360,
hence sector membership, unchanged. -/
theorem sector_period (d s : ℝ) : rmod (d + 360 - s) = rmod (d - s) := by
  unfold rmod
  rw [show (d + 360 - s) / 360 = (d - s) / 360 + 1 by ring, Int.floor_add_one]
  push_cast
  ring

end Crimlab.Misc
