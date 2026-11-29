/-
  crimlab: inst/lean/Nr3.lean

  Counts, searches, labels and tables, read from the code.

    * abcbf(): with the prior odds equal to the ratio of simulation counts
      the Bayes factor a0/a1 * p1/p0 equals the acceptance-rate ratio.
    * bayout(): the negative binomial of size s + 1/2 and probability
      c/(c + 1) has mean (s + 1/2)/c.
    * bnet(): the posterior marginals of every node sum to 1.
    * dagcol(): a node with m parents gives m (m - 1)/2 collider triples (the
      loop i < j of the code); the shielded flag is symmetric.
    * dbscn(): one expansion step never relabels a labelled point and
      labels every core neighbour (and with border = TRUE every neighbour).
    * hypq(): every column of the generator the code builds sums to 0.
    * ntbrk(): the five roles of Gould and Fernandez partition the open
      two-paths: liaison exactly when the three groups differ.
    * rptc(): a unit is flagged exactly when every year in y0..y1 holds a
      report.
    * rndnum(): an amount that is a multiple of b m is a multiple of m, so
      the counts for the multiples 10, 100, 1000 are nested.
    * ssdup(): a same-key group with two distinct diff keys holds two rows
      that agree on the same columns and differ on the diff columns.
    * spbias(): every distance from nb - 1 on gets the last bias.
    * ldasrc(): the chosen alternative is no more disparate than the most
      accurate model and its loss is within eps of the best.
    * pwranv(): the doubling-then-halving search returns an n with power
      >= target whose predecessor misses it (or n = 2).
    * ordocl(): the score #{thresholds <= y} does not change when
      the answers and thresholds are recoded by one increasing map, does
      not fall as y rises and lies in 0..K; the reported correct share lies
      in [0, 1].
    * roemer(): the lowest type quantile is at most every type's quantile,
      so the value is at most the mean of any type's quantiles, and the
      range is not negative.
    * tmpaud(): with the base the group of highest rate the ratios
      r_j / r_b lie in [0, 1].
    * cmpsc(): every one of the floor(L/len) segments lies inside the
      valid range of the profile.
    * ifesc(): the event time t - a has the index range 0..ne-1 of the
      code.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Nr3

open Finset

/-- abcbf(): when the prior odds p1/p0 equal the simulation counts n1/n0
the Bayes factor a0/a1 * p1/p0 of the code equals the ratio of acceptance
rates (a0/n0)/(a1/n1). -/
theorem bf_rr (a0 a1 n0 n1 p0 p1 : ℝ) (hn0 : n0 ≠ 0) (hn1 : n1 ≠ 0) (ha1 : a1 ≠ 0)
    (hp : p1 / p0 = n1 / n0) : a0 / a1 * p1 / p0 = (a0 / n0) / (a1 / n1) := by
  rw [mul_div_assoc, hp]
  field_simp

/-- bayout(): the reference distribution of the code, negative binomial of
size s + 1/2 and probability c/(c + 1), has mean (s + 1/2)/c (s the
reference total, c the number of reference values). -/
theorem nb_mean (s c : ℝ) (hc : 0 < c) : (s + 1 / 2) * (1 - c / (c + 1)) / (c / (c + 1)) = (s + 1 / 2) / c := by
  have h1 : c + 1 ≠ 0 := by positivity
  field_simp
  ring

/-- bnet(): for any evidence of positive probability the posterior
marginal of a node, sum over its states of P(state, evidence)/P(evidence),
is 1. -/
theorem marg_one {Ω V : Type*} [Fintype Ω] [Fintype V] [DecidableEq V] (p : Ω → ℝ) (keep : Ω → Prop)
    [DecidablePred keep] (x : Ω → V) (hpe : ∑ ω ∈ univ.filter keep, p ω ≠ 0) :
    ∑ s, (∑ ω ∈ univ.filter (fun ω => keep ω ∧ x ω = s), p ω) / ∑ ω ∈ univ.filter keep, p ω = 1 := by
  rw [← sum_div, div_eq_one_iff_eq hpe, ← sum_fiberwise (univ.filter keep) x p]
  refine sum_congr rfl fun s _ => ?_
  rw [filter_filter]

/-- dagcol(): the loop over parent pairs i < j of a node with m parents
gives sum_{j < m} j = m choose 2 collider triples. -/
theorem coll_count (m : ℕ) : ∑ j ∈ range m, j = m.choose 2 := by
  rw [sum_range_id, Nat.choose_two_right]

/-- dagcol(): the shielded flag (an edge a -> b or b -> a) does not depend
on the order of the two parents. -/
theorem shield_symm {α : Type*} (e : α → α → Prop) (a b : α) : (e a b ∨ e b a) ↔ (e b a ∨ e a b) :=
  or_comm

section Dbscan

variable (core : ℕ → Bool) (border : Bool) (k : ℤ)

/-- dbscn(): one neighbour b of the core point being expanded: kept if
labelled, else labelled k when core (it joins the queue) or when border
points are kept. -/
def visit (cl : ℕ → ℤ) (b : ℕ) : ℕ → ℤ :=
  if 0 ≤ cl b then cl else if core b || border then Function.update cl b k else cl

/-- dbscn(): a visit leaves the label of a point already in a cluster
unchanged. -/
theorem visit_keep (cl : ℕ → ℤ) (b c : ℕ) (h : 0 ≤ cl c) : visit core border k cl b c = cl c := by
  unfold visit
  split_ifs with h1 h2
  · rfl
  · rw [Function.update_apply]
    split_ifs with h3
    · subst h3
      exact absurd h h1
    · rfl
  · rfl

/-- dbscn(): processing the neighbours never changes a label already set. -/
theorem fold_keep (N : List ℕ) : ∀ (cl : ℕ → ℤ) (c : ℕ), 0 ≤ cl c →
    (N.foldl (visit core border k) cl) c = cl c := by
  induction N with
  | nil => intro cl c _; rfl
  | cons b N ih =>
    intro cl c h
    rw [List.foldl_cons, ih _ c (by rw [visit_keep core border k cl b c h]; exact h),
      visit_keep core border k cl b c h]

/-- dbscn(): a visited core or border point gets a cluster label from 0. -/
theorem visit_lab (hk : 0 ≤ k) (cl : ℕ → ℤ) (b : ℕ) (hb : core b = true ∨ border = true) :
    0 ≤ visit core border k cl b b := by
  unfold visit
  split_ifs with h1 h2
  · exact h1
  · rw [Function.update_self]
    exact hk
  · simp_all

/-- dbscn(): after the neighbours N of a core point are processed with a
cluster id k >= 0, every core neighbour (and, with border = TRUE, every
neighbour) carries a label. -/
theorem fold_lab (hk : 0 ≤ k) (N : List ℕ) : ∀ (cl : ℕ → ℤ) (b : ℕ), b ∈ N →
    (core b = true ∨ border = true) → 0 ≤ (N.foldl (visit core border k) cl) b := by
  induction N with
  | nil => intro cl b hb; simp at hb
  | cons c N ih =>
    intro cl b hb hc
    rw [List.foldl_cons]
    rcases List.mem_cons.1 hb with rfl | hb'
    · have h := visit_lab core border k hk cl b hc
      rw [fold_keep core border k N _ b h]
      exact h
    · exact ih _ b hb' hc

end Dbscan

/-- hypq(): a column of the generator: the rates q_c to the other states,
and minus their total on the diagonal (a[b,b] -= out); it sums to 0. -/
theorem gen_col {S : ℕ} (q : Fin S → ℝ) (b : Fin S) :
    ∑ c, (if c = b then -(∑ c' ∈ univ.erase b, q c') else q c) = 0 := by
  rw [← add_sum_erase _ _ (mem_univ b), ite_eq_left rfl,
    sum_congr rfl fun c hc => ite_eq_right (ne_of_mem_erase hc)]
  ring

/-- ntbrk(): the role of the broker v on the path i - v - j, coded as in
the kernel: 0 coordinator, 1 itinerant, 2 representative, 3 gatekeeper,
4 liaison. -/
def role (gi gv gj : ℕ) : ℕ :=
  if gi = gv ∧ gv = gj then 0 else if gi = gj then 1 else if gi = gv then 2 else if gv = gj then 3 else 4

/-- ntbrk(): liaison exactly when the three groups are pairwise different. -/
theorem role_liaison (gi gv gj : ℕ) : role gi gv gj = 4 ↔ gi ≠ gv ∧ gi ≠ gj ∧ gv ≠ gj := by
  unfold role
  by_cases h1 : gi = gv <;> by_cases h2 : gv = gj <;> by_cases h3 : gi = gj <;> simp_all

/-- ntbrk(): coordinator exactly when all three groups agree. -/
theorem role_coord (gi gv gj : ℕ) : role gi gv gj = 0 ↔ gi = gv ∧ gv = gj := by
  unfold role
  by_cases h1 : gi = gv <;> by_cases h2 : gv = gj <;> by_cases h3 : gi = gj <;> simp_all

/-- ntbrk(): itinerant exactly when the ends share a group the broker is
not in. -/
theorem role_itin (gi gv gj : ℕ) : role gi gv gj = 1 ↔ gi = gj ∧ gi ≠ gv := by
  unfold role
  by_cases h1 : gi = gv <;> by_cases h2 : gv = gj <;> by_cases h3 : gi = gj <;> simp_all

/-- rptc(): a unit is a constant reporter exactly when the number of years
in y0..y1 with a qualifying report is the number of years. -/
theorem rptc_flag (ny : ℕ) (rec : Fin ny → Prop) [DecidablePred rec] :
    (∀ y, rec y) ↔ (univ.filter rec).card = ny := by
  constructor
  · intro h
    rw [filter_true_of_mem fun y _ => h y, card_univ, Fintype.card_fin]
  · intro hc y
    by_contra hy
    have hs : univ.filter rec ⊂ univ :=
      ⟨filter_subset _ _, fun h => hy (mem_filter.1 (h (mem_univ y))).2⟩
    have := card_lt_card hs
    rw [card_univ, Fintype.card_fin] at this
    omega

/-- rndnum(): a multiple of b is a multiple of a when a divides b, so the
count of amounts with q mod b = 0 is at most the count with q mod a = 0. -/
theorem k_anti {n : ℕ} (q : Fin n → ℤ) (a b : ℤ) (h : a ∣ b) :
    (univ.filter fun i => q i % b = 0).card ≤ (univ.filter fun i => q i % a = 0).card :=
  card_le_card fun i hi => by
    simp only [mem_filter] at hi ⊢
    exact ⟨hi.1, Int.emod_eq_zero_of_dvd (h.trans (Int.dvd_of_emod_eq_zero hi.2))⟩

/-- ssdup(): a group with at least two distinct diff keys holds two rows
whose diff keys differ (they share the same key by construction). -/
theorem ssd_pair {α κ : Type*} [DecidableEq κ] (G : Finset α) (kd : α → κ) (h : 1 < (G.image kd).card) :
    ∃ i ∈ G, ∃ j ∈ G, kd i ≠ kd j := by
  obtain ⟨a, ha, b, hb, hab⟩ := one_lt_card.1 h
  obtain ⟨i, hi, rfl⟩ := mem_image.1 ha
  obtain ⟨j, hj, rfl⟩ := mem_image.1 hb
  exact ⟨i, hi, j, hj, hab⟩

/-- spbias(): the bias of a distance d: ub for d = -1 (unreachable), else
b[min(d, nb - 1)]. -/
def sbias (ub : ℝ) (b : ℕ → ℝ) (nb : ℕ) (d : ℤ) : ℝ := if d = -1 then ub else b (min d.toNat (nb - 1))

/-- spbias(): every distance from nb - 1 on gets the last bias b[nb - 1]. -/
theorem sbias_far (ub : ℝ) (b : ℕ → ℝ) (nb : ℕ) (hnb : 1 ≤ nb) (d : ℤ) (hd : (nb : ℤ) - 1 ≤ d) :
    sbias ub b nb d = b (nb - 1) := by
  unfold sbias
  rw [ite_eq_right (by omega)]
  congr 1
  omega

/-- ldasrc(): with jb the model of least loss and ja the least disparate
among the models within eps of it, ja is no more disparate than jb and its
loss is within eps of the best. -/
theorem lda_alt {m : ℕ} (loss key : Fin m → ℝ) (eps : ℝ) (he : 0 ≤ eps) (jb ja : Fin m)
    (hnear : loss ja ≤ loss jb + eps) (hmin : ∀ i, loss i ≤ loss jb + eps → key ja ≤ key i) :
    key ja ≤ key jb ∧ loss ja ≤ loss jb + eps :=
  ⟨hmin jb (by linarith), hnear⟩

/-- pwranv(): the halving loop on (a, b): b - a > 1, c = floor((a + b)/2);
keep the half whose upper end reaches the power. -/
def srch (P : ℕ → Prop) [DecidablePred P] (a b : ℕ) : ℕ :=
  if a + 1 < b then (if P ((a + b) / 2) then srch P a ((a + b) / 2) else srch P ((a + b) / 2) b) else b
termination_by b - a
decreasing_by all_goals omega

/-- pwranv(): started from a = 1 or a failing a and a b that reaches the
target, the search returns an n that reaches it while n - 1 does not, or
n = 2. With power nondecreasing in n this is the least n. -/
theorem srch_spec (P : ℕ → Prop) [DecidablePred P] (a b : ℕ) (ha : a = 1 ∨ ¬ P a) (hb : P b)
    (hab : a < b) : P (srch P a b) ∧ (srch P a b = 2 ∨ ¬ P (srch P a b - 1)) := by
  rw [srch]
  split_ifs with h hc
  · exact srch_spec P a _ ha hc (by omega)
  · exact srch_spec P _ b (Or.inr hc) hb (by omega)
  · have e : b = a + 1 := by omega
    subst e
    refine ⟨hb, ?_⟩
    rcases ha with rfl | ha
    · left
      rfl
    · right
      simpa using ha
termination_by b - a
decreasing_by all_goals omega

/-- ordocl(): the score of the code, the number of thresholds at
most y. -/
def fint {K : ℕ} (t : Fin K → ℝ) (y : ℝ) : ℕ := (univ.filter fun k => t k ≤ y).card

/-- Recoding the answer and the thresholds by one strictly
increasing map leaves the score unchanged. -/
theorem fint_inv {K : ℕ} (t : Fin K → ℝ) (y : ℝ) (f : ℝ → ℝ) (hf : StrictMono f) :
    fint (fun k => f (t k)) (f y) = fint t y := by
  unfold fint
  congr 1
  ext k
  simp [hf.le_iff_le]

/-- ordocl(): the score lies in 0..K and does not fall as y rises. -/
theorem fint_mono {K : ℕ} (t : Fin K → ℝ) {y y' : ℝ} (h : y ≤ y') : fint t y ≤ fint t y' ∧ fint t y' ≤ K := by
  refine ⟨card_le_card fun k hk => ?_, ?_⟩
  · simp only [mem_filter] at hk ⊢
    exact ⟨hk.1, hk.2.trans h⟩
  · exact (card_filter_le _ _).trans (by simp)

/-- ordocl(): the correct-classification share correct/total lies in
[0, 1]. -/
theorem share_mem {α : Type*} (s : Finset α) (ok : α → Prop) [DecidablePred ok] (h : s.Nonempty) :
    0 ≤ ((s.filter ok).card : ℝ) / s.card ∧ ((s.filter ok).card : ℝ) / s.card ≤ 1 := by
  have hs : (0 : ℝ) < s.card := by exact_mod_cast h.card_pos
  refine ⟨by positivity, (div_le_one hs).2 (by exact_mod_cast card_filter_le s ok)⟩

/-- roemer(): at each probability the lowest type quantile is at most the
quantile of every type, so the value (the mean of the lows) is at most the
mean of any one type's quantiles. -/
theorem roemer_low {np T : ℕ} (hT : (univ : Finset (Fin T)).Nonempty) (q : Fin np → Fin T → ℝ) (t : Fin T) :
    ∑ p, univ.inf' hT (q p) ≤ ∑ p, q p t :=
  sum_le_sum fun _ _ => inf'_le _ (mem_univ t)

/-- roemer(): the range max - min of the type quantiles is not negative. -/
theorem roemer_range {T : ℕ} (hT : (univ : Finset (Fin T)).Nonempty) (v : Fin T → ℝ) :
    0 ≤ univ.sup' hT v - univ.inf' hT v := by
  obtain ⟨t, -⟩ := hT
  have h1 := inf'_le v (mem_univ t)
  have h2 := le_sup' v (mem_univ t)
  linarith

/-- tmpaud(): with the base group the one of highest rate (and rate > 0)
every ratio r_j / r_b lies in [0, 1]. -/
theorem air_le {g : ℕ} (r : Fin g → ℝ) (b : Fin g) (hb : ∀ j, r j ≤ r b) (hpos : 0 < r b) (j : Fin g)
    (hj : 0 ≤ r j) : 0 ≤ r j / r b ∧ r j / r b ≤ 1 :=
  ⟨div_nonneg hj hpos.le, (div_le_one hpos).2 (hb j)⟩

/-- cmpsc(): with q = floor(L/len) segments (L the valid length) segment
s < q ends at f0 + s len + len - 1, inside f0..f0+L-1. -/
theorem seg_in (L len s : ℕ) (hs : s < L / len) : s * len + len ≤ L :=
  calc s * len + len = (s + 1) * len := by ring
    _ ≤ L / len * len := Nat.mul_le_mul_right _ hs
    _ ≤ L := Nat.div_mul_le_self L len

/-- ifesc(): for periods 0 <= t < nt and adoption times amin <= a <= amax the
event time t - a has index (t - a) - emin, emin = -amax, in 0..ne-1 with
ne = nt - amin + amax. -/
theorem ev_idx (nt amin amax t a : ℤ) (ht : 0 ≤ t ∧ t < nt) (ha : amin ≤ a ∧ a ≤ amax) :
    0 ≤ (t - a) - (-amax) ∧ (t - a) - (-amax) < nt - amin + amax := by
  omega

end Crimlab.Nr3
