/-
  crimlab: inst/lean/Rud2.lean

  runtst(type = "ud") (R/runtst.R, .rtud()): the recursion of Rud.lean counts
  the permutations of m distinct values by their number of runs up and down
  (Levene and Wolfowitz; André's insertion argument).

    * sg l: the signs a_i < a_(i+1) of the successive differences; rud l =
      ch (sg l) + 1, the number of runs of equal signs (Runs.ch counts the
      sign changes), as the code counts R.
    * insS s: the sign lists of the m + 1 insertions of a new maximum into a
      list with signs s (front: false :: s; replacing the sign s_i by
      true, false; end: s ++ [true]); sg_aux: the insertions Mathlib's
      permutations'Aux makes have exactly these signs.
    * ins_sum: over the insertions, ∑ X^ch = X^c ((c + 1) + 2 X +
      (n − 1 − c) X²) for c = ch s and n = |s| ≥ 1: c + 1 insertions keep the
      number of runs, 2 add one, the rest add two.
    * cp m = ∑_{permutations l of 0, …, m−1} X^(rud l) (each permutation once:
      perm_mem, perm_nodup); cp_succ: cp (m + 1) = L (m + 1) (cp m), the
      operator of Rud.nx before division by j; cp_G: cp (n + 2) = (n + 2)! G n.
    * ud_count: the number of permutations of m = n + 2 values with r runs up
      and down is (n + 2)! times the coefficient of X^r in Rud.G n, so the
      code's table p is the null law of R when every ordering is equally
      likely; sg_map: R depends on the values only through their order.
-/
import Rud
import Runs

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Polynomial

namespace Crimlab.Rud2

open Crimlab.Runs (ch)

/-- The signs of the successive differences of a list: a_i < a_(i+1). -/
def sg : List ℕ → List Bool
  | a :: b :: t => decide (a < b) :: sg (b :: t)
  | _ => []

/-- The number of runs up and down: runs of equal signs among the m − 1 signs. -/
def rud (l : List ℕ) : ℕ := ch (sg l) + 1

/-- The signs after inserting a new maximum at each of the |s| + 2 places of a list with
signs s: in front (false :: s), in each gap (the gap's sign becomes true, false), at the end
(s ++ [true]). -/
def insS : List Bool → List (List Bool)
  | [] => [[false], [true]]
  | d :: s => (false :: d :: s) :: (true :: false :: s) :: (insS s).tail.map (d :: ·)

/-- Inserting a maximum M into a nonempty list l in every place (Mathlib's permutations'Aux)
gives the sign lists insS (sg l). -/
theorem sg_aux (M : ℕ) : ∀ (l : List ℕ), l ≠ [] → (∀ x ∈ l, x < M) →
    (List.permutations'Aux M l).map sg = insS (sg l)
  | [], h, _ => absurd rfl h
  | [a], _, hl => by
    have ha : ¬ M < a := not_lt.2 (hl a (by simp)).le
    simp [List.permutations'Aux, sg, insS, ha, hl a (by simp)]
  | a :: b :: t, _, hl => by
    have ha : ¬ M < a := not_lt.2 (hl a (by simp)).le
    have hMa : a < M := hl a (by simp)
    have ih := sg_aux M (b :: t) (by simp) (fun x hx => hl x (by simp_all))
    have htl : (List.permutations'Aux M t).map (fun u => sg (b :: u)) = (insS (sg (b :: t))).tail := by
      rw [← ih]; simp [List.permutations'Aux, Function.comp_def]
    have e : sg (a :: b :: t) = decide (a < b) :: sg (b :: t) := rfl
    rw [e, insS, ← htl]
    have hbM : b ≤ M := (hl b (by simp)).le
    simp [List.permutations'Aux, sg, ha, hMa, hbM, Function.comp_def]

/-- 1 if two signs differ, as ch counts them. -/
def zz (d e : Bool) : ℚ[X] := if d then (if e then 0 else 1) else 1

/-- ∑ X^ch (d :: v) over the gap and end insertions of s (all but the front one). -/
def uu (d : Bool) (s : List Bool) : ℚ[X] := ((insS s).tail.map (fun v => X ^ ch (d :: v))).sum

lemma uu_nil (d : Bool) : uu d [] = X ^ ch [d, true] := by simp [uu, insS]

lemma uu_cons (d e : Bool) (s : List Bool) :
    uu d (e :: s) = X ^ ch (d :: true :: false :: s) + X ^ (if d = e then 0 else 1) * uu e s := by
  simp only [uu, insS, List.tail_cons, List.map_cons, List.sum_cons, List.map_map]
  congr 1
  rw [← List.sum_map_mul_left]
  congr 1
  refine List.map_congr_left fun v _ => ?_
  simp only [Function.comp_apply, ch, pow_add]

/-- Closed form of uu: with c = ch (d :: e :: s), the |s| + 2 places give
X^c ((c + 1 − zz d e) + X + (|s| − c + zz d e) X²). -/
theorem uu_cf : ∀ (s : List Bool) (d e : Bool), uu d (e :: s) =
    X ^ ch (d :: e :: s) * ((ch (d :: e :: s) : ℚ[X]) + 1 - zz d e + X +
      ((s.length : ℚ[X]) - (ch (d :: e :: s) : ℚ[X]) + zz d e) * X ^ 2)
  | [], d, e => by
    rw [uu_cons, uu_nil]
    cases d <;> cases e <;> simp [ch, zz] <;> ring
  | f :: s, d, e => by
    rw [uu_cons, uu_cf s e f]
    cases d <;> cases e <;> cases f <;> simp [ch, zz] <;> ring

/-- Over the insertions of a maximum, for signs s with |s| = n ≥ 1 and c = ch s:
∑ X^ch = X^c ((c + 1) + 2 X + (n − 1 − c) X²). -/
theorem ins_sum (s : List Bool) (hs : s ≠ []) :
    ((insS s).map (fun v => X ^ ch v)).sum =
      X ^ ch s * ((ch s : ℚ[X]) + 1 + 2 * X + ((s.length : ℚ[X]) - 1 - (ch s : ℚ[X])) * X ^ 2) := by
  match s, hs with
  | [d], _ => cases d <;> simp [insS, ch] <;> ring
  | d :: e :: s, _ =>
    have h := uu_cf s d e
    simp only [uu, insS, List.map_cons, List.sum_cons, List.tail_cons, List.map_map,
      Function.comp_def] at h ⊢
    rw [h]
    cases d <;> cases e <;> simp [ch, zz] <;> ring

/-- The step operator of .rtud() before division by j (Rud.nx j g = (1/j) L j g). -/
def L (j : ℚ) (g : ℚ[X]) : ℚ[X] :=
  X * derivative g + C 2 * X * g + C (j - 2) * X ^ 2 * g - X ^ 3 * derivative g

lemma L_add (j : ℚ) (f g : ℚ[X]) : L j (f + g) = L j f + L j g := by
  simp only [L, derivative_add]; ring

lemma L_sum (j : ℚ) {α : Type*} (F : α → ℚ[X]) : ∀ ls : List α,
    L j ((ls.map F).sum) = (ls.map fun a => L j (F a)).sum
  | [] => by simp [L]
  | a :: ls => by rw [List.map_cons, List.sum_cons, L_add, L_sum j F ls, List.map_cons, List.sum_cons]

lemma L_pow (j : ℚ) (c : ℕ) : L j (X ^ (c + 1)) =
    X ^ (c + 1) * ((c : ℚ[X]) + 1 + 2 * X + (C j - 2 - ((c : ℚ[X]) + 1)) * X ^ 2) := by
  simp only [L, derivative_X_pow, Nat.add_sub_cancel, map_sub, map_ofNat, map_natCast, Nat.cast_add,
    Nat.cast_one, map_add, map_one]
  ring

/-- L commutes with constant factors. -/
lemma L_smul (j a : ℚ) (g : ℚ[X]) : L j (C a * g) = C a * L j g := by
  simp only [L, derivative_mul, derivative_C, zero_mul, zero_add]; ring

/-- Rud.nx j g = (1/j) L j g, so j · nx j g = L j g. -/
lemma L_nx {j : ℚ} (hj : j ≠ 0) (g : ℚ[X]) : C j * Rud.nx j g = L j g := by
  rw [Rud.nx, ← mul_assoc, ← C_mul, mul_one_div_cancel hj, C_1, one_mul]; rfl

/-- sg has one sign fewer than the list. -/
lemma sg_length : ∀ l : List ℕ, (sg l).length = l.length - 1
  | [] => rfl
  | [_] => rfl
  | a :: b :: t => by simp [sg, sg_length (b :: t)]

/-- One permutation l of m ≥ 2 values below M: the m + 1 insertions of M contribute
L (m + 1) (X^(rud l)). -/
theorem ins_perm (M : ℕ) (l : List ℕ) (hl : 2 ≤ l.length) (hM : ∀ x ∈ l, x < M) :
    ((List.permutations'Aux M l).map fun u => X ^ rud u).sum = L ((l.length : ℚ) + 1) (X ^ rud l) := by
  have hne : l ≠ [] := by rintro rfl; simp at hl
  have hs : sg l ≠ [] := by
    intro h; have := sg_length l; rw [h] at this; simp at this; omega
  have e1 : ((List.permutations'Aux M l).map fun u => (X : ℚ[X]) ^ rud u) =
      ((List.permutations'Aux M l).map sg).map fun v => X * X ^ ch v := by
    rw [List.map_map]; exact List.map_congr_left fun u _ => by simp [rud, pow_succ, mul_comm]
  rw [e1, sg_aux M l hne hM, List.sum_map_mul_left, ins_sum _ hs, rud, L_pow, sg_length]
  rw [Nat.cast_sub (by omega)]
  simp only [map_add, map_natCast, map_one]
  push_cast
  ring

/-- The orderings: every permutation of 0, …, m − 1 once (Mathlib's permutations'). -/
def perms (m : ℕ) : List (List ℕ) := (List.range m).reverse.permutations'

lemma perm_mem (m : ℕ) (l : List ℕ) : l ∈ perms m ↔ l.Perm (List.range m) := by
  rw [perms, List.mem_permutations']
  exact ⟨fun h => h.trans (List.reverse_perm _), fun h => h.trans (List.reverse_perm _).symm⟩

lemma perm_nodup (m : ℕ) : (perms m).Nodup :=
  (List.permutations_perm_permutations' _).nodup_iff.1
    (List.nodup_permutations _ (List.nodup_reverse.2 List.nodup_range))

/-- The counting polynomial ∑_{orderings l of m values} X^(rud l). -/
def cp (m : ℕ) : ℚ[X] := ((perms m).map fun l => X ^ rud l).sum

/-- Insertion of the maximum m: cp (m + 1) = L (m + 1) (cp m) for m ≥ 2. -/
theorem cp_succ (m : ℕ) (hm : 2 ≤ m) : cp (m + 1) = L ((m : ℚ) + 1) (cp m) := by
  have hr : (List.range (m + 1)).reverse = m :: (List.range m).reverse := by
    simp [List.range_succ]
  simp only [cp, perms]
  rw [hr, List.permutations', List.flatMap, List.map_flatten, List.sum_flatten, List.map_map,
    List.map_map, L_sum]
  refine congrArg List.sum (List.map_congr_left fun l hl => ?_)
  have hp := (perm_mem m l).1 hl
  have hlen : l.length = m := by rw [hp.length_eq, List.length_range]
  simp only [Function.comp_apply]
  rw [ins_perm m l (by omega) (fun x hx => List.mem_range.1 (hp.subset hx)), hlen]

/-- The code's table times (n + 2)!: cp (n + 2) = (n + 2)! G n. -/
theorem cp_G : ∀ n : ℕ, cp (n + 2) = C ((n + 2).factorial : ℚ) * Rud.G n
  | 0 => by
    simp [cp, perms, List.range_succ, List.permutations', List.permutations'Aux, rud, sg, ch, Rud.G,
      map_ofNat]
    ring
  | n + 1 => by
    rw [cp_succ (n + 2) (by omega), show ((n + 2 : ℕ) : ℚ) + 1 = (n : ℚ) + 3 by push_cast; ring,
      cp_G n, L_smul, Rud.G, ← L_nx (by positivity : ((n : ℚ) + 3) ≠ 0), ← mul_assoc, ← C_mul,
      Nat.factorial_succ (n + 2)]
    congr 2
    push_cast
    ring

/-- The coefficient of X^r in ∑ X^(f l) counts the l with f l = r. -/
lemma coeff_sum {α : Type*} (f : α → ℕ) (r : ℕ) : ∀ ls : List α,
    ((ls.map fun a => (X : ℚ[X]) ^ f a).sum).coeff r = (ls.countP fun a => f a = r : ℕ)
  | [] => by simp
  | a :: ls => by
    rw [List.map_cons, List.sum_cons, coeff_add, coeff_sum f r ls, coeff_X_pow, List.countP_cons]
    by_cases h : f a = r
    · simp [h]; ring
    · simp [h, Ne.symm h]

/-- runtst(type = "ud"): among the (n + 2)! orderings of m = n + 2 distinct values (each
permutation of 0, …, m − 1 once), the number with r runs up and down is (n + 2)! times the
coefficient of X^r in Rud.G n, the code's table: P(R = r) = coeff_r (G n) under the null
hypothesis that every ordering is equally likely. -/
theorem ud_count (n r : ℕ) :
    (((perms (n + 2)).countP fun l => rud l = r : ℕ) : ℚ) = (n + 2).factorial * (Rud.G n).coeff r := by
  rw [← coeff_sum rud r, ← cp, cp_G, coeff_C_mul]

/-- R depends on the values only through their order: a strictly increasing map leaves the
signs unchanged, so the law over m distinct reals is the law over the permutations. -/
theorem sg_map {f : ℕ → ℕ} (hf : StrictMono f) : ∀ l : List ℕ, sg (l.map f) = sg l
  | [] => rfl
  | [_] => rfl
  | a :: b :: t => by
    simp only [List.map_cons, sg, hf.lt_iff_lt]
    rw [← List.map_cons, sg_map hf (b :: t)]

end Crimlab.Rud2
