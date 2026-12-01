/-
  crimlab: inst/lean/Runs.lean

  runtst(type = "ab") as coded (R/runtst.R, .rtab): the exact null law of
  the number of runs r = 1 + (number of changes) in a binary sequence with
  n1 values of one type and n2 of the other, every arrangement equally
  likely, and its mean 1 + 2 n1 n2/n and variance
  2 n1 n2 (2 n1 n2 − n)/(n² (n − 1)).

    * seqs a b: the arrangements of a `true` and b `false` (mem_seqs);
      card_seqs: there are C(a + b, a).
    * ch l: the number of adjacent unequal pairs, so runs = ch + 1.
    * cnt_*: the number of arrangements with r runs is
      2 C(n1−1, k−1) C(n2−1, k−1) for r = 2k and
      C(n1−1, k) C(n2−1, k−1) + C(n1−1, k−1) C(n2−1, k) for r = 2k + 1,
      the code's formula; by recursion on the first value and the
      composition count comp n m (m positive parts of n: C(n−1, m−1)).
    * mean and second moment of ch over all arrangements, hence the
      code's mean and variance.

  Source: A. Wald and J. Wolfowitz, On a test whether two samples are from
  the same population, The Annals of Mathematical Statistics 11(2) (1940),
  147-162, doi:10.1214/aoms/1177731909: the counts (7) and (8) on p. 150
  (runs_even, runs_odd; (8) is stated there for 2k - 1 runs), the mean (12)
  and the variance (13) on p. 151 (runs_mean, runs_var).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

open Finset

namespace Crimlab.Runs

/-- Prepend a value. -/
def cs (x : Bool) : List Bool ↪ List Bool := ⟨List.cons x, List.cons_injective⟩

/-- The arrangements of a values `true` and b values `false`. -/
def seqs : ℕ → ℕ → Finset (List Bool)
  | 0, 0 => {[]}
  | a + 1, 0 => (seqs a 0).map (cs true)
  | 0, b + 1 => (seqs 0 b).map (cs false)
  | a + 1, b + 1 => ((seqs a (b + 1)).map (cs true)).disjUnion ((seqs (a + 1) b).map (cs false))
      (by
        rw [Finset.disjoint_left]
        intro l h1 h2
        rw [Finset.mem_map] at h1 h2
        obtain ⟨u, -, rfl⟩ := h1
        obtain ⟨v, -, hv⟩ := h2
        exact Bool.false_ne_true (List.cons.inj hv).1)

/-- Number of adjacent unequal pairs: the code's sum(a[-1] != a[-n]). -/
def ch : List Bool → ℕ
  | x :: y :: t => (if x = y then 0 else 1) + ch (y :: t)
  | _ => 0

lemma ch_same (x : Bool) (t : List Bool) : ch (x :: x :: t) = ch (x :: t) := by simp [ch]
lemma ch_diff (x : Bool) (t : List Bool) : ch (x :: (!x) :: t) = ch ((!x) :: t) + 1 := by
  cases x <;> simp [ch, add_comm]
lemma ch_one (x : Bool) : ch [x] = 0 := rfl

variable {M : Type*} [AddCommMonoid M] (f : List Bool → M)

lemma sum_00 : ∑ l ∈ seqs 0 0, f l = f [] := by simp [seqs]
lemma sum_s0 (a : ℕ) : ∑ l ∈ seqs (a + 1) 0, f l = ∑ t ∈ seqs a 0, f (true :: t) := by
  rw [seqs, sum_map]; rfl
lemma sum_0s (b : ℕ) : ∑ l ∈ seqs 0 (b + 1), f l = ∑ t ∈ seqs 0 b, f (false :: t) := by
  rw [seqs, sum_map]; rfl
lemma sum_ss (a b : ℕ) : ∑ l ∈ seqs (a + 1) (b + 1), f l =
    ∑ t ∈ seqs a (b + 1), f (true :: t) + ∑ t ∈ seqs (a + 1) b, f (false :: t) := by
  rw [seqs, sum_disjUnion, sum_map, sum_map]; rfl

/-- There are C(a + b, a) arrangements. -/
theorem card_seqs : ∀ a b, (seqs a b).card = (a + b).choose a
  | 0, 0 => by simp [seqs]
  | a + 1, 0 => by rw [seqs, card_map, card_seqs a 0]; simp
  | 0, b + 1 => by rw [seqs, card_map, card_seqs 0 b]; simp
  | a + 1, b + 1 => by
    rw [seqs, card_disjUnion, card_map, card_map, card_seqs a (b + 1), card_seqs (a + 1) b,
      show a + 1 + (b + 1) = (a + b + 1) + 1 by ring, Nat.choose_succ_succ,
      show a + (b + 1) = a + b + 1 by ring, show a + 1 + b = a + b + 1 by ring]

/-- seqs a b holds exactly the lists with a `true` and b `false`. -/
theorem mem_seqs : ∀ (l : List Bool) (a b : ℕ), l ∈ seqs a b ↔ l.count true = a ∧ l.count false = b
  | [], 0, 0 => by simp [seqs]
  | [], a + 1, 0 => by rw [seqs, mem_map]; simp [cs]
  | [], 0, b + 1 => by rw [seqs, mem_map]; simp [cs]
  | [], a + 1, b + 1 => by rw [seqs, mem_disjUnion, mem_map, mem_map]; simp [cs]
  | x :: t, a, b => by
    have ih := mem_seqs t
    cases a <;> cases b <;> cases x <;> simp [seqs, cs, ih]

theorem ch_map : ∀ l : List Bool, ch (l.map not) = ch l
  | x :: y :: t => by
    have := ch_map (y :: t)
    simp only [List.map_cons] at this ⊢
    simp only [ch, this, Bool.not_inj_iff]
  | [] => rfl
  | [_] => rfl

/-- Exchanging the two types: ∑_{seqs a b} f(not l) = ∑_{seqs b a} f. -/
theorem sum_swap : ∀ (a b : ℕ) (f : List Bool → M), ∑ l ∈ seqs a b, f (l.map not) = ∑ l ∈ seqs b a, f l
  | 0, 0, f => by simp [sum_00]
  | a + 1, 0, f => by rw [sum_s0, sum_0s]; exact sum_swap a 0 (fun l => f (false :: l))
  | 0, b + 1, f => by rw [sum_0s, sum_s0]; exact sum_swap 0 b (fun l => f (true :: l))
  | a + 1, b + 1, f => by
    rw [sum_ss, sum_ss, add_comm]
    simp only [List.map_cons, Bool.not_true, Bool.not_false]
    rw [sum_swap a (b + 1) (fun l => f (false :: l)), sum_swap (a + 1) b (fun l => f (true :: l))]

/-- P a b g = ∑_{t ∈ seqs a b} g(ch(true :: t)): sequences starting with `true`. -/
def P (a b : ℕ) (g : ℕ → M) : M := ∑ t ∈ seqs a b, g (ch (true :: t))

lemma pF (a b : ℕ) (g : ℕ → M) : ∑ t ∈ seqs a b, g (ch (false :: t)) = P b a g := by
  rw [P, ← sum_swap a b]
  apply sum_congr rfl; intro t _
  rw [show true :: t.map not = (false :: t).map not from rfl, ch_map]

lemma p00 (g : ℕ → M) : P 0 0 g = g 0 := by rw [P, sum_00]; rfl
lemma ps0 (a : ℕ) (g : ℕ → M) : P (a + 1) 0 g = P a 0 g := by
  rw [P, sum_s0]; simp only [ch_same]; rfl
lemma p0s (b : ℕ) (g : ℕ → M) : P 0 (b + 1) g = P b 0 (fun c => g (c + 1)) := by
  rw [P, sum_0s, ← pF]; apply sum_congr rfl; intro t _; rw [show true :: false :: t = true :: (!true) :: t from rfl, ch_diff]; rfl
lemma pss (a b : ℕ) (g : ℕ → M) : P (a + 1) (b + 1) g = P a (b + 1) g + P b (a + 1) (fun c => g (c + 1)) := by
  have e : ∑ t ∈ seqs (a + 1) b, g (ch (true :: false :: t)) = P b (a + 1) (fun c => g (c + 1)) := by
    rw [← pF]; apply sum_congr rfl; intro t _
    rw [show true :: false :: t = true :: (!true) :: t from rfl, ch_diff]; rfl
  rw [P, sum_ss]; simp only [ch_same]; rw [e]; rfl

/-- comp n m: the number of compositions of n into m positive parts. -/
def comp : ℕ → ℕ → ℕ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 0
  | n + 1, m + 1 => n.choose m

lemma comp_succ (n m : ℕ) : comp (n + 1) (m + 1) = comp n (m + 1) + comp n m := by
  rcases n with _ | n <;> rcases m with _ | m <;> simp [comp, Nat.choose_succ_succ', add_comm]

lemma p_zero (a b : ℕ) : P a b (fun _ => (0 : ℕ)) = 0 := by simp [P]

/-- Arrangements of a + 1 `true` (first) and b `false` with c changes:
comp(a + 1, ⌊c/2⌋ + 1) comp(b, ⌈c/2⌉). -/
theorem cnt : ∀ a b c : ℕ, P a b (fun x => if x = c then 1 else 0) = comp (a + 1) (c / 2 + 1) * comp b ((c + 1) / 2)
  | 0, 0, c => by
    rw [p00]; rcases c with _ | c
    · simp [comp]
    · rw [show (c + 1 + 1) / 2 = c / 2 + 1 by omega]; simp [comp]
  | a + 1, 0, c => by
    rw [ps0, cnt a 0 c]; rcases c with _ | c
    · simp [comp]
    · rw [show (c + 1 + 1) / 2 = c / 2 + 1 by omega]; simp [comp]
  | 0, b + 1, c => by
    rw [p0s]; rcases c with _ | c
    · simp only [Nat.add_one_ne_zero, ↓reduceIte, p_zero]; simp [comp]
    · simp only [Nat.add_right_cancel_iff]
      rw [cnt b 0 c]; rcases c with _ | c
      · simp [comp]
      · rw [show (c + 1 + 1) / 2 = c / 2 + 1 by omega]
        simp [comp]
  | a + 1, b + 1, c => by
    rw [pss, cnt a (b + 1) c]; rcases c with _ | c
    · simp only [Nat.add_one_ne_zero, ↓reduceIte, p_zero]; simp [comp]
    · simp only [Nat.add_right_cancel_iff]
      rw [cnt b (a + 1) c, show (c + 1 + 1) / 2 = c / 2 + 1 by omega, comp_succ (a + 1) ((c + 1) / 2)]
      ring
termination_by a b => a + b

/-- Arrangements of a + 1 `true` and b + 1 `false` with r + 1 runs. -/
theorem cnt_runs (a b r : ℕ) : ((seqs (a + 1) (b + 1)).filter (fun l => ch l + 1 = r + 1)).card =
    comp (a + 1) (r / 2 + 1) * comp (b + 1) ((r + 1) / 2) +
      comp (b + 1) (r / 2 + 1) * comp (a + 1) ((r + 1) / 2) := by
  have e1 : ∑ t ∈ seqs a (b + 1), (if ch (true :: t) + 1 = r + 1 then 1 else 0) =
      P a (b + 1) (fun x => if x = r then 1 else 0) := by simp [P]
  have e2 : ∑ t ∈ seqs (a + 1) b, (if ch (false :: t) + 1 = r + 1 then 1 else 0) =
      P b (a + 1) (fun x => if x = r then 1 else 0) := by rw [← pF]; simp
  rw [card_filter, sum_ss, e1, e2, cnt, cnt]

/-- runtst(): with n1, n2 ≥ 1 there are 2 C(n1−1, k−1) C(n2−1, k−1)
arrangements with 2k runs (the code's even case; Wald and Wolfowitz 1940,
(7), p. 150). -/
theorem runs_even {n1 n2 k : ℕ} (h1 : 1 ≤ n1) (h2 : 1 ≤ n2) (hk : 1 ≤ k) :
    ((seqs n1 n2).filter (fun l => ch l + 1 = 2 * k)).card =
      2 * (n1 - 1).choose (k - 1) * (n2 - 1).choose (k - 1) := by
  obtain ⟨a, rfl⟩ : ∃ a, n1 = a + 1 := ⟨n1 - 1, by omega⟩
  obtain ⟨b, rfl⟩ : ∃ b, n2 = b + 1 := ⟨n2 - 1, by omega⟩
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  rw [show 2 * (j + 1) = (2 * j + 1) + 1 by ring, cnt_runs,
    show (2 * j + 1) / 2 = j by omega, show (2 * j + 1 + 1) / 2 = j + 1 by omega]
  simp only [comp, Nat.add_sub_cancel]; ring

/-- runtst(): with n1, n2, k ≥ 1 there are C(n1−1, k) C(n2−1, k−1) +
C(n1−1, k−1) C(n2−1, k) arrangements with 2k + 1 runs (the odd case; Wald
and Wolfowitz 1940, (8), p. 150, with k + 1 for their k). -/
theorem runs_odd {n1 n2 k : ℕ} (h1 : 1 ≤ n1) (h2 : 1 ≤ n2) (hk : 1 ≤ k) :
    ((seqs n1 n2).filter (fun l => ch l + 1 = 2 * k + 1)).card =
      (n1 - 1).choose k * (n2 - 1).choose (k - 1) + (n1 - 1).choose (k - 1) * (n2 - 1).choose k := by
  obtain ⟨a, rfl⟩ : ∃ a, n1 = a + 1 := ⟨n1 - 1, by omega⟩
  obtain ⟨b, rfl⟩ : ∃ b, n2 = b + 1 := ⟨n2 - 1, by omega⟩
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  rw [cnt_runs, show 2 * (j + 1) / 2 = j + 1 by omega, show (2 * (j + 1) + 1) / 2 = j + 1 by omega]
  simp only [comp, Nat.add_sub_cancel]; ring

lemma p_succ (a b : ℕ) (g : ℕ → ℕ) : P a b (fun c => g c + 1) = P a b g + (a + b).choose a := by
  simp [P, sum_add_distrib, card_seqs]

lemma p_a0 : ∀ (a : ℕ) (g : ℕ → ℕ), P a 0 g = g 0
  | 0, g => p00 g
  | a + 1, g => by rw [ps0, p_a0 a g]

lemma s_zero : ∀ a, P a 0 (fun c => c) = 0
  | 0 => p00 _
  | a + 1 => by rw [ps0, s_zero a]

/-- Sum of the changes over the sequences true :: t, t ∈ seqs a (b + 1):
(2a + 1) C(a + b, a). -/
theorem s_closed : ∀ a b, P a (b + 1) (fun c => c) = (2 * a + 1) * (a + b).choose a
  | 0, b => by rw [p0s, p_succ b 0 (fun c => c), s_zero]; simp
  | a + 1, b => by
    rw [pss, p_succ b (a + 1) (fun c => c), s_closed a b, s_closed b a]
    have h1 := Nat.add_one_mul_choose_eq (a + b) a
    have h2 : (b + a).choose b = (a + b).choose a := by rw [add_comm b a, ← Nat.choose_symm_add]
    have h3 : (b + (a + 1)).choose b = (a + 1 + b).choose (a + 1) := by
      rw [show b + (a + 1) = (a + 1) + b by ring, ← Nat.choose_symm_add]
    rw [h2, h3, show a + 1 + b = a + b + 1 by ring]
    nlinarith [h1]
termination_by a b => a + b

lemma p_sq (a b : ℕ) : P a b (fun c => (c + 1) ^ 2) =
    P a b (fun c => c ^ 2) + 2 * P a b (fun c => c) + (a + b).choose a := by
  simp only [P, add_sq, mul_one, one_pow, sum_add_distrib, mul_sum, sum_const, card_seqs,
    smul_eq_mul]

lemma q_one : P 1 1 (fun c => c ^ 2) = 5 := by
  rw [show (1 : ℕ) = 0 + 1 from rfl, pss, p0s, p0s, p00, p00]
  norm_num

/-- Sum of the squared changes over true :: t, t ∈ seqs a (b + 1):
(a + b) Q = ((2a + 1)² b + 4a² + a) C(a + b, a). -/
theorem q_closed : ∀ a b, ((P a (b + 1) (fun c => c ^ 2) : ℕ) : ℚ) * (a + b) =
    ((2 * a + 1) ^ 2 * b + 4 * a ^ 2 + a) * ((a + b).choose a : ℕ)
  | 0, b => by
    rw [p0s, p_sq, p_a0, p_a0]; simp
  | a + 1, b => by
    have hr : P (a + 1) (b + 1) (fun c => c ^ 2) = P a (b + 1) (fun c => c ^ 2) +
        (P b (a + 1) (fun c => c ^ 2) + 2 * P b (a + 1) (fun c => c) + (b + (a + 1)).choose b) := by
      rw [pss, p_sq]
    rcases Nat.eq_zero_or_pos (a + b) with h0 | h0
    · obtain ⟨rfl, rfl⟩ : a = 0 ∧ b = 0 := by omega
      rw [show (0 : ℕ) + 1 = 1 from rfl, q_one]; norm_num
    · have iha := q_closed a b
      have ihb := q_closed b a
      have e1 := Nat.add_one_mul_choose_eq (a + b) a
      have h2 : (b + a).choose b = (a + b).choose a := by rw [add_comm b a, ← Nat.choose_symm_add]
      have h3 : (b + (a + 1)).choose b = (a + 1 + b).choose (a + 1) := by
        rw [show b + (a + 1) = (a + 1) + b by ring, ← Nat.choose_symm_add]
      rw [hr, s_closed b a, h2, h3, show a + 1 + b = a + b + 1 by ring]
      rw [h2] at ihb
      have hab : (0 : ℚ) < a + b := by exact_mod_cast h0
      have hq1 : ((P a (b + 1) (fun c => c ^ 2) : ℕ) : ℚ) = ((2 * a + 1) ^ 2 * b + 4 * a ^ 2 + a) * ((a + b).choose a : ℕ) / (a + b) := by
        rw [eq_div_iff hab.ne', iha]
      have hq2 : ((P b (a + 1) (fun c => c ^ 2) : ℕ) : ℚ) = ((2 * b + 1) ^ 2 * a + 4 * b ^ 2 + b) * ((a + b).choose a : ℕ) / (a + b) := by
        rw [eq_div_iff hab.ne', ← ihb]; ring
      have hy : (((a + b + 1).choose (a + 1) : ℕ) : ℚ) = (a + b + 1) * ((a + b).choose a : ℕ) / (a + 1) := by
        rw [eq_div_iff (by positivity)]; exact_mod_cast e1.symm
      push_cast
      rw [hq1, hq2, hy]
      field_simp
      ring
termination_by a b => a + b

lemma tot (g : ℕ → ℕ) (a b : ℕ) :
    ∑ l ∈ seqs (a + 1) (b + 1), g (ch l) = P a (b + 1) g + P b (a + 1) g := by
  rw [sum_ss, pF]; rfl

lemma choose_rel (a b : ℕ) : (a + b + 1 + 1).choose (a + 1) * ((a + 1) * (b + 1)) =
    (a + b + 1 + 1) * (a + b + 1) * (a + b).choose a := by
  have e1 := Nat.add_one_mul_choose_eq (a + b + 1) a
  have e2 := Nat.choose_mul_succ_eq (a + b) a
  rw [show a + b + 1 - a = b + 1 by omega] at e2
  calc (a + b + 1 + 1).choose (a + 1) * ((a + 1) * (b + 1))
      = ((a + b + 1 + 1).choose (a + 1) * (a + 1)) * (b + 1) := by ring
    _ = (a + b + 1 + 1) * ((a + b + 1).choose a * (b + 1)) := by rw [← e1]; ring
    _ = (a + b + 1 + 1) * (a + b + 1) * (a + b).choose a := by rw [← e2]; ring

lemma sum_ch (a b : ℕ) : (∑ l ∈ seqs (a + 1) (b + 1), ch l) = 2 * (a + b + 1) * (a + b).choose a := by
  have h := tot (fun c => c) a b
  have h2 : (b + a).choose b = (a + b).choose a := by rw [add_comm b a, ← Nat.choose_symm_add]
  rw [h, s_closed, s_closed, h2]; ring

lemma n_eq (a b : ℕ) : (((a + 1 + (b + 1)).choose (a + 1) : ℕ) : ℝ) =
    (a + b + 2) * (a + b + 1) * ((a + b).choose a : ℕ) / ((a + 1) * (b + 1)) := by
  rw [eq_div_iff (by positivity), show a + 1 + (b + 1) = a + b + 1 + 1 by ring]
  exact_mod_cast choose_rel a b

/-- runtst(type = "ab"): the null mean of the number of runs r = ch + 1 over
the C(n, n1) equally likely arrangements is 1 + 2 n1 n2 / n (the code's mu;
Wald and Wolfowitz 1940, (12), p. 151). -/
theorem runs_mean {n1 n2 : ℕ} (h1 : 1 ≤ n1) (h2 : 1 ≤ n2) :
    (∑ l ∈ seqs n1 n2, ((ch l : ℝ) + 1)) / ((n1 + n2).choose n1 : ℕ) =
      1 + 2 * n1 * n2 / (n1 + n2) := by
  obtain ⟨a, rfl⟩ : ∃ a, n1 = a + 1 := ⟨n1 - 1, by omega⟩
  obtain ⟨b, rfl⟩ : ∃ b, n2 = b + 1 := ⟨n2 - 1, by omega⟩
  have hs : ∑ l ∈ seqs (a + 1) (b + 1), (ch l : ℝ) = 2 * (a + b + 1) * ((a + b).choose a : ℕ) := by
    exact_mod_cast sum_ch a b
  have hX : (0 : ℝ) < ((a + b).choose a : ℕ) := by exact_mod_cast Nat.choose_pos (by omega)
  rw [sum_add_distrib, hs, sum_const, card_seqs, nsmul_eq_mul, mul_one, n_eq]
  push_cast
  field_simp
  ring

/-- runtst(type = "ab"): the null variance of the number of runs is
2 n1 n2 (2 n1 n2 − n) / (n² (n − 1)) (the code's v; Wald and Wolfowitz 1940,
(13), p. 151). -/
theorem runs_var {n1 n2 : ℕ} (h1 : 1 ≤ n1) (h2 : 1 ≤ n2) :
    (∑ l ∈ seqs n1 n2, ((ch l : ℝ) + 1 - (1 + 2 * (n1 : ℝ) * n2 / (n1 + n2))) ^ 2) /
      ((n1 + n2).choose n1 : ℕ) =
      2 * (n1 : ℝ) * n2 * (2 * n1 * n2 - (n1 + n2)) / (((n1 : ℝ) + n2) ^ 2 * ((n1 + n2) - 1)) := by
  obtain ⟨a, rfl⟩ : ∃ a, n1 = a + 1 := ⟨n1 - 1, by omega⟩
  obtain ⟨b, rfl⟩ : ∃ b, n2 = b + 1 := ⟨n2 - 1, by omega⟩
  push_cast
  set m : ℝ := 2 * ((a : ℝ) + 1) * ((b : ℝ) + 1) / ((a : ℝ) + 1 + ((b : ℝ) + 1))
  have e : ∀ l ∈ seqs (a + 1) (b + 1), ((ch l : ℝ) + 1 - (1 + m)) ^ 2 =
      (ch l : ℝ) ^ 2 - 2 * m * ch l + m ^ 2 := fun l _ => by ring
  have hs : ∑ l ∈ seqs (a + 1) (b + 1), (ch l : ℝ) = 2 * (a + b + 1) * ((a + b).choose a : ℕ) := by
    exact_mod_cast sum_ch a b
  have hq : ∑ l ∈ seqs (a + 1) (b + 1), (ch l : ℝ) ^ 2 =
      ((P a (b + 1) (fun c => c ^ 2) : ℕ) : ℝ) + ((P b (a + 1) (fun c => c ^ 2) : ℕ) : ℝ) := by
    exact_mod_cast tot (fun c => c ^ 2) a b
  rw [sum_congr rfl e, sum_add_distrib, sum_sub_distrib, ← mul_sum, hs, hq, sum_const, card_seqs,
    nsmul_eq_mul, n_eq]
  rcases Nat.eq_zero_or_pos (a + b) with h0 | h0
  · obtain ⟨rfl, rfl⟩ : a = 0 ∧ b = 0 := by omega
    have q01 : P 0 (0 + 1) (fun c => c ^ 2) = 1 := by rw [p0s, p00]; norm_num
    rw [q01]; simp only [m]; norm_num
  · have h2 : (b + a).choose b = (a + b).choose a := by rw [add_comm b a, ← Nat.choose_symm_add]
    have iha := congrArg (fun x : ℚ => (x : ℝ)) (q_closed a b)
    have ihb := congrArg (fun x : ℚ => (x : ℝ)) (q_closed b a)
    rw [h2] at ihb
    push_cast at iha ihb
    have hab : (0 : ℝ) < a + b := by exact_mod_cast h0
    have hq1 : ((P a (b + 1) (fun c => c ^ 2) : ℕ) : ℝ) = ((2 * a + 1) ^ 2 * b + 4 * a ^ 2 + a) * ((a + b).choose a : ℕ) / (a + b) := by
      rw [eq_div_iff hab.ne', iha]
    have hq2 : ((P b (a + 1) (fun c => c ^ 2) : ℕ) : ℝ) = ((2 * b + 1) ^ 2 * a + 4 * b ^ 2 + b) * ((a + b).choose a : ℕ) / (a + b) := by
      rw [eq_div_iff hab.ne', ← ihb]; ring
    have hX : (0 : ℝ) < ((a + b).choose a : ℕ) := by exact_mod_cast Nat.choose_pos (by omega)
    have hn1 : (a : ℝ) + 1 + ((b : ℝ) + 1) - 1 ≠ 0 := by
      have : (0 : ℝ) ≤ a := by positivity
      have : (0 : ℝ) ≤ b := by positivity
      linarith
    rw [hq1, hq2]; simp only [m]
    field_simp
    ring

end Crimlab.Runs
