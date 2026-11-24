/-
  crimlab: inst/lean/Nr1.lean

  Places, grids, steps and paths, read from the C kernels.

    * bufexp(): the count and the weighted count of sources within r do
      not fall as r grows; some source lies within r exactly when the
      nearest distance is at most r.
    * bufas(): a place put in the comparison group lies farther than the
      buffer from every site and within r of a comparison site.
    * hsper(): the cell floor((x - x0) / c) holds x; the number of hot
      cells max(1, ceil(top m)) is at most m.
    * lagrprt(): one particle step x + u dt + f z moves the mean of the
      particles by u dt + f mean(z).
    * advdif2d(): under the stability bound of the code one upwind step is
      a convex combination of the five stencil values (no new extremes).
    * kdsurf(): the separable grid evaluation exp(-dx^2/2) exp(-dy^2/2)
      equals the pointwise product kernel exp(-(dx^2 + dy^2)/2).
    * prohs(): the contribution 1/(1 + age/tu) / (1 + d/cell) lies in
      (0, 1] and does not rise with the distance.
    * stacel(): every grid node lies in the window.
    * webpt(): the Weiszfeld step p + R/S is the weighted mean with
      weights w_i/d_i and stays below any bound of the points.
    * cvhull(): the pop-then-push step of the monotone chain keeps every
      three consecutive stack points turning left; the area sum taken
      about the first vertex equals the shoelace sum.
    * cutlns(): the end points the code draws lie on the cutting line.
    * rnnhcl(), nnhclu(): the linking thresholds f/sqrt(lambda) and
      0.5 sqrt(A/m) + z sqrt((4 - pi) A/(4 pi))/m do not rise.
    * crwalk(): the closed form of the expected squared displacement is
      k E[l^2] + 2 E[l]^2 sum_{i<j<k} c^(j-i); at c = 1 the double sum is
      k (k - 1)/2.
    * lwss(): the points skipped by delta get a convex combination of the
      two fitted neighbours.
    * locgi(): adding a constant to x leaves the G numerator
      lag - W xbar unchanged; the radicand n S1 - W^2 is not negative.
    * lmspd(): Moran's I of the residuals does not change when they are
      scaled.
    * evfilt(): each Helmert column of the code sums to 0 and has unit
      length.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Nr1

open Finset

/-- bufexp(): the number of sources within r does not fall as r grows. -/
theorem cnt_mono {m : ℕ} (d : Fin m → ℝ) {r s : ℝ} (h : r ≤ s) :
    (univ.filter fun j => d j ≤ r).card ≤ (univ.filter fun j => d j ≤ s).card :=
  card_le_card fun j hj => by
    simp only [mem_filter] at hj ⊢
    exact ⟨hj.1, hj.2.trans h⟩

/-- bufexp(): with weights w >= 0 the weighted count within r does not
fall as r grows. -/
theorem ws_mono {m : ℕ} (d w : Fin m → ℝ) (hw : ∀ j, 0 ≤ w j) {r s : ℝ} (h : r ≤ s) :
    ∑ j ∈ univ.filter (fun j => d j ≤ r), w j ≤ ∑ j ∈ univ.filter (fun j => d j ≤ s), w j :=
  sum_le_sum_of_subset_of_nonneg
    (fun j hj => by
      simp only [mem_filter] at hj ⊢
      exact ⟨hj.1, hj.2.trans h⟩)
    (fun j _ _ => hw j)

/-- bufexp(): some source lies within r exactly when the nearest distance
is at most r. -/
theorem near_iff {m : ℕ} (d : Fin m → ℝ) (hm : (univ : Finset (Fin m)).Nonempty) (r : ℝ) :
    (∃ j, d j ≤ r) ↔ univ.inf' hm d ≤ r := by
  rw [Finset.inf'_le_iff]
  simp

/-- bufas(): the group of a place: 0 treated (within r of a site), 1
comparison (within r of a comparison site and beyond the buffer), else 2. -/
def grp (ds dc r buf : ℝ) : ℕ := if ds ≤ r then 0 else if dc ≤ r ∧ buf < ds then 1 else 2

/-- bufas(): a comparison place is farther than r and than the buffer from
every site, and within r of a comparison site. -/
theorem grp_comp (ds dc r buf : ℝ) (h : grp ds dc r buf = 1) : r < ds ∧ buf < ds ∧ dc ≤ r := by
  unfold grp at h
  by_cases h1 : ds ≤ r
  · rw [if_pos h1] at h
    exact absurd h (by norm_num)
  · rw [if_neg h1] at h
    by_cases h2 : dc ≤ r ∧ buf < ds
    · exact ⟨not_le.mp h1, h2.2, h2.1⟩
    · rw [if_neg h2] at h
      exact absurd h (by norm_num)

/-- hsper(): the cell floor((x - x0) / c) of the code holds x. -/
theorem cell_mem (x x0 c : ℝ) (hc : 0 < c) :
    x0 + (⌊(x - x0) / c⌋ : ℝ) * c ≤ x ∧ x < x0 + ((⌊(x - x0) / c⌋ : ℝ) + 1) * c := by
  have h1 := Int.floor_le ((x - x0) / c)
  have h2 := Int.lt_floor_add_one ((x - x0) / c)
  constructor
  · have := mul_le_mul_of_nonneg_right h1 hc.le
    rw [div_mul_cancel₀ _ hc.ne'] at this
    linarith
  · have := mul_lt_mul_of_pos_right h2 hc
    rw [div_mul_cancel₀ _ hc.ne'] at this
    linarith

/-- hsper(): with top <= 1 the number of hot cells max(1, ceil(top m)) is
at most the m occupied cells. -/
theorem kh_le (top : ℝ) (m : ℕ) (ht : top ≤ 1) (hm : 1 ≤ m) : max 1 ⌈top * m⌉ ≤ (m : ℤ) := by
  refine max_le (by exact_mod_cast hm) (Int.ceil_le.mpr ?_)
  have : (0 : ℝ) ≤ m := by positivity
  push_cast
  nlinarith

/-- lagrprt(): one step x + s + f z of n particles moves their mean by
s + f mean(z) (s = u dt, f = sqrt(2 K dt)). -/
theorem mean_step {n : ℕ} (hn : 0 < n) (x z : Fin n → ℝ) (s f : ℝ) :
    (∑ i, (x i + s + f * z i)) / n = (∑ i, x i) / n + s + f * ((∑ i, z i) / n) := by
  have : (n : ℝ) ≠ 0 := by positivity
  simp only [sum_add_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, ← mul_sum]
  field_simp

/-- advdif2d() (u, v >= 0): under ax + ay + 2 (dxn + dyn) <= 1 the upwind
step c - ax (c - cw) - ay (c - cs) + dxn (ce - 2 c + cw) + dyn (cn - 2 c + cs)
stays within any bounds lo, hi of the five stencil values. -/
theorem upwind_max (c cw ce cs cn ax ay dxn dyn lo hi : ℝ) (hax : 0 ≤ ax) (hay : 0 ≤ ay)
    (hx : 0 ≤ dxn) (hy : 0 ≤ dyn) (hst : ax + ay + 2 * (dxn + dyn) ≤ 1) (h0 : lo ≤ c ∧ c ≤ hi)
    (h1 : lo ≤ cw ∧ cw ≤ hi) (h2 : lo ≤ ce ∧ ce ≤ hi) (h3 : lo ≤ cs ∧ cs ≤ hi)
    (h4 : lo ≤ cn ∧ cn ≤ hi) :
    lo ≤ c - ax * (c - cw) - ay * (c - cs) + (dxn * (ce - 2 * c + cw) + dyn * (cn - 2 * c + cs)) ∧
      c - ax * (c - cw) - ay * (c - cs) + (dxn * (ce - 2 * c + cw) + dyn * (cn - 2 * c + cs)) ≤ hi := by
  have hk : 0 ≤ 1 - ax - ay - 2 * (dxn + dyn) := by linarith
  constructor
  · nlinarith [mul_nonneg hk (sub_nonneg.2 h0.1), mul_nonneg (add_nonneg hax hx) (sub_nonneg.2 h1.1),
      mul_nonneg hx (sub_nonneg.2 h2.1), mul_nonneg (add_nonneg hay hy) (sub_nonneg.2 h3.1),
      mul_nonneg hy (sub_nonneg.2 h4.1)]
  · nlinarith [mul_nonneg hk (sub_nonneg.2 h0.2), mul_nonneg (add_nonneg hax hx) (sub_nonneg.2 h1.2),
      mul_nonneg hx (sub_nonneg.2 h2.2), mul_nonneg (add_nonneg hay hy) (sub_nonneg.2 h3.2),
      mul_nonneg hy (sub_nonneg.2 h4.2)]

/-- kdsurf(): the grid path multiplies the two one-dimensional kernels; this
is the product kernel the pointwise path evaluates. -/
theorem gauss_sep (dx dy : ℝ) :
    Real.exp (-0.5 * dx * dx) * Real.exp (-0.5 * dy * dy) = Real.exp (-0.5 * (dx * dx + dy * dy)) := by
  rw [← Real.exp_add]
  ring_nf

/-- prohs(): the contribution of a past event of age >= 0 to a cell at
distance d >= 0 lies in (0, 1]. -/
theorem prohs_mem (age d tu cell : ℝ) (ha : 0 ≤ age) (hd : 0 ≤ d) (htu : 0 < tu) (hc : 0 < cell) :
    0 < 1 / (1 + age / tu) / (1 + d / cell) ∧ 1 / (1 + age / tu) / (1 + d / cell) ≤ 1 := by
  have h1 : 1 ≤ 1 + age / tu := by have := div_nonneg ha htu.le; linarith
  have h2 : 1 ≤ 1 + d / cell := by have := div_nonneg hd hc.le; linarith
  refine ⟨by positivity, ?_⟩
  rw [div_div, div_le_one (by positivity)]
  nlinarith

/-- prohs(): the contribution does not rise with the distance. -/
theorem prohs_anti (w d d' cell : ℝ) (hw : 0 ≤ w) (hc : 0 < cell) (hd : 0 ≤ d) (h : d ≤ d') :
    w / (1 + d' / cell) ≤ w / (1 + d / cell) := by
  have h2 : 0 < 1 + d / cell := by have := div_nonneg hd hc.le; linarith
  exact div_le_div_of_nonneg_left hw h2 (by have := div_le_div_of_nonneg_right h hc.le; linarith)

/-- stacel(): the grid node a + (b - a) (q mod nx)/(nx - 1) lies in [a, b]. -/
theorem node_mem (a b : ℝ) (hab : a < b) (q nx : ℕ) (hnx : 2 ≤ nx) :
    a ≤ a + (b - a) * ((q % nx : ℕ) : ℝ) / ((nx : ℝ) - 1) ∧
      a + (b - a) * ((q % nx : ℕ) : ℝ) / ((nx : ℝ) - 1) ≤ b := by
  have hq : q % nx + 1 ≤ nx := Nat.mod_lt _ (by omega)
  have hq' : ((q % nx : ℕ) : ℝ) + 1 ≤ nx := by exact_mod_cast hq
  have hn : (1 : ℝ) < nx := by exact_mod_cast (show 1 < nx by omega)
  have hd : 0 < (nx : ℝ) - 1 := by linarith
  have h0 : (0 : ℝ) ≤ ((q % nx : ℕ) : ℝ) := by positivity
  constructor
  · have := div_nonneg (mul_nonneg (sub_nonneg.2 hab.le) h0) hd.le
    linarith
  · have : (b - a) * ((q % nx : ℕ) : ℝ) / ((nx : ℝ) - 1) ≤ b - a := by
      rw [div_le_iff₀ hd]
      nlinarith
    linarith

/-- webpt(): the Weiszfeld step p + (sum c_i (x_i - p)) / sum c_i with
c_i = w_i / d_i is the weighted mean of the points. -/
theorem weisz (n : ℕ) (c x : Fin n → ℝ) (p : ℝ) (hS : ∑ i, c i ≠ 0) :
    p + (∑ i, c i * (x i - p)) / ∑ i, c i = (∑ i, c i * x i) / ∑ i, c i := by
  have e : ∑ i, c i * (x i - p) = ∑ i, c i * x i - (∑ i, c i) * p := by
    rw [sum_mul, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by ring
  rw [e]
  field_simp
  ring

/-- webpt(): with c >= 0 and sum c > 0 the weighted mean stays below any
upper bound of the coordinates (and, by symmetry, above any lower bound). -/
theorem wmean_le (n : ℕ) (c x : Fin n → ℝ) (hc : ∀ i, 0 ≤ c i) (hS : 0 < ∑ i, c i) (M : ℝ)
    (hM : ∀ i, x i ≤ M) : (∑ i, c i * x i) / ∑ i, c i ≤ M := by
  rw [div_le_iff₀ hS, mul_sum]
  exact sum_le_sum fun i _ => by nlinarith [mul_le_mul_of_nonneg_left (hM i) (hc i)]

section Chain

variable {P : Type*} (o : P → P → P → ℝ)

/-- cvhull(): the stack, top first, turns left at every three consecutive
points (o a b c > 0 for the orientation of a, b, c). -/
def ok : List P → Prop
  | c :: b :: a :: t => 0 < o a b c ∧ ok (b :: a :: t)
  | _ => True

/-- cvhull(): pop the top while the last two points and p do not turn
left (turn <= 0), as the while loop of the code. -/
def pop (p : P) : List P → List P
  | b :: a :: t => if o a b p ≤ 0 then pop p (a :: t) else b :: a :: t
  | l => l

theorem ok_tail {c : P} : ∀ {l : List P}, ok o (c :: l) → ok o l
  | [], _ => by simp [ok]
  | [_], _ => by simp [ok]
  | _ :: _ :: _, h => h.2

/-- cvhull(): one step of the monotone chain (pop, then push p) keeps the
stack turning left at every three consecutive points. -/
theorem push_ok (p : P) : ∀ l : List P, ok o l → ok o (p :: pop o p l)
  | [], _ => by simp [pop, ok]
  | [b], _ => by simp [pop, ok]
  | b :: a :: t, h => by
    unfold pop
    split_ifs with hc
    · exact push_ok p (a :: t) (ok_tail o h)
    · simp only [ok]
      exact ⟨not_le.mp hc, h⟩

end Chain

/-- cvhull(): the area sum the code takes about a point (a, b) (the first
vertex) equals the shoelace sum, for any closed polygon. -/
theorem shoe_shift {n : ℕ} [NeZero n] (x y : Fin n → ℝ) (a b : ℝ) :
    ∑ i, ((x i - a) * (y (i + 1) - b) - (y i - b) * (x (i + 1) - a)) =
      ∑ i, (x i * y (i + 1) - y i * x (i + 1)) := by
  have hx : ∑ i : Fin n, x (i + 1) = ∑ i, x i := Fintype.sum_equiv (Equiv.addRight 1) _ _ (fun _ => rfl)
  have hy : ∑ i : Fin n, y (i + 1) = ∑ i, y i := Fintype.sum_equiv (Equiv.addRight 1) _ _ (fun _ => rfl)
  have e : ∀ i, (x i - a) * (y (i + 1) - b) - (y i - b) * (x (i + 1) - a) =
      (x i * y (i + 1) - y i * x (i + 1)) + (a * y i - a * y (i + 1)) + (b * x (i + 1) - b * x i) := by
    intro i
    ring
  simp only [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, hx, hy]
  ring

/-- cutlns(): the end point (x, (c - n1 x)/n2) the code draws lies on the
cutting line n1 x + n2 y = c. -/
theorem cut_on (n1 n2 c x : ℝ) (h : n2 ≠ 0) : n1 * x + n2 * ((c - n1 * x) / n2) = c := by
  field_simp
  ring

/-- cutlns(): with n2 = 0 the vertical line x = c / n1 is the cutting line. -/
theorem cut_vert (n1 c : ℝ) (h : n1 ≠ 0) : n1 * (c / n1) = c := by
  field_simp

/-- rnnhcl(): the risk-adjusted linking threshold f / sqrt(lambda) does not
rise with the intensity lambda. -/
theorem thr_anti (f l l' : ℝ) (hf : 0 ≤ f) (hl : 0 < l) (h : l ≤ l') :
    f / Real.sqrt l' ≤ f / Real.sqrt l :=
  div_le_div_of_nonneg_left hf (Real.sqrt_pos.mpr hl) (Real.sqrt_le_sqrt h)

/-- nnhclu(): the threshold 0.5 sqrt(A/m) + z sqrt((4 - pi) A / (4 pi)) / m
(mean nearest-neighbour distance plus z standard errors) does not rise with
the number of units m for z >= 0. -/
theorem nn_thr_anti (A z m m' : ℝ) (hA : 0 ≤ A) (hz : 0 ≤ z) (hm : 0 < m) (h : m ≤ m') :
    0.5 * Real.sqrt (A / m') + z * Real.sqrt ((4 - Real.pi) * A / (4 * Real.pi)) / m' ≤
      0.5 * Real.sqrt (A / m) + z * Real.sqrt ((4 - Real.pi) * A / (4 * Real.pi)) / m := by
  have h1 : Real.sqrt (A / m') ≤ Real.sqrt (A / m) :=
    Real.sqrt_le_sqrt (div_le_div_of_nonneg_left hA hm h)
  have h2 : z * Real.sqrt ((4 - Real.pi) * A / (4 * Real.pi)) / m' ≤
      z * Real.sqrt ((4 - Real.pi) * A / (4 * Real.pi)) / m :=
    div_le_div_of_nonneg_left (by positivity) hm h
  linarith

/-- crwalk(): the double sum sum_{i < j < k} c^(j - i) of the step
correlations. -/
def crw (c : ℝ) (k : ℕ) : ℝ := ∑ j ∈ range k, ∑ i ∈ range j, c ^ (j - i)

/-- crwalk(): for c /= 1 the double sum is c/(1 - c) (k - (1 - c^k)/(1 - c)),
the closed form in the code. -/
theorem crw_closed (c : ℝ) (hc : c ≠ 1) (k : ℕ) :
    crw c k = c / (1 - c) * (k - (1 - c ^ k) / (1 - c)) := by
  have h1 : (1 - c) ≠ 0 := sub_ne_zero.2 (Ne.symm hc)
  have h2 : (c - 1) ≠ 0 := sub_ne_zero.2 hc
  induction k with
  | zero => simp [crw]
  | succ k ih =>
    have inner : ∑ i ∈ range k, c ^ (k - i) = ∑ i ∈ range k, c * c ^ i := by
      rw [← sum_range_reflect (fun i => c * c ^ i) k]
      refine sum_congr rfl fun i hi => ?_
      have := mem_range.1 hi
      rw [← pow_succ']
      congr 1
      omega
    have e : crw c (k + 1) = crw c k + ∑ i ∈ range k, c ^ (k - i) := by
      simp only [crw]
      rw [sum_range_succ]
    rw [e, ih, inner, ← mul_sum, geom_sum_eq hc k]
    push_cast
    field_simp
    ring

/-- crwalk(): the expected squared displacement after k steps,
k E[l^2] + 2 E[l]^2 sum_{i<j<k} c^(j-i), is the formula of the code. -/
theorem crw_msd (ml ml2 c : ℝ) (hc : c ≠ 1) (k : ℕ) :
    k * ml2 + 2 * ml ^ 2 * crw c k =
      k * ml2 + 2 * ml * ml * c / (1 - c) * (k - (1 - c ^ k) / (1 - c)) := by
  rw [crw_closed c hc]
  ring

/-- crwalk(): at c = 1 the double sum is k (k - 1)/2, the code's
k ml2 + ml^2 k (k - 1). -/
theorem crw_one (k : ℕ) : 2 * crw 1 k = k * (k - 1) := by
  induction k with
  | zero => simp [crw]
  | succ k ih =>
    have e : crw 1 (k + 1) = crw 1 k + k := by
      simp only [crw]
      rw [sum_range_succ]
      simp
    rw [e, mul_add, ih]
    push_cast
    ring

/-- lwss(): a point x_j between two fitted points x_l < x_i gets
al y_i + (1 - al) y_l with al = (x_j - x_l)/(x_i - x_l) in [0, 1], a value
between the two fits. -/
theorem lw_interp (xl xi xj yl yi : ℝ) (h1 : xl ≤ xj) (h2 : xj ≤ xi) (h : xl < xi) :
    0 ≤ (xj - xl) / (xi - xl) ∧ (xj - xl) / (xi - xl) ≤ 1 ∧
      min yl yi ≤ (xj - xl) / (xi - xl) * yi + (1 - (xj - xl) / (xi - xl)) * yl ∧
      (xj - xl) / (xi - xl) * yi + (1 - (xj - xl) / (xi - xl)) * yl ≤ max yl yi := by
  set al := (xj - xl) / (xi - xl)
  have hd : 0 < xi - xl := by linarith
  have ha0 : 0 ≤ al := div_nonneg (by linarith) hd.le
  have ha1 : al ≤ 1 := by
    rw [div_le_one hd]
    linarith
  have hb : 0 ≤ 1 - al := by linarith
  refine ⟨ha0, ha1, ?_, ?_⟩
  · nlinarith [mul_le_mul_of_nonneg_left (min_le_right yl yi) ha0,
      mul_le_mul_of_nonneg_left (min_le_left yl yi) hb]
  · nlinarith [mul_le_mul_of_nonneg_left (le_max_right yl yi) ha0,
      mul_le_mul_of_nonneg_left (le_max_left yl yi) hb]

/-- locgi(): adding a constant a to every value leaves the numerator
sum w x - (sum w) xbar of the G statistic unchanged. -/
theorem g_shift {m : ℕ} (w x : Fin m → ℝ) (xb a : ℝ) :
    ∑ q, w q * (x q + a) - (∑ q, w q) * (xb + a) = ∑ q, w q * x q - (∑ q, w q) * xb := by
  simp only [mul_add, sum_add_distrib, ← sum_mul]
  ring

/-- locgi(): for a row of m <= n weights the radicand n sum w^2 - (sum w)^2
of the G* variance is not negative. -/
theorem g_rad {m : ℕ} (w : Fin m → ℝ) (n : ℝ) (hn : (m : ℝ) ≤ n) :
    0 ≤ n * ∑ q, w q ^ 2 - (∑ q, w q) ^ 2 := by
  have hcs := sq_sum_le_card_mul_sum_sq (s := univ) (f := w)
  simp only [card_univ, Fintype.card_fin] at hcs
  have h0 : 0 ≤ ∑ q, w q ^ 2 := sum_nonneg fun q _ => sq_nonneg (w q)
  nlinarith

/-- lmspd(): Moran's I of the residuals, q (sum_p e_a w_p e_b) / sum e^2,
does not change when the residuals are multiplied by c /= 0. -/
theorem moran_scale {n k : ℕ} (e : Fin n → ℝ) (w : Fin k → ℝ) (a b : Fin k → Fin n) (q c : ℝ)
    (hc : c ≠ 0) :
    q * ((∑ p, c * e (a p) * w p * (c * e (b p))) / ∑ i, c * e i * (c * e i)) =
      q * ((∑ p, e (a p) * w p * e (b p)) / ∑ i, e i * e i) := by
  have e1 : ∀ p, c * e (a p) * w p * (c * e (b p)) = c ^ 2 * (e (a p) * w p * e (b p)) := by
    intro p
    ring
  have e2 : ∀ i, c * e i * (c * e i) = c ^ 2 * (e i * e i) := by
    intro i
    ring
  simp only [e1, e2, ← mul_sum]
  rw [mul_div_mul_left _ _ (pow_ne_zero 2 hc)]

/-- evfilt(): column k of the Helmert basis of the code: 1/sqrt((k+1)(k+2))
in rows 0..k, -(k+1)/sqrt((k+1)(k+2)) in row k+1, 0 below. -/
def helm (k i : ℕ) : ℝ :=
  if i ≤ k then 1 / Real.sqrt (((k : ℝ) + 1) * ((k : ℝ) + 2))
  else if i = k + 1 then -((k : ℝ) + 1) / Real.sqrt (((k : ℝ) + 1) * ((k : ℝ) + 2)) else 0

theorem helm_head (k : ℕ) :
    ∑ i ∈ range (k + 1), helm k i = ((k : ℝ) + 1) * (1 / Real.sqrt (((k : ℝ) + 1) * ((k : ℝ) + 2))) := by
  rw [sum_congr rfl fun i hi => by rw [helm, if_pos (Nat.lt_succ_iff.1 (mem_range.1 hi))]]
  simp

/-- evfilt(): each Helmert column sums to 0 (it is orthogonal to the
constant), so the eigenvectors built from it are centred. -/
theorem helm_sum (k : ℕ) : ∑ i ∈ range (k + 2), helm k i = 0 := by
  rw [sum_range_succ, helm_head]
  simp only [helm, show ¬ (k + 1 ≤ k) by omega, if_false, if_true]
  ring

theorem helm_head_sq (k : ℕ) :
    ∑ i ∈ range (k + 1), helm k i ^ 2 =
      ((k : ℝ) + 1) * (1 / Real.sqrt (((k : ℝ) + 1) * ((k : ℝ) + 2))) ^ 2 := by
  rw [sum_congr rfl fun i hi => by rw [helm, if_pos (Nat.lt_succ_iff.1 (mem_range.1 hi))]]
  simp

/-- evfilt(): each Helmert column has length 1. -/
theorem helm_norm (k : ℕ) : ∑ i ∈ range (k + 2), helm k i ^ 2 = 1 := by
  rw [sum_range_succ, helm_head_sq]
  simp only [helm, show ¬ (k + 1 ≤ k) by omega, if_false, if_true]
  have hp : (0 : ℝ) < ((k : ℝ) + 1) * ((k : ℝ) + 2) := by positivity
  rw [div_pow, div_pow, Real.sq_sqrt hp.le, neg_sq]
  field_simp
  ring

end Crimlab.Nr1
