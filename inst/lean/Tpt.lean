/-
  crimlab: inst/lean/Tpt.lean

  The two-point inequality and the quadratic majoriser of the squared
  Minkowski distance for p ≥ 2 behind smacf(p > 2) (Groenen, Heiser and
  Meulman 1999, p. 234: the Hessian of d² has largest eigenvalue at most
  2(q − 1)); here without the Hessian, through the two-point inequality.

    * tp_aux: (1 + t)^q (1 − q t) ≤ (1 − t)^q (1 + q t), q ≥ 1, t in [0, 1].
    * tp_unit, tp_ord, tp_two: the two-point inequality
      (|a + b|^p + |a − b|^p)/2 ≤ (a² + (p − 1) b²)^(p/2), all real p ≥ 2.
    * lp_le_l2: ‖v‖_p² ≤ ‖v‖₂² (p ≥ 2); mink_w: Minkowski in ℓ_{p/2}.
    * smooth: ‖x + h‖_p² + ‖x − h‖_p² ≤ 2‖x‖_p² + 2(p − 1)‖h‖₂².
    * dyad, mid_tangent: a second-difference bound and a derivative at 0 give
      the tangent bound G(1) − G(0) ≤ G'(0).
    * desc: the code's majoriser ‖z + h‖_p² ≤ ‖z‖_p² + ∇‖z‖_p²·h + (p − 1)‖h‖₂²
      for z ≠ 0, globally; pair_maj: with −d ≤ −L (Hld.mink_dual) it bounds
      w(δ − d)², and Ref2.maj_step gives the monotone stress.

  Sources for the two-point inequality (tp_two): A. Bonami, Étude des
  coefficients de Fourier des fonctions de L^p(G), Annales de l'Institut
  Fourier 20(2) (1970), 335-402, doi:10.5802/aif.357, Théorème 3,
  inequality (1), p. 376 (with p = 2 and r² = 1/(q − 1) there);
  L. Gross, Logarithmic Sobolev inequalities, American Journal of
  Mathematics 97(4) (1975), 1061-1083, doi:10.2307/2373688, Theorem 3,
  (2.12), p. 1068 (the "if" part with q = 2); K. Ball, E. A. Carlen and
  E. H. Lieb, Sharp uniform convexity and smoothness inequalities for
  trace norms, Inventiones Mathematicae 115(1) (1994), 463-482,
  doi:10.1007/BF01231769, Theorem 1, (1.7), p. 465, reversed for p ≥ 2,
  which for functions in L_p implies `smooth`, and p. 466 (Gross's
  two-point inequality).
-/
import Mathlib

set_option linter.style.longLine false

open Finset

namespace Crimlab.Tpt

/-- (1 + t)^q (1 − q t) ≤ (1 − t)^q (1 + q t) for q ≥ 1 and t in [0, 1]: the
difference vanishes at 0 and has derivative q(q + 1) t ((1 + t)^(q−1) −
(1 − t)^(q−1)) ≥ 0. -/
theorem tp_aux (q t : ℝ) (hq : 1 ≤ q) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    (1 + t) ^ q * (1 - q * t) ≤ (1 - t) ^ q * (1 + q * t) := by
  set M : ℝ → ℝ := fun t => (1 - t) ^ q * (1 + q * t) - (1 + t) ^ q * (1 - q * t)
  have hc : Continuous fun x : ℝ => x ^ q := Real.continuous_rpow_const (by linarith)
  have mono : MonotoneOn M (Set.Icc 0 1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 1) ?_ ?_ ?_
    · exact (((hc.comp (by fun_prop)).mul (by fun_prop)).sub
        ((hc.comp (by fun_prop)).mul (by fun_prop))).continuousOn
    · intro x hx; rw [interior_Icc] at hx
      have h1 : (1 - x) ≠ 0 := by linarith [hx.2]
      have h2 : (1 + x) ≠ 0 := by linarith [hx.1]
      exact ((((hasDerivAt_id x).const_sub 1).rpow_const (Or.inl h1)).mul
        (((hasDerivAt_id x).const_mul q).const_add 1)).sub
        ((((hasDerivAt_id x).const_add 1).rpow_const (Or.inl h2)).mul
        (((hasDerivAt_id x).const_mul q).const_sub 1)) |>.differentiableAt.differentiableWithinAt
    · intro x hx; rw [interior_Icc] at hx
      have h1 : (1 - x) ≠ 0 := by linarith [hx.2]
      have h2 : (1 + x) ≠ 0 := by linarith [hx.1]
      have hd : HasDerivAt M _ x := ((((hasDerivAt_id x).const_sub 1).rpow_const (Or.inl h1)).mul
        (((hasDerivAt_id x).const_mul q).const_add 1)).sub
        ((((hasDerivAt_id x).const_add 1).rpow_const (Or.inl h2)).mul
        (((hasDerivAt_id x).const_mul q).const_sub 1))
      rw [hd.deriv]
      have e1 : (1 - x) ^ q = (1 - x) ^ (q - 1) * (1 - x) := by
        rw [Real.rpow_sub_one h1]; field_simp
      have e2 : (1 + x) ^ q = (1 + x) ^ (q - 1) * (1 + x) := by
        rw [Real.rpow_sub_one h2]; field_simp
      have le : (1 - x) ^ (q - 1) ≤ (1 + x) ^ (q - 1) :=
        Real.rpow_le_rpow (by linarith [hx.2]) (by linarith [hx.1]) (by linarith)
      simp only [id, e1, e2]
      nlinarith [mul_nonneg (mul_nonneg (by linarith : (0:ℝ) ≤ q) hx.1.le) (sub_nonneg.2 le)]
  have := mono ⟨le_rfl, zero_le_one⟩ ⟨ht0, ht1⟩ ht0
  simp only [M, sub_zero, add_zero, mul_zero, Real.one_rpow, one_mul, sub_self] at this
  linarith

/-- The two-point inequality on [0, 1]: ((1 + t)^p + (1 − t)^p)/2 ≤
(1 + (p − 1) t²)^(p/2) for p ≥ 2; the ratio of the two sides falls from 1
(its derivative has the sign of tp_aux with q = p − 1, reversed). -/
theorem tp_unit (p t : ℝ) (hp : 2 ≤ p) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    ((1 + t) ^ p + (1 - t) ^ p) / 2 ≤ (1 + (p - 1) * t ^ 2) ^ (p / 2) := by
  set G : ℝ → ℝ := fun t => ((1 + t) ^ p + (1 - t) ^ p) * (1 + (p - 1) * t ^ 2) ^ (-(p / 2))
  have hc : ∀ e : ℝ, 0 ≤ e → Continuous fun x : ℝ => x ^ e := fun e he => Real.continuous_rpow_const he
  have hw : ∀ x : ℝ, 0 < 1 + (p - 1) * x ^ 2 := fun x => by nlinarith [sq_nonneg x]
  have anti : AntitoneOn G (Set.Icc 0 1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc 0 1) ?_ ?_ ?_
    · refine ((((hc p (by linarith)).comp (by fun_prop)).add ((hc p (by linarith)).comp
        (by fun_prop))).continuousOn).mul ?_
      exact ContinuousOn.rpow_const (by fun_prop) fun x _ => Or.inl (hw x).ne'
    · intro x hx; rw [interior_Icc] at hx
      have h1 : (1 - x) ≠ 0 := by linarith [hx.2]
      have h2 : (1 + x) ≠ 0 := by linarith [hx.1]
      have hd : HasDerivAt G _ x :=
        ((((hasDerivAt_id x).const_add 1).rpow_const (Or.inl h2)).add
          (((hasDerivAt_id x).const_sub 1).rpow_const (Or.inl h1))).mul
          (((((hasDerivAt_id x).pow 2).const_mul (p - 1)).const_add 1).rpow_const (Or.inl (hw x).ne'))
      exact hd.differentiableAt.differentiableWithinAt
    · intro x hx; rw [interior_Icc] at hx
      have h1 : (1 - x) ≠ 0 := by linarith [hx.2]
      have h2 : (1 + x) ≠ 0 := by linarith [hx.1]
      have hd : HasDerivAt G _ x :=
        ((((hasDerivAt_id x).const_add 1).rpow_const (Or.inl h2)).add
          (((hasDerivAt_id x).const_sub 1).rpow_const (Or.inl h1))).mul
          (((((hasDerivAt_id x).pow 2).const_mul (p - 1)).const_add 1).rpow_const (Or.inl (hw x).ne'))
      rw [hd.deriv]
      have aux := tp_aux (p - 1) x (by linarith) hx.1.le hx.2.le
      have e1 : (1 - x) ^ p = (1 - x) ^ (p - 1) * (1 - x) := by
        rw [Real.rpow_sub_one h1]; field_simp
      have e2 : (1 + x) ^ p = (1 + x) ^ (p - 1) * (1 + x) := by
        rw [Real.rpow_sub_one h2]; field_simp
      have e3 : (1 + (p - 1) * x ^ 2) ^ (-(p / 2) - 1) =
          (1 + (p - 1) * x ^ 2) ^ (-(p / 2)) / (1 + (p - 1) * x ^ 2) := Real.rpow_sub_one (hw x).ne' _
      have wp : 0 < (1 + (p - 1) * x ^ 2) ^ (-(p / 2)) := Real.rpow_pos_of_pos (hw x) _
      simp only [Pi.add_apply, Pi.pow_apply, id, e3, e1, e2]
      have hb : (1 + x) ^ (p - 1) * (1 - (p - 1) * x) - (1 - x) ^ (p - 1) * (1 + (p - 1) * x) ≤ 0 := by
        linarith
      have key : (1 + (p - 1) * x ^ 2) ^ (-(p / 2)) / (1 + (p - 1) * x ^ 2) *
          (p * ((1 + x) ^ (p - 1) * (1 - (p - 1) * x) - (1 - x) ^ (p - 1) * (1 + (p - 1) * x))) ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos (div_nonneg wp.le (hw x).le)
          (mul_nonpos_of_nonneg_of_nonpos (by linarith) hb)
      convert key using 1
      have hW0 := (hw x).ne'
      generalize (1 + (p - 1) * x ^ 2) ^ (-(p / 2)) = V
      generalize (1 + x) ^ (p - 1) = A
      generalize (1 - x) ^ (p - 1) = B
      generalize hWd : 1 + (p - 1) * x ^ 2 = W at hW0 ⊢
      field_simp
      rw [← hWd]; ring
  have h := anti ⟨le_rfl, zero_le_one⟩ ⟨ht0, ht1⟩ ht0
  have wpos := Real.rpow_pos_of_pos (hw t) (p / 2)
  simp only [G, add_zero, sub_zero, Real.one_rpow, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, mul_zero] at h
  rw [Real.rpow_neg (hw t).le, ← div_eq_mul_inv, div_le_iff₀ wpos] at h
  linarith

/-- The two-point inequality for 0 ≤ β ≤ α, by scaling tp_unit with t = β/α. -/
theorem tp_ord (p α β : ℝ) (hp : 2 ≤ p) (hb : 0 ≤ β) (hab : β ≤ α) :
    ((α + β) ^ p + (α - β) ^ p) / 2 ≤ (α ^ 2 + (p - 1) * β ^ 2) ^ (p / 2) := by
  rcases eq_or_lt_of_le (hb.trans hab) with h0 | ha
  · have : β = 0 := le_antisymm (h0 ▸ hab) hb
    subst this; rw [← h0]
    simp [Real.zero_rpow (by linarith : p ≠ 0), Real.zero_rpow (by linarith : p / 2 ≠ 0)]
  set t := β / α
  have ht0 : 0 ≤ t := div_nonneg hb ha.le
  have ht1 : t ≤ 1 := (div_le_one ha).2 hab
  have e1 : α + β = α * (1 + t) := by simp only [t]; field_simp
  have e2 : α - β = α * (1 - t) := by simp only [t]; field_simp
  have e3 : α ^ 2 + (p - 1) * β ^ 2 = α ^ 2 * (1 + (p - 1) * t ^ 2) := by simp only [t]; field_simp
  have e4 : (α ^ 2) ^ (p / 2) = α ^ p := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul ha.le]; congr 1; push_cast; ring
  rw [e1, e2, e3, Real.mul_rpow ha.le (by linarith), Real.mul_rpow ha.le (by linarith),
    Real.mul_rpow (by positivity) (by nlinarith), e4]
  have := tp_unit p t hp ht0 ht1
  have hap := Real.rpow_pos_of_pos ha p
  nlinarith

/-- |x|^p = (x²)^(p/2). -/
theorem abs_rpow_sq (p x : ℝ) : |x| ^ p = (x ^ 2) ^ (p / 2) := by
  rw [← sq_abs, ← Real.rpow_natCast, ← Real.rpow_mul (abs_nonneg x)]; congr 1; push_cast; ring

/-- The two-point inequality (Bonami 1970, Théorème 3, (1), p. 376; Gross
1975, Theorem 3, (2.12), p. 1068): for real p ≥ 2 and all a, b,
(|a + b|^p + |a − b|^p)/2 ≤ (a² + (p − 1) b²)^(p/2). -/
theorem tp_two (p a b : ℝ) (hp : 2 ≤ p) :
    (|a + b| ^ p + |a - b| ^ p) / 2 ≤ (a ^ 2 + (p - 1) * b ^ 2) ^ (p / 2) := by
  have key : ∀ a b : ℝ, |b| ≤ |a| →
      (|a + b| ^ p + |a - b| ^ p) / 2 ≤ (|a| ^ 2 + (p - 1) * |b| ^ 2) ^ (p / 2) := by
    intro a b hab
    have t := tp_ord p |a| |b| hp (abs_nonneg b) hab
    have f1 : (|a| + |b|) ^ p = ((|a| + |b|) ^ 2) ^ (p / 2) := by
      rw [← abs_rpow_sq, abs_of_nonneg (show 0 ≤ |a| + |b| by positivity)]
    have f2 : (|a| - |b|) ^ p = ((|a| - |b|) ^ 2) ^ (p / 2) := by
      rw [← abs_rpow_sq, abs_of_nonneg (show 0 ≤ |a| - |b| by linarith)]
    rw [f1, f2] at t
    rw [abs_rpow_sq p (a + b), abs_rpow_sq p (a - b)]
    · rcases abs_mul a b ▸ abs_choice (a * b) with h | h
      all_goals first
        | (have h1 : (a + b) ^ 2 = (|a| + |b|) ^ 2 := by nlinarith [sq_abs a, sq_abs b]
           have h2 : (a - b) ^ 2 = (|a| - |b|) ^ 2 := by nlinarith [sq_abs a, sq_abs b]
           rw [h1, h2]; exact t)
        | (have h1 : (a + b) ^ 2 = (|a| - |b|) ^ 2 := by nlinarith [sq_abs a, sq_abs b]
           have h2 : (a - b) ^ 2 = (|a| + |b|) ^ 2 := by nlinarith [sq_abs a, sq_abs b]
           rw [h1, h2, add_comm]; exact t)
  rcases le_total |b| |a| with h | h
  · have := key a b h; rwa [sq_abs, sq_abs] at this
  · have := key b a h
    rw [add_comm b a, abs_sub_comm b a, sq_abs, sq_abs] at this
    have hs : a ^ 2 ≤ b ^ 2 := sq_le_sq.2 h
    refine this.trans (Real.rpow_le_rpow (by nlinarith [sq_nonneg a, sq_nonneg b]) ?_ (by linarith))
    nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ p - 2) (sub_nonneg.2 hs)]

/-- ‖v‖_p² ≤ ‖v‖₂² for p ≥ 2: each |v_s|^p ≤ v_s² T^(p/2 − 1) with T = ∑ v². -/
theorem lp_le_l2 {m : ℕ} (p : ℝ) (hp : 2 ≤ p) (v : Fin m → ℝ) :
    (∑ s, |v s| ^ p) ^ (2 / p) ≤ ∑ s, v s ^ 2 := by
  set T := ∑ s, v s ^ 2
  have hT : 0 ≤ T := sum_nonneg fun s _ => sq_nonneg _
  have each : ∀ s, |v s| ^ p ≤ v s ^ 2 * T ^ (p / 2 - 1) := by
    intro s
    have hs : v s ^ 2 ≤ T := single_le_sum (f := fun s => v s ^ 2) (fun s _ => sq_nonneg _) (mem_univ s)
    have e : (v s ^ 2) ^ (p / 2) = v s ^ 2 * (v s ^ 2) ^ (p / 2 - 1) := by
      rw [← Real.rpow_one_add' (sq_nonneg _) (ne_of_gt (by linarith))]; congr 1; ring
    rw [abs_rpow_sq, e]
    exact mul_le_mul_of_nonneg_left (Real.rpow_le_rpow (sq_nonneg _) hs (by linarith)) (sq_nonneg _)
  have hsum : ∑ s, |v s| ^ p ≤ T ^ (p / 2) := by
    calc ∑ s, |v s| ^ p ≤ ∑ s, v s ^ 2 * T ^ (p / 2 - 1) := sum_le_sum fun s _ => each s
      _ = T * T ^ (p / 2 - 1) := by rw [← sum_mul]
      _ = T ^ (p / 2) := by
        rw [← Real.rpow_one_add' hT (by linarith)]; congr 1; ring
  calc (∑ s, |v s| ^ p) ^ (2 / p) ≤ (T ^ (p / 2)) ^ (2 / p) :=
        Real.rpow_le_rpow (sum_nonneg fun s _ => by positivity) hsum (by positivity)
    _ = T := by rw [← Real.rpow_mul hT]; field_simp; exact Real.rpow_one T

/-- Minkowski in ℓ_{p/2} for the two-point bounds: with w = x² + (p − 1) h²,
(∑ w^(p/2))^(2/p) ≤ ‖x‖_p² + (p − 1) ‖h‖_p². -/
theorem mink_w {m : ℕ} (p : ℝ) (hp : 2 ≤ p) (x h : Fin m → ℝ) :
    (∑ s, (x s ^ 2 + (p - 1) * h s ^ 2) ^ (p / 2)) ^ (2 / p) ≤
      (∑ s, |x s| ^ p) ^ (2 / p) + (p - 1) * (∑ s, |h s| ^ p) ^ (2 / p) := by
  have L := Real.Lp_add_le univ (fun s => x s ^ 2) (fun s => (p - 1) * h s ^ 2) (p := p / 2) (by linarith)
  have q1 : 1 / (p / 2) = 2 / p := by field_simp
  have s1 : ∀ s, |x s ^ 2 + (p - 1) * h s ^ 2| = x s ^ 2 + (p - 1) * h s ^ 2 := fun s =>
    abs_of_nonneg (by nlinarith [sq_nonneg (x s), sq_nonneg (h s)])
  have s2 : ∀ s, |x s ^ 2| ^ (p / 2) = |x s| ^ p := fun s => by
    rw [abs_of_nonneg (sq_nonneg _), abs_rpow_sq]
  have s3 : ∀ s, |(p - 1) * h s ^ 2| ^ (p / 2) = (p - 1) ^ (p / 2) * |h s| ^ p := fun s => by
    rw [abs_of_nonneg (by nlinarith [sq_nonneg (h s)]), Real.mul_rpow (by linarith) (sq_nonneg _),
      abs_rpow_sq]
  simp only [s1, s2, s3, q1, ← mul_sum] at L
  rw [Real.mul_rpow (Real.rpow_nonneg (by linarith) _) (sum_nonneg fun s _ => by positivity),
    ← Real.rpow_mul (by linarith), show p / 2 * (2 / p) = 1 by field_simp, Real.rpow_one] at L
  exact L

/-- Two-sided bound (2-uniform smoothness with the ℓ₂ norm on h): for p ≥ 2,
‖x + h‖_p² + ‖x − h‖_p² ≤ 2‖x‖_p² + 2(p − 1)‖h‖₂²; a consequence of Ball,
Carlen and Lieb (1994), Theorem 1, (1.7), p. 465, reversed for p ≥ 2. -/
theorem smooth {m : ℕ} (p : ℝ) (hp : 2 ≤ p) (x h : Fin m → ℝ) :
    (∑ s, |x s + h s| ^ p) ^ (2 / p) + (∑ s, |x s - h s| ^ p) ^ (2 / p) ≤
      2 * (∑ s, |x s| ^ p) ^ (2 / p) + 2 * (p - 1) * ∑ s, h s ^ 2 := by
  have hp0 : 0 < p := by linarith
  set A := ∑ s, |x s + h s| ^ p
  set B := ∑ s, |x s - h s| ^ p
  have hA : 0 ≤ A := sum_nonneg fun s _ => by positivity
  have hB : 0 ≤ B := sum_nonneg fun s _ => by positivity
  have c1 := (Real.concaveOn_rpow (p := 2 / p) (by positivity)
    ((div_le_one hp0).2 hp)).2 (Set.mem_Ici.2 hA) (Set.mem_Ici.2 hB)
    (by norm_num : (0:ℝ) ≤ 1 / 2) (by norm_num : (0:ℝ) ≤ 1 / 2) (by norm_num)
  simp only [smul_eq_mul] at c1
  have c2 : 1 / 2 * A + 1 / 2 * B ≤ ∑ s, (x s ^ 2 + (p - 1) * h s ^ 2) ^ (p / 2) := by
    have : 1 / 2 * A + 1 / 2 * B = ∑ s, (|x s + h s| ^ p + |x s - h s| ^ p) / 2 := by
      simp only [A, B, add_div, sum_add_distrib, mul_sum]; congr 1 <;>
        exact sum_congr rfl fun s _ => by ring
    rw [this]; exact sum_le_sum fun s _ => tp_two p (x s) (h s) hp
  have c4 := Real.rpow_le_rpow (by positivity) c2 (by positivity : (0:ℝ) ≤ 2 / p)
  have c3 := mink_w p hp x h
  have c5 := lp_le_l2 p hp h
  nlinarith

/-- Dyadic step: a function with G(c + δ) + G(c − δ) ≤ 2 G(c) everywhere has
G(1) − G(0) ≤ 2ⁿ (G(2⁻ⁿ) − G(0)) for every n. -/
theorem dyad (G : ℝ → ℝ) (hG : ∀ c d, G (c + d) + G (c - d) ≤ 2 * G c) (n : ℕ) :
    G 1 - G 0 ≤ 2 ^ n * (G ((1 / 2) ^ n) - G 0) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h := hG ((1 / 2) ^ (n + 1)) ((1 / 2) ^ (n + 1))
    have e : ((1:ℝ) / 2) ^ (n + 1) + (1 / 2) ^ (n + 1) = (1 / 2) ^ n := by rw [pow_succ]; ring
    rw [e, sub_self] at h
    rw [pow_succ]; nlinarith [pow_pos (by norm_num : (0:ℝ) < 2) n]

/-- A function with G(c + δ) + G(c − δ) ≤ 2 G(c) and derivative G' at 0 has
G(1) − G(0) ≤ G'. -/
theorem mid_tangent (G : ℝ → ℝ) (G' : ℝ) (hG : ∀ c d, G (c + d) + G (c - d) ≤ 2 * G c)
    (hd : HasDerivAt G G' 0) : G 1 - G 0 ≤ G' := by
  have tl := (hasDerivAt_iff_tendsto_slope_zero.1 hd)
  have hs : Filter.Tendsto (fun n : ℕ => ((1:ℝ) / 2) ^ n) Filter.atTop (nhdsWithin 0 {0}ᶜ) :=
    tendsto_nhdsWithin_iff.2 ⟨tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num),
      Filter.Eventually.of_forall fun n => pow_ne_zero n (by norm_num)⟩
  refine ge_of_tendsto' (tl.comp hs) fun n => ?_
  simp only [Function.comp, zero_add, smul_eq_mul, inv_pow, one_div, inv_inv]
  have := dyad G hG n
  simpa [one_div, inv_pow] using this

/-- The quadratic majoriser of smacf(p > 2) (pcoef(): al = p − 1,
be = (p − 1 − r^(p−2)) v): for p ≥ 2, z ≠ 0 and every h,
‖z + h‖_p² ≤ ‖z‖_p² + 2 ‖z‖_p^(2−p) ∑ |z_s|^(p−2) z_s h_s + (p − 1) ∑ h_s²,
the descent bound with constant 2(p − 1) of Groenen, Heiser and Meulman
(1999, p. 234), for all real p ≥ 2 and on the whole space. -/
theorem desc {m : ℕ} (p : ℝ) (hp : 2 ≤ p) (z h : Fin m → ℝ) (hz : 0 < ∑ s, |z s| ^ p) :
    (∑ s, |z s + h s| ^ p) ^ (2 / p) ≤ (∑ s, |z s| ^ p) ^ (2 / p) +
      2 * (∑ s, |z s| ^ p) ^ (2 / p - 1) * ∑ s, |z s| ^ (p - 2) * z s * h s +
      (p - 1) * ∑ s, h s ^ 2 := by
  set D := ∑ s, h s ^ 2
  set f : ℝ → ℝ := fun t => (∑ s, ((z s + t * h s) ^ 2) ^ (p / 2)) ^ (2 / p) with hfd
  have hf : ∀ t, f t = (∑ s, |z s + t * h s| ^ p) ^ (2 / p) := fun t => by
    simp only [f, abs_rpow_sq]
  set G : ℝ → ℝ := fun t => f t - (p - 1) * D * t ^ 2
  have hmid : ∀ c d, G (c + d) + G (c - d) ≤ 2 * G c := by
    intro c d
    have := smooth p hp (fun s => z s + c * h s) (fun s => d * h s)
    have e1 : ∀ s, z s + c * h s + d * h s = z s + (c + d) * h s := fun s => by ring
    have e2 : ∀ s, z s + c * h s - d * h s = z s + (c - d) * h s := fun s => by ring
    simp only [e1, e2, mul_pow, ← mul_sum] at this
    simp only [G, hf]
    nlinarith
  have hS : (∑ s, ((z s + 0 * h s) ^ 2) ^ (p / 2)) ≠ 0 := by
    simp only [zero_mul, add_zero, ← abs_rpow_sq]; exact hz.ne'
  have hsum : HasDerivAt (fun t => ∑ s, ((z s + t * h s) ^ 2) ^ (p / 2))
      (∑ s, (2 * (z s + 0 * h s) * h s) * (p / 2) * ((z s + 0 * h s) ^ 2) ^ (p / 2 - 1)) 0 := by
    have := HasDerivAt.sum (u := univ) fun s _ =>
      ((((hasDerivAt_id (0:ℝ)).mul_const (h s)).const_add (z s)).pow 2).rpow_const
        (Or.inr (by linarith : 1 ≤ p / 2))
    convert this using 1
    · ext t; simp [Finset.sum_apply]
    · refine sum_congr rfl fun s _ => ?_; simp
  have hd : HasDerivAt f _ 0 := hsum.rpow_const (Or.inl hS)
  have hG : HasDerivAt G _ 0 := hd.sub (((hasDerivAt_id (0:ℝ)).pow 2).const_mul ((p - 1) * D))
  have key := mid_tangent G _ hmid hG
  simp only [G, hf, zero_mul, add_zero, one_mul, id, zero_pow two_ne_zero, mul_zero, sub_zero,
    one_pow, mul_one] at key
  have e1 : ∀ x, (z x ^ 2) ^ (p / 2 - 1) = |z x| ^ (p - 2) := fun x => by
    rw [abs_rpow_sq]; congr 1; ring
  have e2 : (∑ x, 2 * z x * h x * (p / 2) * |z x| ^ (p - 2)) * (2 / p) =
      2 * ∑ x, |z x| ^ (p - 2) * z x * h x := by
    rw [sum_mul, mul_sum]; refine sum_congr rfl fun x _ => ?_
    have : p ≠ 0 := by linarith
    field_simp
  simp only [e1, ← abs_rpow_sq, e2, zero_pow one_ne_zero, mul_zero, sub_zero,
    Nat.add_one_sub_one] at key
  linarith

/-- One pair of smacf(p > 2): d ≥ L (the supporting hyperplane, Hld.mink_dual)
and d² ≤ Q (desc) give w(δ − d)² ≤ w(δ² − 2δL + Q) for w, δ ≥ 0. -/
theorem pair_maj (w δ d L Q : ℝ) (hw : 0 ≤ w) (hδ : 0 ≤ δ) (hL : L ≤ d) (hQ : d ^ 2 ≤ Q) :
    w * (δ - d) ^ 2 ≤ w * (δ ^ 2 - 2 * δ * L + Q) :=
  mul_le_mul_of_nonneg_left (by nlinarith [mul_le_mul_of_nonneg_left hL hδ]) hw

end Crimlab.Tpt
