/-
  crimlab: inst/lean/Dft2.lean

  phcorr() as coded (src/shp.cpp, clab_phcorr with mthd = 1): the 2-D
  transform X(k) = ∑_j x(j) e(j, k) over ZMod h × ZMod w, the phase-only
  cross-power spectrum R(k) = A(k) conj(B(k)) / |A(k) conj(B(k))|, and the
  inverse (1/N) ∑_k R(k) conj(e(j, k)) (the code's unnormalised inverse FFT
  divided by N = h w).

    * shift: b(j) = a(j + d) gives B(k) = e(−d, k) A(k) (the shift theorem,
      by re-indexing the sum), for any kernel additive in its first argument.
    * phase: the phase-only spectrum is then e(d, k) wherever A(k) ≠ 0.
    * delta: with orthogonal kernels the surface is 1 at j = d, 0 elsewhere.
    * ker2: the code's kernel ω₁^(j₁k₁) ω₂^(j₂k₂) (ω primitive roots) has
      all three properties; poc2 is the statement for it.

  The code zeroes R(k) where |A conj B| < 1e-12 max |A conj B|; the theorems
  take every A(k) ≠ 0 and assume the threshold keeps every frequency.

  Source: C. D. Kuglin and D. C. Hines, The phase correlation image
  alignment method, Proceedings of the IEEE 1975 International Conference
  on Cybernetics and Society, New York, 163-165: p. 163, the shift theorem
  (2) (shift), the phase difference (phase) and the delta function of the
  inverse transform (1) (delta).
-/
import Mathlib
import Dft

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset ComplexConjugate

namespace Crimlab.Dft2

variable {G : Type*} [AddCommGroup G] [Fintype G]

/-- The transform with kernel e: X(k) = ∑_j x(j) e(j, k). -/
def tr (e : G → G → ℂ) (x : G → ℂ) (k : G) : ℂ := ∑ j, x j * e j k

/-- A complex number of norm 1 has conj z = z⁻¹. -/
lemma conj_unit {z : ℂ} (h : ‖z‖ = 1) : conj z = z⁻¹ := by
  have hn : Complex.normSq z = 1 := by rw [Complex.normSq_eq_norm_sq, h, one_pow]
  rw [Complex.inv_def, hn]; simp

/-- ω^(m mod n) = ω^m when ω^n = 1. -/
lemma pw_mod {ω : ℂ} {n : ℕ} (h : ω ^ n = 1) (m : ℕ) : ω ^ (m % n) = ω ^ m := by
  conv_rhs => rw [← Nat.mod_add_div m n, pow_add, pow_mul, h, one_pow, mul_one]

/-- A sum over ZMod n of f(k.val) is the sum over range n. -/
lemma sum_zmod {n : ℕ} [NeZero n] (f : ℕ → ℂ) : ∑ k : ZMod n, f k.val = ∑ m ∈ range n, f m := by
  refine Finset.sum_nbij' (fun k => k.val) (fun m => (m : ZMod n)) ?_ ?_ ?_ ?_ ?_
  · intro k _; exact mem_range.2 (ZMod.val_lt k)
  · intro m _; exact mem_univ _
  · intro k _; exact ZMod.natCast_zmod_val k
  · intro m hm; rw [ZMod.val_natCast]; exact Nat.mod_eq_of_lt (mem_range.1 hm)
  · intro k _; rfl

/-- The 1-D kernel of the code: e(j, k) = ω^(jk mod n). -/
def k1 (ω : ℂ) {n : ℕ} (j k : ZMod n) : ℂ := ω ^ (j * k).val

lemma k1_add {ω : ℂ} {n : ℕ} [NeZero n] (hω : IsPrimitiveRoot ω n) (i d k : ZMod n) :
    k1 ω (i + d) k = k1 ω i k * k1 ω d k := by
  unfold k1; rw [add_mul, ZMod.val_add, pw_mod hω.pow_eq_one, pow_add]

lemma k1_norm {ω : ℂ} {n : ℕ} [NeZero n] (hω : IsPrimitiveRoot ω n) (d k : ZMod n) :
    ‖k1 ω d k‖ = 1 := by
  unfold k1; rw [norm_pow, hω.norm'_eq_one (NeZero.ne n), one_pow]

lemma k1_orth {ω : ℂ} {n : ℕ} [NeZero n] (hω : IsPrimitiveRoot ω n) (d j : ZMod n) :
    ∑ k, k1 ω d k * conj (k1 ω j k) = if d = j then (n : ℂ) else 0 := by
  have hn := NeZero.ne n
  have e : ∀ k : ZMod n, k1 ω d k * conj (k1 ω j k) = (ω ^ d.val * ω⁻¹ ^ j.val) ^ k.val := by
    intro k
    unfold k1
    rw [map_pow, Dft.conj_root hω hn, ZMod.val_mul, ZMod.val_mul, pw_mod hω.pow_eq_one,
      pw_mod (by rw [inv_pow, hω.pow_eq_one, inv_one]), mul_pow, ← pow_mul, ← pow_mul]
  simp_rw [e]
  rw [sum_zmod (fun m => (ω ^ d.val * ω⁻¹ ^ j.val) ^ m),
    Dft.dft_orth hω hn (ZMod.val_lt d) (ZMod.val_lt j)]
  simp only [ZMod.val_injective n |>.eq_iff]

section
variable {e : G → G → ℂ} (h1 : ∀ i d k, e (i + d) k = e i k * e d k)
  (h2 : ∀ d k, ‖e d k‖ = 1)
include h1

/-- Shift theorem: b(j) = a(j + d) has transform e(−d, k) A(k). -/
theorem shift (a : G → ℂ) (d k : G) :
    tr e (fun j => a (j + d)) k = e (-d) k * tr e a k := by
  unfold tr
  rw [mul_sum]
  refine Fintype.sum_equiv (Equiv.addRight d) _ _ (fun j => ?_)
  simp only [Equiv.coe_addRight]
  rw [show e j k = e (j + d + -d) k by rw [add_neg_cancel_right], h1]; ring

include h2

omit [Fintype G] in
lemma e_zero (k : G) : e 0 k = 1 := by
  have h := h1 0 0 k
  rw [add_zero] at h
  have hn : e 0 k ≠ 0 := fun h0 => by
    have := h2 0 k; rw [h0, norm_zero] at this; exact zero_ne_one this
  exact mul_left_cancel₀ hn (h.symm.trans (mul_one _).symm)

omit [Fintype G] in
lemma conj_neg (d k : G) : conj (e (-d) k) = e d k := by
  have hm : e (-d) k * e d k = 1 := by rw [← h1, neg_add_cancel, e_zero h1 h2]
  rw [conj_unit (h2 _ _), inv_eq_of_mul_eq_one_right hm]

/-- The phase-only spectrum of a and its shift b(j) = a(j + d) is e(d, k). -/
theorem phase (a : G → ℂ) (d k : G) (hA : tr e a k ≠ 0) :
    tr e a k * conj (tr e (fun j => a (j + d)) k) /
      (‖tr e a k * conj (tr e (fun j => a (j + d)) k)‖ : ℂ) = e d k := by
  rw [shift h1 a d k, map_mul, conj_neg h1 h2]
  have e1 : tr e a k * (e d k * conj (tr e a k)) = (Complex.normSq (tr e a k) : ℂ) * e d k := by
    rw [Complex.normSq_eq_conj_mul_self]; ring
  have hs : (0 : ℝ) < Complex.normSq (tr e a k) := Complex.normSq_pos.2 hA
  rw [e1, norm_mul, h2, mul_one, Complex.norm_real, Real.norm_of_nonneg hs.le]
  have h0 : (Complex.normSq (tr e a k) : ℂ) ≠ 0 := by exact_mod_cast hs.ne'
  rw [mul_div_cancel_left₀ _ h0]

/-- Inverse of the phase-only spectrum: with orthogonal kernels
(∑_k e(d, k) conj(e(j, k)) = N δ_dj) and A(k) ≠ 0 at every k, the surface
(1/N) ∑_k R(k) conj(e(j, k)) is 1 at j = d and 0 at every other j. -/
theorem delta [DecidableEq G] (ho : ∀ d j, ∑ k, e d k * conj (e j k) = if d = j then (Fintype.card G : ℂ) else 0)
    (a : G → ℂ) (hA : ∀ k, tr e a k ≠ 0) (d j : G) :
    (1 / Fintype.card G : ℂ) * ∑ k, tr e a k * conj (tr e (fun i => a (i + d)) k) /
      (‖tr e a k * conj (tr e (fun i => a (i + d)) k)‖ : ℂ) * conj (e j k) =
      if d = j then 1 else 0 := by
  simp_rw [phase h1 h2 a d _ (hA _), ho]
  have hc : (Fintype.card G : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  split_ifs
  · field_simp
  · rw [mul_zero]

end

/-- The code's 2-D kernel on ZMod h × ZMod w: ω₁^(j₁k₁) ω₂^(j₂k₂). -/
def k2 (ω₁ ω₂ : ℂ) {h w : ℕ} (j k : ZMod h × ZMod w) : ℂ := k1 ω₁ j.1 k.1 * k1 ω₂ j.2 k.2

variable {h w : ℕ} [NeZero h] [NeZero w] {ω₁ ω₂ : ℂ}

lemma k2_add (h₁ : IsPrimitiveRoot ω₁ h) (h₂ : IsPrimitiveRoot ω₂ w) (i d k : ZMod h × ZMod w) :
    k2 ω₁ ω₂ (i + d) k = k2 ω₁ ω₂ i k * k2 ω₁ ω₂ d k := by
  unfold k2; rw [Prod.fst_add, Prod.snd_add, k1_add h₁, k1_add h₂]; ring

lemma k2_norm (h₁ : IsPrimitiveRoot ω₁ h) (h₂ : IsPrimitiveRoot ω₂ w) (d k : ZMod h × ZMod w) :
    ‖k2 ω₁ ω₂ d k‖ = 1 := by
  unfold k2; rw [norm_mul, k1_norm h₁, k1_norm h₂, mul_one]

lemma k2_orth (h₁ : IsPrimitiveRoot ω₁ h) (h₂ : IsPrimitiveRoot ω₂ w) (d j : ZMod h × ZMod w) :
    ∑ k, k2 ω₁ ω₂ d k * conj (k2 ω₁ ω₂ j k) =
      if d = j then (Fintype.card (ZMod h × ZMod w) : ℂ) else 0 := by
  have e : ∀ k : ZMod h × ZMod w, k2 ω₁ ω₂ d k * conj (k2 ω₁ ω₂ j k) =
      (k1 ω₁ d.1 k.1 * conj (k1 ω₁ j.1 k.1)) * (k1 ω₂ d.2 k.2 * conj (k1 ω₂ j.2 k.2)) := by
    intro k; unfold k2; rw [map_mul]; ring
  simp_rw [e]
  rw [Fintype.sum_prod_type]
  simp_rw [← mul_sum, ← sum_mul, k1_orth h₁, k1_orth h₂, Fintype.card_prod, ZMod.card,
    Prod.ext_iff]
  split_ifs <;> simp_all

/-- phcorr() (mthd = 1) on an h × w image: if b(j) = a(j + d) (circular
shift) and no A(k) is 0, the phase-correlation surface
(1/(h w)) ∑_k R(k) conj(e(j, k)) is the Kronecker delta at d. -/
theorem poc2 (h₁ : IsPrimitiveRoot ω₁ h) (h₂ : IsPrimitiveRoot ω₂ w)
    (a : ZMod h × ZMod w → ℂ) (hA : ∀ k, tr (k2 ω₁ ω₂) a k ≠ 0) (d j : ZMod h × ZMod w) :
    (1 / Fintype.card (ZMod h × ZMod w) : ℂ) * ∑ k, tr (k2 ω₁ ω₂) a k *
      conj (tr (k2 ω₁ ω₂) (fun i => a (i + d)) k) /
      (‖tr (k2 ω₁ ω₂) a k * conj (tr (k2 ω₁ ω₂) (fun i => a (i + d)) k)‖ : ℂ) *
      conj (k2 ω₁ ω₂ j k) = if d = j then 1 else 0 :=
  delta (k2_add h₁ h₂) (k2_norm h₁ h₂) (k2_orth h₁ h₂) a hA d j

/-- The hypotheses are satisfiable: e^(−2πi/n) is a primitive n-th root (the
code's forward kernel), for n = h = w = 8. -/
example : IsPrimitiveRoot (Complex.exp (-(2 * Real.pi * Complex.I / 8))) 8 := by
  rw [Complex.exp_neg]; exact (Complex.isPrimitiveRoot_exp 8 (by norm_num)).inv

end Crimlab.Dft2
