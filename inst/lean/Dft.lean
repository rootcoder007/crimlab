/-
  crimlab: inst/lean/Dft.lean

  Finite Fourier facts of spgrm() and phcorr(), as coded (the transform
  X_k = ∑_{j<K} x_j ω^(jk) with ω = e^(−2πi/K), any primitive K-th root).

    * dft_orth: ∑_{k<K} (ω^j ω^(−l))^k is K if j = l and 0 otherwise.
    * spgrm(): Parseval for one (windowed, zero-padded) frame:
      ∑_k |X_k|² = K ∑_j x_j² (parseval).
    * phcorr(): when B_k = A_k ω^(−dk) (b the circular shift of a by d) and no
      A_k is 0, the phase-only spectrum A_k conj(B_k)/|A_k conj(B_k)| is ω^(dk)
      and its inverse transform is the Kronecker delta at d (poc_delta).

  Not proved here: the shift theorem itself (B_k = A_k ω^(−dk) is a
  hypothesis), the NCC peak of phcorr(), the FFT's agreement with the sum.

  Source for poc_delta: C. D. Kuglin and D. C. Hines, The phase
  correlation image alignment method, Proceedings of the IEEE 1975
  International Conference on Cybernetics and Society, New York, 163-165:
  p. 163, the phase correlation function (1) and, for a cyclic shift, the
  shift theorem (2) and the delta function at the point of registration.
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset ComplexConjugate

namespace Crimlab.Dft

/-- Orthogonality of the DFT characters: for ω a primitive K-th root of unity
and j, l < K, ∑_{k<K} (ω^j (ω⁻¹)^l)^k = K if j = l, else 0. -/
theorem dft_orth {K : ℕ} {ω : ℂ} (hω : IsPrimitiveRoot ω K) (hK : K ≠ 0) {j l : ℕ}
    (hj : j < K) (hl : l < K) :
    ∑ k ∈ range K, (ω ^ j * ω⁻¹ ^ l) ^ k = if j = l then (K : ℂ) else 0 := by
  have h0 : ω ≠ 0 := hω.ne_zero hK
  split_ifs with h
  · subst h; rw [inv_pow, mul_inv_cancel₀ (pow_ne_zero _ h0)]; simp
  · have hr : ω ^ j * ω⁻¹ ^ l ≠ 1 := by
      intro e
      rw [inv_pow, mul_inv_eq_one₀ (pow_ne_zero _ h0)] at e
      exact h (hω.pow_inj hj hl e)
    rw [geom_sum_eq hr, div_eq_zero_iff]; left
    rw [mul_pow, ← pow_mul, ← pow_mul, mul_comm j K, mul_comm l K, pow_mul, pow_mul, inv_pow,
      hω.pow_eq_one, inv_one, one_pow, one_pow, mul_one, sub_self]

/-- For a root of unity, conj ω = ω⁻¹. -/
lemma conj_root {K : ℕ} {ω : ℂ} (hω : IsPrimitiveRoot ω K) (hK : K ≠ 0) : conj ω = ω⁻¹ := by
  have hn : Complex.normSq ω = 1 := by
    rw [Complex.normSq_eq_norm_sq, hω.norm'_eq_one hK, one_pow]
  rw [Complex.inv_def, hn]; simp

/-- spgrm() Parseval: for real x_0..x_(K−1) (the windowed frame, zero-padded)
∑_k |∑_j x_j ω^(jk)|² = K ∑_j x_j², ω a primitive K-th root (the code's
e^(−2πi/K)); not the one-sided spectrum's doubling. -/
theorem parseval {K : ℕ} {ω : ℂ} (hω : IsPrimitiveRoot ω K) (hK : K ≠ 0) (x : ℕ → ℝ) :
    ∑ k ∈ range K, Complex.normSq (∑ j ∈ range K, (x j : ℂ) * ω ^ (j * k)) =
      K * ∑ j ∈ range K, x j ^ 2 := by
  apply Complex.ofReal_injective
  push_cast
  simp_rw [← Complex.mul_conj, map_sum, map_mul, Complex.conj_ofReal, map_pow, conj_root hω hK,
    sum_mul_sum]
  rw [sum_comm]
  have e : ∀ j ∈ range K, ∑ k ∈ range K, ∑ l ∈ range K, (x j : ℂ) * ω ^ (j * k) * ((x l : ℂ) * ω⁻¹ ^ (l * k)) =
      ∑ l ∈ range K, (x j : ℂ) * x l * ∑ k ∈ range K, (ω ^ j * ω⁻¹ ^ l) ^ k := by
    intro j _
    rw [sum_comm]; apply sum_congr rfl; intro l _
    rw [mul_sum]; apply sum_congr rfl; intro k _; ring
  rw [sum_congr rfl e]
  have e2 : ∀ j ∈ range K, ∑ l ∈ range K, (x j : ℂ) * x l * ∑ k ∈ range K, (ω ^ j * ω⁻¹ ^ l) ^ k =
      K * (x j : ℂ) ^ 2 := by
    intro j hj
    rw [sum_congr rfl fun l hl => by rw [dft_orth hω hK (mem_range.1 hj) (mem_range.1 hl)]]
    simp only [mul_ite, mul_zero, sum_ite_eq, hj, ite_true]; ring
  rw [sum_congr rfl e2, mul_sum]

/-- phcorr(): if B_k = A_k (ω⁻¹)^(dk) (b the circular shift of a by d, the DFT
shift theorem, assumed) and A_k ≠ 0, the phase-only spectrum
A_k conj(B_k)/|A_k conj(B_k)| is ω^(dk), and its inverse transform
(1/K) ∑_k R_k (ω⁻¹)^(jk) is 1 at j = d and 0 at every other j < K; not the
NCC peak. -/
theorem poc_delta {K : ℕ} {ω : ℂ} (hω : IsPrimitiveRoot ω K) (hK : K ≠ 0) (A B : ℕ → ℂ) (d : ℕ)
    (hd : d < K) (hB : ∀ k, B k = A k * ω⁻¹ ^ (d * k)) (hA : ∀ k, A k ≠ 0) {j : ℕ} (hj : j < K) :
    (1 / K : ℂ) * ∑ k ∈ range K, A k * conj (B k) / (‖A k * conj (B k)‖ : ℂ) * ω⁻¹ ^ (j * k) =
      if d = j then 1 else 0 := by
  have hc : conj ω⁻¹ = ω := by rw [map_inv₀, conj_root hω hK, inv_inv]
  have hn : ‖ω‖ = 1 := hω.norm'_eq_one hK
  have hR : ∀ k, A k * conj (B k) / (‖A k * conj (B k)‖ : ℂ) = ω ^ (d * k) := by
    intro k
    have e : A k * conj (B k) = (Complex.normSq (A k) : ℂ) * ω ^ (d * k) := by
      rw [hB, map_mul, map_pow, hc, ← mul_assoc, Complex.mul_conj]
    have hs : (0 : ℝ) < Complex.normSq (A k) := Complex.normSq_pos.2 (hA k)
    rw [e, norm_mul, norm_pow, hn, one_pow, mul_one, Complex.norm_real, Real.norm_of_nonneg hs.le]
    have h0 : (Complex.normSq (A k) : ℂ) ≠ 0 := by exact_mod_cast hs.ne'
    rw [mul_div_cancel_left₀ _ h0]
  simp_rw [hR]
  have e3 : ∀ k ∈ range K, ω ^ (d * k) * ω⁻¹ ^ (j * k) = (ω ^ d * ω⁻¹ ^ j) ^ k := fun k _ => by ring
  rw [sum_congr rfl e3, dft_orth hω hK hd hj]
  split_ifs
  · field_simp
  · rw [mul_zero]

end Crimlab.Dft
