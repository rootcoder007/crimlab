/-
  crimlab: inst/lean/Pan.lean

  Panel and imputation facts, read from the code (lrcce(), wsctst(),
  mipmm()).

    * lrcce(): the long-run effect theta = sum beta / phi, phi = 1 - sum
      rho, is the steady state: y = theta x solves y = (sum rho) y +
      (sum beta) x.
    * wsctst(): for errors without serial correlation and of constant
      variance s, the first differences have correlation -1/2, the null
      value of Wooldridge's test.
    * mipmm(): every imputed value is the observed outcome of a donor, so
      it lies between the smallest and the largest observed outcome.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Pan

/-- lrcce(): the long-run effect is the steady state of the dynamic
equation. -/
theorem lr_steady (r b x : ℝ) (h : 1 - r ≠ 0) : b / (1 - r) * x = r * (b / (1 - r) * x) + b * x := by
  field_simp
  ring

/-- wsctst(): with Var e_t = s and no serial covariance, Cov(De_t, De_(t-1))
/ Var(De_t) = (0 - 0 - s + 0) / (s + s - 2 * 0) = -1/2. -/
theorem wool_half (s : ℝ) (hs : s ≠ 0) : (0 - 0 - s + 0) / (s + s - 2 * 0) = -1 / 2 := by
  field_simp
  ring

/-- mipmm(): an imputation taken from a donor in the observed set S lies
between the smallest and the largest observed outcome. -/
theorem pmm_range {ι : Type*} (S : Finset ι) (hS : S.Nonempty) (y : ι → ℝ) (d : ι) (hd : d ∈ S) :
    S.inf' hS y ≤ y d ∧ y d ≤ S.sup' hS y :=
  ⟨Finset.inf'_le y hd, Finset.le_sup' y hd⟩

end Crimlab.Pan
