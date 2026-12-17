module

public import TodaResolvent.PaisLimit

/-! Reindex the right columns to match the charge pairing. Both determinants
pick up the same sign, even when the numerator vanishes. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Toda.Wronskian Toda.Jost

variable {C : Type*} [Fintype C] [DecidableEq C] {κ : C → ℂ} {f g : C → Wave C}
    {bar : Equiv.Perm C} {D : ℂ}

theorem jost_pais_bar (hk : ∀ c, 0 < (κ c).re)
    (h : Quadrature κ f (fun c => g (bar c)) D) :
    D = (table f g 0).det / (free κ bar).det := by
  have num : table f (fun c => g (bar c)) 0 = (table f g 0).submatrix id bar := by
    ext i j
    rfl
  have den : free κ (Equiv.refl C) = (free κ bar).submatrix id bar := by
    ext i j
    by_cases hij : i = j <;> simp [free,hij]
  have nz := free_nonzero hk (Equiv.refl C)
  rw [den, Matrix.det_permute'] at nz
  rw [jost_pais hk h, num, den, Matrix.det_permute', Matrix.det_permute']
  apply mul_div_mul_left
  intro e
  exact nz (by rw [e, zero_mul])

end Toda.Pais
