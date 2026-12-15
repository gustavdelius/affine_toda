module

public import TodaClassical.Degeneracy
public import TodaClassical.Hirota
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Eigs
public import Mathlib.Analysis.Complex.Polynomial.Basic

/-! Identification of the physical masses and the common soliton phase. -/

@[expose] public section
open Matrix
open scoped Real
noncomputable section
namespace Toda.Classical

open ZMod AddChar Complex

/-- General finite-data trace sum rule. Eigenvalues are counted with algebraic multiplicity. -/
theorem mass_sum_rule {J D : Type*} [Fintype J] [Fintype D] [DecidableEq D]
    (α : J → D → ℂ) (n : J → ℂ) (m : ℂ) :
    (mass α n m).charpoly.roots.sum = m^2 * ∑ j, n j * (α j ⬝ᵥ α j) := by
  rw [← Matrix.trace_eq_sum_roots_charpoly, mass_trace]

variable {h : ℕ} [NeZero h]

theorem cyclic_trace (hh : 2 ≤ h) (m : ℝ) :
    (mass (root (h := h)) (fun _ => 1) m).trace = 2*h*m^2 := by
  rw [mass_trace]
  simp [fun j : ZMod h => length_sq (K := ℝ) j hh, ZMod.card]
  ring

/-- The zero label contributes zero. The remaining labels are exactly the physical basis. -/
theorem cyclic_mass_sum (h : ℕ) [NeZero h] (hh : 2 ≤ h) (m : ℝ) :
    ∑ a : ZMod h, (particleMass m a)^2 = 2*h*m^2 := by
  let _ : Fact (1 < h) := ⟨hh⟩
  have s : ∑ a : ZMod h, stdAddChar a = 0 := by
    simpa using (sum_eq_zero_of_ne_one (isPrimitive_stdAddChar h (one_ne_zero : (1:ZMod h) ≠ 0)))
  have t : ∑ a : ZMod h, (stdAddChar a)⁻¹ = 0 := by
    simp only [← map_neg_eq_inv]
    exact (Equiv.sum_comp (Equiv.neg (ZMod h)) (stdAddChar : ZMod h → ℂ)).trans s
  apply ofReal_injective
  push_cast
  simp_rw [← dispersion]
  rw [← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_sub_distrib, s, t]
  simp [ZMod.card]
  ring

theorem wave_formula (a j : ZMod h) :
    wave a j = exp (2*π*I/(h:ℂ)) ^ (j.val*a.val) := by
  have e : stdAddChar (1 : ZMod h) = exp (2*π*I/(h:ℂ)) := by
    simpa using (stdAddChar_coe (N := h) (1:ℤ))
  rw [← e, ← map_nsmul_eq_pow, nsmul_eq_mul, Nat.cast_mul,
    natCast_zmod_val, natCast_zmod_val, mul_one, mul_comm j, wave]

/-- The actual exponential ansatz in eq-an-soliton. -/
theorem soliton_formula (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    tau a j m θ ξ x t = 1 + exp (2*π*I/(h:ℂ)) ^ (j.val*a.val) *
      exp ((particleMass m a : ℂ)*((x:ℂ)*cosh θ-(t:ℂ)*sinh θ)+ξ) := by
  rw [tau, wave_formula, pulse]

end Toda.Classical
