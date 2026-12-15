module

public import TodaClassical.Roots
public import Mathlib.Analysis.Fourier.ZMod
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp

@[expose] public section

/-! The nonconstant Fourier basis is a complete mass eigenbasis.
The frequency is positive in the exponential, as in the Hirota ansatz. -/
open Matrix
open scoped Real
noncomputable section
namespace Toda.Classical

open ZMod AddChar Complex
variable {h : ℕ} [NeZero h]

def wave (a j : ZMod h) := stdAddChar (a*j)
def angle (a : ZMod h) : ℝ := π*a.val/h
def particleMass (m : ℝ) (a : ZMod h) := 2*m*Real.sin (angle a)

theorem wave_basis_independent (h : ℕ) [NeZero h] :
    LinearIndependent ℂ (wave (h := h)) := by
  have e : wave (h := h) =
      ((Pi.basisFun ℂ (ZMod h)).map ZMod.dft) ∘ (fun i => -i) := by
    funext a j
    simp [wave, Pi.basisFun_apply, dft_apply, Pi.single_apply]
  rw [e]
  exact (Module.Basis.linearIndependent _).comp _ neg_injective

theorem wave_mem {a : ZMod h} (ha : a ≠ 0) : wave a ∈ plane ℂ h := by
  change ∑ j, stdAddChar (a*j) = 0
  exact sum_eq_zero_of_ne_one (isPrimitive_stdAddChar h ha)

theorem wave_span (h : ℕ) [NeZero h] :
    Submodule.span ℂ (Set.range (fun a : {a : ZMod h // a ≠ 0} => wave a.val)) = plane ℂ h := by
  refine le_antisymm (Submodule.span_le.mpr ?_) ?_
  · rintro _ ⟨a,rfl⟩
    exact wave_mem a.property
  intro x hx
  have hz : ZMod.dft x 0 = 0 := (dft_apply_zero x).trans hx
  have e : (h:ℂ)⁻¹ • ∑ a, ZMod.dft x a • wave a = x := by
    funext j
    simpa only [Pi.smul_apply, Finset.sum_apply, wave, invDFT_apply, smul_eq_mul, mul_comm]
      using congrFun (ZMod.dft.symm_apply_apply x) j
  rw [← e]
  refine Submodule.smul_mem _ _ (Submodule.sum_mem _ fun a _ => ?_)
  by_cases ha : a = 0
  · simp [ha, hz]
  exact Submodule.smul_mem _ _ (Submodule.subset_span ⟨⟨a,ha⟩,rfl⟩)

theorem physical_basis (h : ℕ) [NeZero h] :
    LinearIndependent ℂ (fun a : {a : ZMod h // a ≠ 0} => wave a.val) ∧
    Submodule.span ℂ (Set.range (fun a : {a : ZMod h // a ≠ 0} => wave a.val)) =
      Submodule.span ℂ (Set.range (root (h := h) (K := ℂ))) := by
  rw [span_roots]
  exact ⟨(wave_basis_independent h).comp _ Subtype.val_injective, wave_span h⟩

theorem phase_exp (a : ZMod h) :
    stdAddChar a = exp (2*(angle a : ℂ)*I) := by
  have e := ZMod.stdAddChar_coe (N := h) (a.val : ℤ)
  rw [Int.cast_natCast, ZMod.natCast_zmod_val] at e
  rw [e]
  unfold angle
  push_cast
  ring_nf

theorem phase_ne (a : ZMod h) : stdAddChar a ≠ 0 := by
  rw [phase_exp]
  exact exp_ne_zero _

theorem dispersion (a : ZMod h) (m : ℝ) :
    (m:ℂ)^2 * (2 - stdAddChar a - (stdAddChar a)⁻¹) = (particleMass m a : ℂ)^2 := by
  rw [phase_exp, ← exp_neg, ← neg_mul, exp_mul_I, exp_mul_I, cos_neg, sin_neg,
    cos_two_mul_eq_one_sub]
  unfold particleMass
  push_cast
  ring

theorem mass_eigenvector (a : ZMod h) (m : ℝ) :
    mass root (fun _ => 1) (m:ℂ) *ᵥ wave a = (particleMass m a : ℂ)^2 • wave a := by
  funext j
  rw [mass_cycle, ← dispersion, Pi.smul_apply, smul_eq_mul]
  simp only [wave, sub_eq_add_neg, mul_add, mul_one, mul_neg, map_add_eq_mul, map_neg_eq_inv]
  ring

theorem particle_positive {a : ZMod h} (ha : a ≠ 0) {m : ℝ} (hm : 0 < m) :
    0 < particleMass m a := by
  have hv : 0 < (a.val:ℝ) := by exact_mod_cast (ZMod.val_pos.mpr ha)
  have hh : 0 < (h:ℝ) := by exact_mod_cast NeZero.pos h
  have ht : (a.val:ℝ) < h := by exact_mod_cast a.val_lt
  refine mul_pos (by positivity) (Real.sin_pos_of_pos_of_lt_pi ?_ ?_)
  · exact div_pos (mul_pos Real.pi_pos hv) hh
  · exact (div_lt_iff₀ hh).mpr (mul_lt_mul_of_pos_left ht Real.pi_pos)

theorem conjugate_mass (a : ZMod h) (m : ℝ) :
    particleMass m (-a) = particleMass m a := by
  by_cases ha : a = 0
  · simp [ha]
  have hh : (h:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne h
  have e : angle (-a) = π - angle a := by
    rw [angle, angle, ZMod.neg_val, ite_eq_right ha, Nat.cast_sub a.val_lt.le]
    field_simp
  rw [particleMass, particleMass, e, Real.sin_pi_sub]

theorem self_conjugate {a : ZMod h} (ha : a ≠ 0) :
    -a = a ↔ 2*a.val = h := by
  have e : -a = a ↔ (-a).val = a.val := by
    constructor
    · exact fun he => congrArg ZMod.val he
    · intro he
      simpa only [ZMod.natCast_zmod_val] using congrArg (fun x : ℕ => (x : ZMod h)) he
  rw [e, ZMod.neg_val, ite_eq_right ha]
  have := a.val_lt
  omega

end Toda.Classical
