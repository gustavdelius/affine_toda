module

public import TodaSheet.ModeProjection
public import TodaDet.ProfileMatrix

/-! Nonconstant Fourier synthesis exactly recovers any physical input.
The zero mode is discarded before solving the inhomogeneous equation. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal Toda.CyclicLimit
open Toda.Classical (wave wave_mem particleMass)
variable {h : ℕ} [NeZero h] {m : ℝ} {z : ℂ}

open Matrix

theorem recover (v : ZMod h → ℂ) (s : ∑ i, v i = 0) (i : ZMod h) :
    ∑ b : Particle h, modes h i b.val * (∑ j, (modes h)⁻¹ b.val j * v j) = v i := by
  let y := (modes h)⁻¹ *ᵥ v
  have t (j : ZMod h) : ∑ b, modes h j b * y b = v j := by
    change (modes h *ᵥ ((modes h)⁻¹ *ᵥ v)) j = v j
    rw [mulVec_mulVec,mul_nonsing_inv _ (nonsingular h),one_mulVec]
  have p : ∑ b, (∑ j, modes h j b) * y b = 0 := by
    simp only [Finset.sum_mul]
    rw [Finset.sum_comm]
    simp only [t,s]
  have n : y 0 = 0 := by
    rw [Finset.sum_eq_single (0 : ZMod h)] at p
    · have nh : (h:ℂ) ≠ 0 := by exact_mod_cast NeZero.ne h
      simpa [modes,wave,ZMod.card,nh] using p
    · intro b _ hb
      rw [show ∑ j, modes h j b = 0 from wave_mem hb,zero_mul]
    · simp
  have l := t i
  rw [ProfileDet.nonconstant (fun b => modes h i b * y b) (by rw [n,mul_zero])] at l
  exact l

theorem recover_ae {f : State (ZMod h)} (hf : f ∈ plane h) (i : ZMod h) :
    ∀ᵐ x : ℝ, ∑ b : Particle h, modes h i b.val * project b f x = f i x := by
  have s : ∑ j, f j = 0 := hf
  filter_upwards [Lp.coeFn_fun_finsetSum Finset.univ f, Lp.coeFn_zero ℂ 2 volume,
    ae_all_iff.mpr (fun b : Particle h => project_ae b f)] with x t z e
  rw [s,z] at t
  simp_rw [e]
  exact recover (fun j => f j x) t.symm i

end Toda.FreeMode
