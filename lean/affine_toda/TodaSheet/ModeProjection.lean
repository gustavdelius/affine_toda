module

public import TodaContinuum.Jordan
public import TodaContinuum.Matrix

/-! Nonconstant Fourier channels on products of Lebesgue L² spaces. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal Toda.CyclicLimit
open Toda.Classical (wave wave_mem particleMass)
variable {h : ℕ} [NeZero h] {m : ℝ} {z : ℂ}

abbrev H := Lp ℂ 2 (volume : Measure ℝ)

def project (b : Particle h) : State (ZMod h) →L[ℂ] H where
  toFun f := ∑ i, (modes h)⁻¹ b.val i • f i
  map_add' := by
    intro f g
    simp only [Pi.add_apply,smul_add,Finset.sum_add_distrib]
  map_smul' := by
    intro c f
    simp only [Pi.smul_apply,RingHom.id_apply,Finset.smul_sum]
    exact Finset.sum_congr rfl fun _ _ => smul_comm _ _ _
  cont := continuous_finsetSum _ fun i _ =>
    (show Continuous (fun f : State (ZMod h) => f i) from continuous_apply i).const_smul
      ((modes h)⁻¹ b.val i)

theorem project_apply (b : Particle h) (f : State (ZMod h)) :
    project b f = ∑ i, (modes h)⁻¹ b.val i • f i := rfl

theorem combine_ae {ι : Type} [Fintype ι] (c : ι → ℂ) (f : ι → H) :
    ⇑(∑ i, c i • f i) =ᵐ[volume] fun x => ∑ i, c i * f i x := by
  filter_upwards [Lp.coeFn_fun_finsetSum Finset.univ (fun i => c i • f i),
    ae_all_iff.mpr (fun i => Lp.coeFn_smul (c i) (f i))] with x e t
  rw [e]
  exact Finset.sum_congr rfl fun i _ => t i

theorem project_ae (b : Particle h) (f : State (ZMod h)) :
    project b f =ᵐ[volume] fun x => ∑ i, (modes h)⁻¹ b.val i * f i x :=
  combine_ae (fun i => (modes h)⁻¹ b.val i) f

def assemble (R : Particle h → H →L[ℂ] H) : State (ZMod h) →L[ℂ] State (ZMod h) where
  toFun f i := ∑ b : Particle h, modes h i b.val • R b (project b f)
  map_add' := by
    intro f g
    funext i
    simp only [Pi.add_apply,map_add,smul_add,Finset.sum_add_distrib]
  map_smul' := by
    intro c f
    funext i
    simp only [Pi.smul_apply,RingHom.id_apply,map_smul,Finset.smul_sum]
    exact Finset.sum_congr rfl fun _ _ => smul_comm _ _ _
  cont := continuous_pi fun i => continuous_finsetSum _ fun b _ =>
    ((R b).continuous.comp (project b).continuous).const_smul (modes h i b.val)

theorem formula (R : Particle h → H →L[ℂ] H) (f : State (ZMod h)) (i : ZMod h) :
    assemble R f i = ∑ b : Particle h, modes h i b.val • R b (project b f) := rfl

theorem physical (R : Particle h → H →L[ℂ] H) (f : State (ZMod h)) :
    assemble R f ∈ plane h := by
  change ∑ i, assemble R f i = 0
  simp_rw [formula]
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro b _
  have e : ∑ i, modes h i b.val = 0 := wave_mem b.property
  rw [← Finset.sum_smul,e,zero_smul]

end Toda.FreeMode
