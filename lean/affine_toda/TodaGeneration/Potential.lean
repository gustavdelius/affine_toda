module

public import TodaGeneration.Base

/-! The vacuum mass matrix and the soliton perturbation act by bounded
operators preserving the physical zero-sum space. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Heat (Potential Op Resolves Evolution vacuum)
open Toda.Modal (plane)
open Toda.WeakDomain (Graph State)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}
variable {U V : ℝ → Op h} {W : Potential h}

def relation (W : Potential h) (v f : plane h) := Graph W 0 v.val f.val

def mass (h : ℕ) [NeZero h] (m : ℝ) : State (ZMod h) →L[ℂ] State (ZMod h) :=
  ContinuousLinearMap.pi fun i => ∑ j : ZMod h, Physical.free h m i j • ContinuousLinearMap.proj j

theorem mass_apply (m : ℝ) (v : State (ZMod h)) (i : ZMod h) :
    mass h m v i = ∑ j, Physical.free h m i j • v j := by
  change (∑ j : ZMod h, Physical.free h m i j •
    (ContinuousLinearMap.proj j : State (ZMod h) →L[ℂ] FreeMode.H)) v = _
  rw [sum_apply]
  rfl

theorem mass_range (m : ℝ) (v : State (ZMod h)) : mass h m v ∈ plane h := by
  change ∑ i, mass h m v i = 0
  simp_rw [mass_apply]
  rw [Finset.sum_comm]
  refine Finset.sum_eq_zero fun j _ => ?_
  rw [← Finset.sum_smul]
  have e : ∑ i, Physical.free h m i j = 0 := by
    simp_rw [Physical.free_entry]
    rw [Finset.sum_comm]
    simp only [← Finset.sum_mul,← Finset.mul_sum,Physical.root_sum,mul_zero,zero_mul,
      Finset.sum_const_zero]
  rw [e,zero_smul]

theorem mass_factors (h : ℕ) [NeZero h] (m : ℝ) :
    Isolated.Factors 0 (vacuum h m) (ContinuousLinearMap.id ℂ _) (mass h m) := by
  intro v i
  simp only [ContinuousLinearMap.id_apply,mass_apply,vacuum,Pi.zero_apply,sub_zero]
  exact FreeMode.combine_ae (fun j => Physical.free h m i j) v

def massOp (h : ℕ) [NeZero h] (m : ℝ) : Op h :=
  ((mass h m).codRestrict (plane h) (mass_range m)).comp (plane h).subtypeL

theorem vacuum_graph (m : ℝ) (v f : plane h) :
    relation (vacuum h m) v f ↔ relation 0 v (f - massOp h m v) := by
  rw [relation,Isolated.graph _ (mass_factors h m)]
  rfl

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem potential_graph :
    ∃ D : Op h, ∀ v f : plane h, relation (Regular.matrix m a ξ) v f ↔
      relation 0 v (f - D v) := by
  obtain ⟨L,B,l,b⟩ := Weight.maps hm ha reg
  let d : Op h := (B.codRestrict (plane h) (Weight.range_plane b)).comp
    (L.comp (plane h).subtypeL)
  refine ⟨d + massOp h m,fun v f => ?_⟩
  rw [add_apply,← sub_sub,← vacuum_graph,relation,Isolated.graph _ (Weight.factors l b)]
  rfl

end Toda.Generation
