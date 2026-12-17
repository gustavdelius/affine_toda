import NestedModes
import WickHamiltonian
open Filter Topology MeasureTheory Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

def levels (R : Type) [Fintype R] [DecidableEq R] : Submodule ℂ (ambient R) :=
  ⨆ W, level W R

def common (R : Type) [Fintype R] [DecidableEq R] := (levels R).topologicalClosure

abbrev H (R : Type) [Fintype R] [DecidableEq R] := ↥(common R)

instance (R : Type) [Fintype R] [DecidableEq R] : CompleteSpace (H R) :=
  (levels R).isClosed_topologicalClosure.completeSpace_coe

theorem level_le (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] : level W R ≤ common R :=
  (le_iSup (fun k => level k R) W).trans (levels R).le_topologicalClosure

def inclusion (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] : States W R →ₗᵢ[ℂ] H R where
  toFun x := ⟨(model W R).embed x,level_le W R ⟨x,rfl⟩⟩
  map_add' x y := Subtype.ext ((model W R).embed.map_add x y)
  map_smul' c x := Subtype.ext ((model W R).embed.map_smul c x)
  norm_map' x := (model W R).embed.norm_map x

instance (R : Type) [Fintype R] [DecidableEq R] : Nontrivial (H R) := by
  let m := model 0 R
  let v := coherent m.c (0 : Field (Index 0 R))
  refine ⟨inclusion 0 R v,0,fun h => ?_⟩
  have hv : m.embed v = 0 := congrArg Subtype.val h
  rw [show m.embed v = _ from m.on_vector 0] at hv
  have ht := vector_inner (tag 0 R) 0 0
  simp [hv] at ht

abbrev inj (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  (inclusion W R).toContinuousLinearMap

abbrev proj (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  ContinuousLinearMap.adjoint (inj W R)

theorem inj_norm (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] : ‖inj W R‖ ≤ 1 := by
  apply ContinuousLinearMap.opNorm_le_bound _ zero_le_one
  intro x
  rw [one_mul]
  exact ((inclusion W R).norm_map x).le

theorem proj_norm (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] : ‖proj W R‖ ≤ 1 := by
  rw [proj,LinearIsometryEquiv.norm_map]
  exact inj_norm _ _

theorem left (x : States W R) : proj W R (inj W R x) = x := by
  apply ext_inner_left ℂ
  intro y
  rw [proj,ContinuousLinearMap.adjoint_inner_right]
  exact (inclusion W R).inner_map_map y x

theorem dense_levels (x : H R) {ε : ℝ} (hε : 0 < ε) :
    ∃ W, ∃ y : States W R, dist x (inj W R y) < ε := by
  have h : x.val ∈ closure (levels R : Set (ambient R)) := x.property
  obtain ⟨z,hz,hd⟩ := Metric.mem_closure_iff.mp h ε hε
  have hm : Directed (· ≤ ·) (fun k => level k R) := fun i j =>
    ⟨max i j,level_mono (le_max_left _ _),level_mono (le_max_right _ _)⟩
  obtain ⟨k,y,rfl⟩ := (Submodule.mem_iSup_of_directed _ hm).mp hz
  exact ⟨k,y,hd⟩

end Toda.Cylinder.Sine
