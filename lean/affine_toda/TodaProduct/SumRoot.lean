module

public import TodaProduct.Growth
public import Mathlib.Algebra.DirectSum.LinearMap
public import Mathlib.Analysis.InnerProductSpace.Trace

/-! A finite collection of generalized eigenspaces gives a finite-dimensional
invariant subspace. Its trace counts eigenvalues with multiplicity. The
ambient space need not be finite dimensional. -/
@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Module Set
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {K : E →L[ℂ] E}

theorem root_trace (f : End ℂ E) (μ : ℂ)
    [FiniteDimensional ℂ (f.maxGenEigenspace μ)]
    (hf : MapsTo f (f.maxGenEigenspace μ) (f.maxGenEigenspace μ)) :
    LinearMap.trace ℂ (f.maxGenEigenspace μ) (f.restrict hf) =
      (finrank ℂ (f.maxGenEigenspace μ) : ℂ) * μ := by
  let p := f.maxGenEigenspace μ
  let g : End ℂ p := f.restrict hf
  have n : IsNilpotent (g - μ • 1) := by
    refine ⟨finrank ℂ p,LinearMap.ext fun x => ?_⟩
    change x ∈ LinearMap.ker ((g - μ • 1) ^ finrank ℂ p)
    rw [← End.mem_genEigenspace_nat,← End.maxGenEigenspace_eq_genEigenspace_finrank]
    change x ∈ End.genEigenspace (f.restrict hf) μ ⊤
    rw [End.genEigenspace_restrict f p ⊤ μ hf]
    exact x.property
  have t := isNilpotent_iff_eq_zero.mp (LinearMap.isNilpotent_trace_of_isNilpotent n)
  rw [map_sub,map_smul,LinearMap.trace_one,smul_eq_mul,sub_eq_zero,mul_comm] at t
  exact t

theorem restrict_bound (h : Summable K.singularValue) (p : Submodule ℂ E)
    [FiniteDimensional ℂ p] (hp : MapsTo K.toLinearMap p p) :
    ‖LinearMap.trace ℂ p (K.toLinearMap.restrict hp)‖ ≤ K.nuclearENorm.toReal := by
  let b := stdOrthonormalBasis ℂ p
  rw [LinearMap.trace_eq_sum_inner _ b]
  exact Schatten.diagonal_bound (F := ContinuousLinearMap.id ℂ E)
    (b.orthonormal.comp_linearIsometry p.subtypeₗᵢ)
    (K.nuclearENorm_ne_top_iff_summable.mpr h) ContinuousLinearMap.norm_id_le

variable [CompleteSpace E] [SecondCountableTopology E]

theorem partial_eigen_bound (h : Summable K.singularValue) (s : Finset {μ : ℂ // μ ≠ 0}) :
    ‖∑ μ ∈ s, (mult K μ.val : ℂ) * μ.val‖ ≤ K.nuclearENorm.toReal := by
  let f : End ℂ E := K.toLinearMap
  let N := fun μ : {μ : ℂ // μ ≠ 0} => f.maxGenEigenspace μ.val
  have fd : ∀ i, FiniteDimensional ℂ (N i) := fun i => (Mult.eigenvalue_order h i.property).1
  have inv (i) : MapsTo f (N i) (N i) := End.mapsTo_maxGenEigenspace_of_comm (Commute.refl f) _
  have ind : iSupIndep (fun i : s => N i) :=
    (f.independent_maxGenEigenspace.comp Subtype.val_injective).comp Subtype.val_injective
  let p := ⨆ i ∈ s, N i
  have fin : FiniteDimensional ℂ p := by
    unfold p
    rw [← Finset.sup_eq_iSup]
    infer_instance
  have hp : MapsTo f p p := LinearMap.mapsTo_biSup_of_mapsTo (s : Set {μ : ℂ // μ ≠ 0}) inv
  have e := LinearMap.trace_eq_sum_trace_restrict_of_eq_biSup (N := N) s ind inv p rfl hp
  have b := restrict_bound h p hp
  change ‖LinearMap.trace ℂ p (f.restrict hp)‖ ≤ _ at b
  rw [e] at b
  have a (i : {μ : ℂ // μ ≠ 0}) :
      LinearMap.trace ℂ (N i) (f.restrict (inv i)) = (mult K i.val : ℂ) * i.val := by
    rw [mult,ite_eq_right i.property]
    exact root_trace f i.val (inv i)
  simpa only [a] using b

end Toda.ProdDet
