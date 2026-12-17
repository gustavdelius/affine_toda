module

public import TodaDet.OdeProjection
public import TodaHeat.PhaseClass
public import TauCeti.Analysis.InnerProductSpace.HilbertSchmidt.Columns
public import Mathlib.Analysis.InnerProductSpace.Adjoint
public import Mathlib.Topology.Algebra.InfiniteSum.Real

/-! Testing against finite sections of the adjoint bounds the sum of
the squared column norms. This gives compactness before any use of
the Schmidt expansion. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten

section Tests
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {A : E →L[ℂ] E}

theorem scaled_tests (ha : Heat.TraceClass A) (r : ℝ) (hr : 0 < r) :
    ∃ C : ℝ, ∀ (ι : Type) [Fintype ι] (x : ι → E) (v : ι → E →L[ℂ] ℂ),
    ‖∑ i, (v i).smulRight (x i)‖ ≤ r → ‖∑ i, v i (A (x i))‖ ≤ C := by
  obtain ⟨C,b⟩ := ha
  refine ⟨C*r,?_⟩
  intro ι _ x v h
  let e := (Fintype.equivFin ι).symm
  let z : ℂ := ↑(r⁻¹)
  have p : ‖z‖ = r⁻¹ := by
    rw [show z = ↑(r⁻¹) from rfl,Complex.norm_real,Real.norm_of_nonneg (by positivity)]
  have m : (∑ i, (z • v (e i)).smulRight (x (e i))) =
      z • ∑ i, (v i).smulRight (x i) := by
    rw [← e.sum_comp (fun i => (v i).smulRight (x i)),Finset.smul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    ext1 y
    simp only [ContinuousLinearMap.smulRight_apply,smul_apply,
      smul_eq_mul,mul_smul]
  have g := b _ (x ∘ e) (fun i => z • v (e i)) (by
    simp only [Function.comp_apply,m,norm_smul,p]
    exact (inv_mul_le_iff₀ hr).mpr (by rwa [mul_one]))
  simp only [Function.comp_apply,smul_apply,← Finset.smul_sum] at g
  rw [e.sum_comp (fun i => v i (A (x i))),norm_smul,p,inv_mul_le_iff₀ hr,mul_comm r] at g
  exact g

end Tests

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  {A : E →L[ℂ] E}

theorem square_columns (ha : Heat.TraceClass A) {ι : Type} (e : HilbertBasis ι ℂ E) :
    Summable fun i => ‖A (e i)‖ ^ 2 := by
  obtain ⟨C,b⟩ := scaled_tests ha (‖A‖+1) (by positivity)
  apply summable_of_sum_le (c := C) (fun _ => sq_nonneg _)
  intro s
  have h := b s (fun i => e i) (fun i => innerSL ℂ (A (e i))) (by
    apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
    intro y
    simp only [sum_apply,ContinuousLinearMap.smulRight_apply,innerSL_apply_apply,
      ← ContinuousLinearMap.adjoint_inner_right]
    refine (Feature.proj_norm e s (ContinuousLinearMap.adjoint A y)).trans ?_
    refine ((ContinuousLinearMap.adjoint A).le_opNorm y).trans ?_
    rw [LinearIsometryEquiv.norm_map]
    exact mul_le_mul_of_nonneg_right (le_add_of_nonneg_right zero_le_one) (norm_nonneg y))
  have q := (RCLike.re_le_norm _).trans h
  simp only [innerSL_apply_apply,map_sum,inner_self_eq_norm_sq] at q
  rw [← s.sum_coe_sort (fun i => ‖A (e i)‖ ^ 2)]
  exact q

theorem compact (ha : Heat.TraceClass A) : IsCompactOperator A := by
  obtain ⟨_,e,_⟩ := exists_hilbertBasis ℂ E
  exact ContinuousLinearMap.isCompactOperator_of_hilbertSchmidtEnergy_ne_top
    ((A.hilbertSchmidtEnergy_ne_top_iff_summable e).mpr (square_columns ha e))

end Toda.Schatten
