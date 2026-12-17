module

public import TodaFredholm.Atom
public import TodaFredholm.First

/-! The atomic kernel has norm at most one and its mass is controlled by the nuclear
norm. Integration on the diagonal recovers the ordinary Hilbert trace. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology MeasureTheory InnerProductSpace
open scoped _root_.Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E]

theorem det_bound : ∃ C : ℝ, 0 ≤ C ∧ ∀ A : E →L[ℂ] E, A.nuclearENorm ≠ ⊤ →
    A.nuclearENorm.toReal < 1 →
    ‖Det.detOneAdd A - 1 - Schatten.trace A‖ ≤ C * A.nuclearENorm.toReal ^ 2 := by
  obtain ⟨C,hC,b⟩ := first_bound
  refine ⟨C,hC,fun A ha small => ?_⟩
  have h := A.nuclearENorm_ne_top_iff_summable.mp ha
  obtain ⟨ι,u,v,ct,ne,s,t,r⟩ := controlled_expansion h
  let _ : TopologicalSpace ι := ⊥
  have : DiscreteTopology ι := ⟨rfl⟩
  let _ : MeasurableSpace ι := borel ι
  have : BorelSpace ι := ⟨rfl⟩
  obtain ⟨μ,fin,int⟩ := NuclearDet.atomic (fun i => mul_nonneg (norm_nonneg (u i))
    (norm_nonneg (v i))) s
  have m : μ.real Set.univ ≤ A.nuclearENorm.toReal := by
    have a := int (fun _ => 1) ⟨1,fun _ => norm_one.le⟩
    simp only [mul_one,integral_const,Complex.real_smul] at a
    exact (Complex.hasSum_ofReal.mp a).tsum_eq.symm.le.trans r
  let K := fun i j => inner ℂ (Det.direction (v i)) (Det.direction (u j))
  have k (i j) : ‖K i j‖ ≤ 1 := Det.small _ _ (Det.direction_bound _) (Det.direction_bound _)
  have tr : Schatten.trace A = ∫ i, K i i ∂μ := by
    rw [trace_expansion h s t]
    have e (i) : (↑(‖u i‖ * ‖v i‖) : ℂ) * K i i = inner ℂ (v i) (u i) := by
      unfold K
      rw [Complex.ofReal_mul,mul_assoc,Det.row,Det.col]
    have a := int (fun i => K i i) ⟨1,fun i => k i i⟩
    simp only [e] at a
    exact a.tsum_eq
  rw [tr,atomic_det s t int]
  exact (b ι μ K k (m.trans small.le)).trans
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ measureReal_nonneg m 2) hC)

end Toda.Fred
