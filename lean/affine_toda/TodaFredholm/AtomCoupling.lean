module

public import TodaFredholm.AtomEntire
public import TodaFredholm.AtomUnit
public import Mathlib.Analysis.Analytic.IsolatedZeros

/-! The determinant of I + zA is entire and equals one at zero.
In any punctured small neighbourhood the operators are invertible. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology MeasureTheory InnerProductSpace Toda.Det
open scoped _root_.Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E] {A : E →L[ℂ] E}

theorem coupling_entire (h : Summable A.singularValue) :
    AnalyticOnNhd ℂ (fun z : ℂ => detOneAdd (z • A)) Set.univ := by
  obtain ⟨ι,u,v,ct,ne,s,t,_⟩ := controlled_expansion h
  let _ : TopologicalSpace ι := ⊥
  have : DiscreteTopology ι := ⟨rfl⟩
  let _ : MeasurableSpace ι := borel ι
  have : BorelSpace ι := ⟨rfl⟩
  obtain ⟨μ,fin,int⟩ := NuclearDet.atomic (fun i => mul_nonneg (norm_nonneg (u i))
    (norm_nonneg (v i))) s
  let e := (exists_hilbertBasis ℂ E).choose_spec.choose
  have := basis_countable e
  let K := fun i j => inner ℂ (direction (v i)) (direction (u j))
  have k (i j) : ‖K i j‖ ≤ 1 := small _ _ (direction_bound _) (direction_bound _)
  have eq (z : ℂ) : detOneAdd (z • A) = Fredholm.det μ (fun i j => z * K i j) := by
    let U := fun i => z • direction (u i)
    have d : 1 ≤ 1 + ‖z‖ := le_add_of_nonneg_right (norm_nonneg _)
    have a (i) : ‖U i‖ ≤ 1 + ‖z‖ := by
      rw [show U i = z • direction (u i) from rfl,norm_smul]
      exact (mul_le_of_le_one_right (norm_nonneg _) (direction_bound _)).trans
        (le_add_of_nonneg_left zero_le_one)
    have c (x y : E) : HasSum (fun i => (↑(‖u i‖ * ‖v i‖) : ℂ) *
        (inner ℂ x (U i) * inner ℂ (direction (v i)) y)) (inner ℂ x ((z • A) y)) := by
      rw [smul_apply,inner_smul_right]
      refine ((entry t x y).mul_left z).congr_fun fun i => ?_
      unfold U
      rw [inner_smul_right]
      ring
    have l := moving int d (u := fun _ => U) (r := U) (v := fun i => direction (v i))
      (T := fun _ => z • A) (fun _ => a) (fun _ => direction_bound _)
      (fun _ => tendsto_const_nhds) (fun _ => c) e
    simpa only [U,K,inner_smul_right,detOneAdd] using l.limUnder_eq
  simp_rw [eq]
  exact kernel_entire μ k

theorem coupling_discrete (h : Summable A.singularValue) (z : ℂ) :
    ∀ᶠ w in 𝓝[≠] z, IsUnit (1 + w • A) := by
  have d := coupling_entire h
  rcases (d z (Set.mem_univ _)).eventually_eq_zero_or_eventually_ne_zero with p|p
  · have t := d.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_univ
      (Set.mem_univ z) p (Set.mem_univ 0)
    simp [det_zero] at t
  filter_upwards [p] with w hw
  have m : Summable (w • A).singularValue := by
    apply (w • A).nuclearENorm_ne_top_iff_summable.mp
    rw [ContinuousLinearMap.nuclearENorm_smul]
    exact ENNReal.mul_ne_top eNorm_ne_top (A.nuclearENorm_ne_top_iff_summable.mpr h)
  exact (det_unit m).mp hw

end Toda.Fred
