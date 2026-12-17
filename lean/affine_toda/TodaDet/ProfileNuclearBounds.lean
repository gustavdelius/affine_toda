module

public import TodaContinuum.MinorOperator
public import Mathlib.MeasureTheory.Function.LpSpace.InfiniteSum
public import Mathlib.Topology.Algebra.InfiniteSum.Real

/-! Pointwise square bounds give summable squared L² norms. -/
@[expose] public section
noncomputable section
namespace Toda.NuclearDet
open Filter Topology MeasureTheory Complex
open scoped ComplexConjugate
variable {α ι : Type*} {p q : ι → α → ℂ} {K : α → α → ℂ} {B : ℝ}

theorem partialBound
    (bp : ∀ x, Summable (fun i => ‖p i x‖^2) ∧ ∑' i, ‖p i x‖^2 ≤ B)
    (s : Finset ι) (x : α) : ∑ i ∈ s, ‖p i x‖^2 ≤ B :=
  ((bp x).1.sum_le_tsum s (fun _ _ => sq_nonneg _)).trans (bp x).2

theorem productBound (r s : ℝ) : r*s ≤ r^2 + s^2 := by
  nlinarith [sq_nonneg (r-s),sq_nonneg r,sq_nonneg s]

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
  {μ : Measure α} [IsFiniteMeasure μ]

omit [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α] [IsFiniteMeasure μ] in
theorem square (u : Lp ℂ 2 μ) {g : α → ℂ} (h : u =ᵐ[μ] g) :
    ‖u‖^2 = ∫ x, ‖g x‖^2 ∂μ := by
  apply ofReal_injective
  rw [ofReal_pow,← integral_complex_ofReal]
  refine (inner_self_eq_norm_sq_to_K (𝕜 := ℂ) u).symm.trans ?_
  rw [MeasureTheory.L2.inner_def]
  apply integral_congr_ae
  filter_upwards [h] with x hx
  rw [hx,ofReal_pow]
  exact inner_self_eq_norm_sq_to_K (𝕜 := ℂ) (g x)

omit [SecondCountableTopology α] in
theorem lift (μ : Measure α) [IsFiniteMeasure μ]
    (cp : ∀ i, Continuous (p i))
    (bp : ∀ x, Summable (fun i => ‖p i x‖^2) ∧ ∑' i, ‖p i x‖^2 ≤ B) :
    ∃ u : ι → Lp ℂ 2 μ, (∀ i, u i =ᵐ[μ] p i) ∧ Summable (fun i => ‖u i‖^2) := by
  have mem (i) : MemLp (p i) 2 μ := by
    refine MemLp.of_bound (cp i).aestronglyMeasurable (Real.sqrt B)
      (Eventually.of_forall fun x => Real.le_sqrt_of_sq_le ?_)
    simpa using partialBound bp {i} x
  have int (i) : Integrable (fun x => ‖p i x‖^2) μ :=
    (mem i).norm.integrable_sq
  let u := fun i => (mem i).toLp _
  have eq (i) : u i =ᵐ[μ] p i := (mem i).coeFn_toLp
  refine ⟨u,eq,summable_of_sum_le (c := ∫ _ : α, B ∂μ) (fun i => sq_nonneg _) ?_⟩
  intro s
  simp_rw [fun i => square (u i) (eq i)]
  rw [← integral_finsetSum _ (fun i _ => int i)]
  exact integral_mono (integrable_finsetSum _ (fun i _ => int i)) (integrable_const _)
    (partialBound bp s)

end Toda.NuclearDet
