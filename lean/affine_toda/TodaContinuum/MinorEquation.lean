module

public import TodaContinuum.MinorRatioLimit

/-! The first Fredholm resolvent identity on the continuum, directly
from the mesh equations. Only the continuum determinant is assumed nonzero. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
    {μ : Measure α} [IsFiniteMeasure μ]
    {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

omit [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α] in
theorem integral_mesh {m : ℕ} {l : α → Fin m} (hl : Measurable l) (f : Fin m → ℂ) :
    (∫ y, f (l y) ∂μ) = ∑ i, (cell μ l i : ℂ) * f i := by
  have I : Integrable f (μ.map l) := Integrable.of_finite
  rw [← integral_map hl.aemeasurable I.aestronglyMeasurable, integral_fintype I]
  simp [cell,measureReal_def,Measure.map_apply hl,Complex.real_smul]

theorem equation (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : Continuous (Function.uncurry K)) (hd : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D)
    (nz : det μ K ≠ 0) (a t : α) :
    resolvent μ K a t + ∫ y, K a y * resolvent μ K y t ∂μ = K a t := by
  let w := fun n => cell μ (label n)
  let f := fun n (i : Fin (N n)) => K a (x n i) * ratio K (x n) (w n) (x n i) t
  have d : Tendsto (fun n => (matrix K (x n) (w n)).det) atTop (𝓝 (det μ K)) :=
    (estimates hl hx c hd (fun n i j => b (x n i) (x n j))).2
  obtain ⟨G,hG⟩ := ratio_bound hl hd b d nz
  have lim : Tendsto (fun n => ∫ y, f n (label n y) ∂μ) atTop
      (𝓝 (∫ y, K a y * resolvent μ K y t ∂μ)) := by
    refine tendsto_integral_filter_of_dominated_convergence
      (fun _ => D * G) ?_ ?_ (integrable_const _) ?_
    · exact Eventually.of_forall fun n =>
        ((measurable_of_finite (f n)).comp (hl n)).aestronglyMeasurable
    · filter_upwards [hG] with n hn
      refine Eventually.of_forall fun y => ?_
      unfold f
      rw [norm_mul]
      exact mul_le_mul (b _ _) (hn _ _) (norm_nonneg _) hd
    · filter_upwards [hx] with y hy
      exact ((c.tendsto (a,y)).comp (tendsto_const_nhds.prodMk_nhds hy)).mul
        (ratio_limit hl hx c hd b nz hy tendsto_const_nhds)
  have eq := (ratio_limit (a := a) (t := t) hl hx c hd b nz
    tendsto_const_nhds tendsto_const_nhds).add lim
  apply tendsto_nhds_unique eq
  apply tendsto_const_nhds.congr'
  filter_upwards [d.eventually_ne nz] with n hn
  rw [integral_mesh (hl n) (f n),← finite_eq K (x n) (w n) hn a t]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  unfold f w
  ring

end Toda.Minor
