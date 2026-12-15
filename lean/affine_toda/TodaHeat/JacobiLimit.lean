module

public import TodaHeat.Jacobi

/-! The continuum Jacobi identity as integrals of the kernel derivative
and the first Fredholm minor. The grid disappears from both sides. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Toda.Fredholm Toda.Minor
open scoped Matrix.Norms.Elementwise
variable {α : Type*} {K J : α → α → ℂ} {F : ℂ → α → α → ℂ} {z : ℂ}

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
    {μ : Measure α} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → α} {l : ∀ n, α → Fin (N n)}

theorem jacobi (hl : ∀ n, Measurable (l n))
    (hx : ∀ y, Tendsto (fun n => x n (l n y)) atTop (𝓝 y))
    (k : Good (F z)) (j : Good J) (nz : det μ (F z) ≠ 0)
    (d : ∀ a b, HasDerivAt (fun w => F w a b) (J a b) z) :
    Tendsto (fun n =>
      let A := family F (x n) (cell μ (l n))
      ((A z)⁻¹ * deriv A z).trace) atTop
        (𝓝 ((∫ a, J a a ∂μ) - ∫ a, ∫ b, resolvent μ (F z) a b * J b a ∂μ ∂μ)) := by
  let w := fun n => cell μ (l n)
  let r := fun n => ratio (F z) (x n) (w n)
  let g := fun n (i j : Fin (N n)) => r n (x n i) (x n j) * J (x n j) (x n i)
  let f := fun n (p : α × α) => g n (l n p.1) (l n p.2)
  let H := fun p : α × α => resolvent μ (F z) p.1 p.2 * J p.2 p.1
  obtain ⟨D,hD,b⟩ := k.bound
  obtain ⟨C,hC,c⟩ := j.bound
  have he : ∀ᵐ y ∂μ, Tendsto (fun n => x n (l n y)) atTop (𝓝 y) :=
    Eventually.of_forall hx
  have t : Tendsto (fun n => (matrix (F z) (x n) (w n)).det) atTop (𝓝 (det μ (F z))) :=
    (estimates hl he k.cont hD (fun n i j => b (x n i) (x n j))).2
  obtain ⟨G,hG⟩ := ratio_bound hl hD b t nz
  have p : Tendsto (fun n => ∫ a, J (x n (l n a)) (x n (l n a)) ∂μ) atTop
      (𝓝 (∫ a, J a a ∂μ)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun _ => C)
      (Eventually.of_forall fun n => ((measurable_of_finite (fun i => J (x n i) (x n i))).comp
        (hl n)).aestronglyMeasurable)
      (Eventually.of_forall fun n => Eventually.of_forall fun a => c _ _)
      (integrable_const _) (Eventually.of_forall fun a => ?_)
    exact (j.cont.tendsto (a,a)).comp ((hx a).prodMk_nhds (hx a))
  have fm (n) : AEStronglyMeasurable (f n) (μ.prod μ) :=
    ((measurable_of_finite (Function.uncurry (g n))).comp
      (((hl n).comp measurable_fst).prodMk ((hl n).comp measurable_snd))).aestronglyMeasurable
  have fb : ∀ᶠ n in atTop, ∀ᵐ a ∂μ.prod μ, ‖f n a‖ ≤ G*C := by
    filter_upwards [hG] with n hn
    refine Eventually.of_forall fun a => ?_
    unfold f g r
    rw [norm_mul]
    exact mul_le_mul (hn _ _) (c _ _) (norm_nonneg _) ((norm_nonneg _).trans (hn a.1 a.2))
  have q : Tendsto (fun n => ∫ a, f n a ∂μ.prod μ) atTop
      (𝓝 (∫ a, H a ∂μ.prod μ)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun _ => G*C)
      (Eventually.of_forall fm) fb (integrable_const _) (Eventually.of_forall fun a => ?_)
    exact (ratio_limit hl he k.cont hD b nz (hx a.1) (hx a.2)).mul
      ((j.cont.tendsto (a.2,a.1)).comp ((hx a.2).prodMk_nhds (hx a.1)))
  obtain ⟨hc,B,_,hb⟩ := regular hl he k.cont hD b nz
  have hi : Integrable H (μ.prod μ) := by
    refine (integrable_const (B*C)).mono' (hc.mul (j.cont.comp continuous_swap)).aestronglyMeasurable
      (Eventually.of_forall fun a => ?_)
    unfold H
    rw [norm_mul]
    exact mul_le_mul (hb _ _) (c _ _) (norm_nonneg _) ((norm_nonneg _).trans (hb a.1 a.2))
  rw [integral_prod _ hi] at q
  refine (p.sub q).congr' ?_
  filter_upwards [t.eventually_ne nz,fb] with n hn fn
  have fi : Integrable (f n) (μ.prod μ) := (integrable_const (G*C)).mono' (fm n) fn
  dsimp only
  rw [integral_prod _ fi,family_deriv _ _ d]
  change _ = ((matrix (F z) (x n) (w n))⁻¹ * weighted (sample J (x n)) (w n)).trace
  rw [sample_trace _ _ J hn,integral_mesh (hl n) (fun i => J (x n i) (x n i)),
    integral_mesh (hl n) (fun i => ∫ b, g n i (l n b) ∂μ)]
  congr 1
  exact Finset.sum_congr rfl fun i _ => by rw [integral_mesh (hl n) (g n i)]

end Toda.Heat
