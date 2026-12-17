module

public import TodaDet.SplitFinite
public import TodaContinuum.MinorEquation

/-! Bounds and quadrature for the discretized convolution. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

variable {α C : Type*} [Fintype C] [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ]
    {L : α → α → ℂ} {Y : α → C → ℂ} {Q : C → α → ℂ}
    {B D : ℝ}

omit [Fintype C] in
theorem conv_bound {n : ℕ} (x : Fin n → α) {l : α → Fin n} (hl : Measurable l)
    {f g : α → ℂ} (p : 0 ≤ D) (a : ∀ t, ‖f t‖ ≤ D) (b : ∀ t, ‖g t‖ ≤ B) :
    ‖conv x (cell μ l) f g‖ ≤ μ.real Set.univ * (D * B) := by
  calc
    _ ≤ ∑ i, cell μ l i * (D * B) := by
      refine norm_sum_le_of_le _ fun i _ => ?_
      rw [norm_mul,norm_mul,Complex.norm_real,Real.norm_of_nonneg (cell_nn _ _ _)]
      exact mul_le_mul_of_nonneg_left (mul_le_mul (a _) (b _) (norm_nonneg _) p) (cell_nn _ _ _)
    _ = _ := by rw [← Finset.sum_mul,mass hl]

theorem modified_bound {n : ℕ} (x : Fin n → α) {l : α → Fin n} (hl : Measurable l)
    (d : 0 ≤ D) (bl : ∀ s t, ‖L s t‖ ≤ D)
    (p : 0 ≤ B) (by₀ : ∀ t c, ‖Y t c‖ ≤ B) (bq : ∀ c t, ‖Q c t‖ ≤ B)
    (s t : α) :
    ‖modified L Y Q x (cell μ l) s t‖ ≤
      D + ∑ _ : C, (B + μ.real Set.univ * (D * B)) * B := by
  refine (norm_add_le _ _).trans (add_le_add (bl _ _) (norm_sum_le_of_le _ ?_))
  intro c _
  rw [norm_mul]
  have z := conv_bound (μ := μ) x hl d (bl s) (g := fun v => Y v c) (fun v => by₀ v c)
  exact mul_le_mul ((norm_add_le _ _).trans (add_le_add (by₀ s c) z)) (bq c t)
    (norm_nonneg _) (add_nonneg p (mul_nonneg measureReal_nonneg (mul_nonneg d p)))

variable {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {l : ∀ n, α → Fin (N n)}

omit [Fintype C] in
theorem conv_limit (hl : ∀ n, Measurable (l n))
    {f : ℕ → α → ℂ} {g q : α → ℂ}
    (a : ∀ n t, ‖f n t‖ ≤ D) (b : ∀ t, ‖g t‖ ≤ B) (p : 0 ≤ D)
    (u : ∀ t, Tendsto (fun n => f n (x n (l n t))) atTop (𝓝 (q t)))
    (v : ∀ t, Tendsto (fun n => g (x n (l n t))) atTop (𝓝 (g t))) :
    Tendsto (fun n => conv (x n) (cell μ (l n)) (f n) g) atTop
      (𝓝 (∫ t, q t * g t ∂μ)) := by
  let F (n : ℕ) (i : Fin (N n)) := f n (x n i) * g (x n i)
  have c : Tendsto (fun n => ∫ t, F n (l n t) ∂μ) atTop (𝓝 (∫ t, q t * g t ∂μ)) := by
    refine tendsto_integral_of_dominated_convergence (fun _ => D * B)
      ?_ (integrable_const _) ?_ ?_
    · exact fun n => ((measurable_of_finite (F n)).comp (hl n)).aestronglyMeasurable
    · intro n
      refine Eventually.of_forall fun t => ?_
      unfold F
      rw [norm_mul]
      exact mul_le_mul (a n _) (b _) (norm_nonneg _) p
    · exact Eventually.of_forall fun t => (u t).mul (v t)
  apply c.congr'
  filter_upwards with n
  exact Minor.integral_mesh (hl n) (F n)

end Toda.SplitDet
