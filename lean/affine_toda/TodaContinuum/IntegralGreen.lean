module

public import TodaContinuum.Converge
public import TodaContinuum.PhysicalMesh

/-! The determinant of the continuous Green kernel on a bounded interval.
No mesh or convergence hypothesis is needed in the existence statement. -/
@[expose] public section
noncomputable section
namespace Toda.Fredholm
open Filter Topology MeasureTheory Toda.Green Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

variable {C : Type*} [Fintype C] {A : ℝ} {κ : C → ℂ} {P Q : C → ℝ → ℂ}

def greenKernel (κ : C → ℂ) (P Q : C → ℝ → ℂ) (s t : ℝ) : ℂ :=
  ∑ c, P c s * green (κ c) s t * Q c t

theorem green_cont (κ : C → ℂ) (p : ∀ c, Continuous (P c)) (q : ∀ c, Continuous (Q c)) :
    Continuous (Function.uncurry (greenKernel κ P Q)) := by
  change Continuous (fun y : ℝ × ℝ => greenKernel κ P Q y.1 y.2)
  unfold greenKernel green
  fun_prop

theorem green_sample (κ : C → ℂ) (P Q : C → ℝ → ℂ) {n : ℕ}
    (s : Fin n → ℝ) (l : ℝ → Fin n) (μ : Measure ℝ) :
    sampled κ (grid P Q s (weight μ l)) =
      (1 + Minor.weighted (sample (greenKernel κ P Q) s) (cell μ l)).det := by
  have e : kernel κ s (Matrix.of fun i c => P c (s i))
      (Matrix.of fun c i => Q c (s i) * (weight μ l i:ℂ)) =
      Minor.weighted (sample (greenKernel κ P Q) s) (cell μ l) := by
    ext i j
    simp only [kernel,Minor.weighted,sample,greenKernel,Matrix.of_apply,cell,weight,
      Finset.sum_mul,mul_assoc]
  exact congrArg (fun T => ((1:Matrix (Fin n) (Fin n) ℂ) + T).det) e

theorem green_limit (κ : C → ℂ) (m : Mesh μ A x label) (p : ∀ c, Continuous (P c))
    (q : ∀ c, Continuous (Q c)) :
    Summable (fun k => ‖term μ (greenKernel κ P Q) k‖) ∧
    Tendsto (fun n => sampled κ (grid P Q (x n) (weight μ (label n))))
      atTop (𝓝 (det μ (greenKernel κ P Q))) := by
  have c := green_cont κ p q
  have h : IsCompact (Set.Icc (-A) A ×ˢ Set.Icc (-A) A) := isCompact_Icc.prod isCompact_Icc
  obtain ⟨D,b⟩ := h.exists_bound_of_continuousOn c.continuousOn
  simp_rw [green_sample]
  exact estimates m.meas m.converge c (abs_nonneg D) fun n i j =>
    (b (x n i,x n j) ⟨m.inside n i,m.inside n j⟩).trans (le_abs_self _)

omit [IsFiniteMeasure μ] in
theorem mesh_exists (h : -A ≤ A) (s : ∀ᵐ y ∂μ, y ∈ Set.Icc (-A) A) :
    ∃ (N : ℕ → ℕ) (x : ∀ n, Fin (N n) → ℝ) (l : ∀ n, ℝ → Fin (N n)), Mesh μ A x l := by
  obtain ⟨N,x,l,g,p,c⟩ := Physical.quantize (Set.nonempty_Icc.mpr h)
  exact ⟨N,x,l,g,p,s.mono c⟩

end Toda.Fredholm
