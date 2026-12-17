module

public import TodaContinuum.Integral
public import TodaContinuum.MinorBound
public import Mathlib.Topology.Instances.Matrix

/-! Fredholm series for bounded continuous kernels on finite measures.
There is no compact-support or uniform cell-size assumption here. -/
@[expose] public section
noncomputable section
namespace Toda.Fredholm
open Filter Topology MeasureTheory Toda.Green Toda.Pais
variable {α : Type*} [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

def sample (K : α → α → ℂ) {n : ℕ} (s : Fin n → α) :=
  Matrix.of fun i j => K (s i) (s j)

def integrand (K : α → α → ℂ) {k : ℕ} (y : Fin k → α) := (sample K y).det

def term (μ : Measure α) (K : α → α → ℂ) (k : ℕ) :=
  (∫ y, integrand K y ∂product μ k) / k.factorial

def det (μ : Measure α) (K : α → α → ℂ) := ∑' k, term μ K k

variable {K : α → α → ℂ} {D : ℝ}

omit [MeasurableSpace α] in
theorem continuous_integrand [TopologicalSpace α] (c : Continuous (Function.uncurry K)) (k : ℕ) :
    Continuous (fun y : Fin k → α => integrand K y) := by
  have b : Continuous (fun y : Fin k → α => sample K y) :=
    continuous_matrix fun i j => c.comp (show Continuous (fun y : Fin k → α => (y i, y j)) from
      (continuous_apply i).prodMk (continuous_apply j))
  exact b.matrix_det

theorem discrete (K : α → α → ℂ) {n : ℕ} (s : Fin n → α) {l : α → Fin n}
    (hl : Measurable l) (k : ℕ) :
    minors (Minor.weighted (sample K s) (cell μ l)) k =
      (∫ y, integrand K (fun i => s (l (y i))) ∂product μ k) / k.factorial := by
  rw [Minor.weighted_sum,tuple hl (fun f : Fin k → Fin n => integrand K (fun i => s (f i)))]
  rfl

theorem order_limit [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α] (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : Continuous (Function.uncurry K)) (hd : 0 ≤ D)
    (b : ∀ n i j, ‖K (x n i) (x n j)‖ ≤ D) (k : ℕ) :
    Tendsto (fun n => minors (Minor.weighted (sample K (x n)) (cell μ (label n))) k)
      atTop (𝓝 (term μ K k)) := by
  simp_rw [discrete K _ (hl _)]
  apply Tendsto.div_const
  refine tendsto_integral_of_dominated_convergence (fun _ => (Real.sqrt k)^k * D^k)
    ?_ (integrable_const _) ?_ ?_
  · intro n
    apply ((continuous_integrand c k).measurable.comp ?_).aestronglyMeasurable
    exact Measurable.of_eval fun i =>
      (measurable_of_finite (x n)).comp ((hl n).comp (measurable_pi_apply i))
  · intro n
    exact Eventually.of_forall fun y => hadamard _ hd (fun i j => b n (label n (y i)) (label n (y j)))
  · filter_upwards [tuple_ae k hx] with y hy
    exact ((continuous_integrand c k).tendsto y).comp hy

end Toda.Fredholm
