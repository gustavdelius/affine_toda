module

public import TodaContinuum.Series

/-! Convergence of Nyström determinants with arbitrary nonnegative cell
weights. The limit is the absolutely convergent series of product integrals. -/
@[expose] public section
noncomputable section
namespace Toda.Fredholm
open Filter Topology MeasureTheory Toda.Pais
variable {α : Type*} [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α]
  [SecondCountableTopology α] {μ : Measure α} [IsFiniteMeasure μ]
  {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}
  {K : α → α → ℂ} {D : ℝ}

theorem estimates (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : Continuous (Function.uncurry K)) (hd : 0 ≤ D)
    (b : ∀ n i j, ‖K (x n i) (x n j)‖ ≤ D) :
    Summable (fun k => ‖term μ K k‖) ∧ Tendsto (fun n =>
      (1 + Minor.weighted (sample K (x n)) (cell μ (label n))).det) atTop (𝓝 (det μ K)) := by
  let M := μ.real Set.univ
  have hm : 0 ≤ M := measureReal_nonneg
  have s := majorant (mul_nonneg hd hm)
  have bd (n k) :
      ‖minors (Minor.weighted (sample K (x n)) (cell μ (label n))) k‖ ≤
        (Real.sqrt k)^k * (D*M)^k / k.factorial :=
    Minor.bound _ _ hm hd (cell_nn μ _) (mass (hl n)).le (b n) k
  have lim := order_limit hl hx c hd b
  constructor
  · exact Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k =>
      le_of_tendsto (lim k).norm (Eventually.of_forall fun n => bd n k)) s
  · have t := tendsto_tsum_of_dominated_convergence
      (f := fun n => minors (Minor.weighted (sample K (x n)) (cell μ (label n))))
      s lim (Eventually.of_forall bd)
    apply t.congr'
    filter_upwards with n
    simpa using (series (Minor.weighted (sample K (x n)) (cell μ (label n))) 1).symm

end Toda.Fredholm
