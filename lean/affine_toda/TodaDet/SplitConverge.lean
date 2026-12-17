module

public import TodaContinuum.Converge

/-! A quadrature limit with a varying kernel. Only its sampled entries
need to converge, along the same quantization of both arguments. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

open Toda.Pais
variable {α : Type*} [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ]
  {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}
  {K : α → α → ℂ} {G : ℕ → α → α → ℂ} {D : ℝ}

theorem order_limit (hl : ∀ n, Measurable (label n))
    (c : ∀ s t, Tendsto (fun n => G n (x n (label n s)) (x n (label n t))) atTop (𝓝 (K s t)))
    (hd : 0 ≤ D) (b : ∀ n i j, ‖G n (x n i) (x n j)‖ ≤ D) (k : ℕ) :
    Tendsto (fun n => minors (Minor.weighted (sample (G n) (x n)) (cell μ (label n))) k)
      atTop (𝓝 (term μ K k)) := by
  simp_rw [discrete _ _ (hl _)]
  unfold term
  apply Tendsto.div_const
  refine tendsto_integral_of_dominated_convergence (fun _ => (Real.sqrt k)^k * D^k)
    ?_ (integrable_const _) ?_ ?_
  · intro n
    have m : Measurable (fun y : Fin k → α => fun i => label n (y i)) :=
      Measurable.of_eval fun i => (hl n).comp (measurable_pi_apply i)
    let g := fun f : Fin k → Fin (N n) => integrand (G n) (fun i => x n (f i))
    exact ((measurable_of_finite g).comp m).aestronglyMeasurable
  · intro n
    exact Eventually.of_forall fun y => hadamard _ hd (fun i j => b n (label n (y i)) (label n (y j)))
  · refine Eventually.of_forall fun y => ?_
    have h : Tendsto (fun n => sample (G n) (fun i => x n (label n (y i)))) atTop
        (𝓝 (sample K y)) :=
      tendsto_pi_nhds.mpr fun i => tendsto_pi_nhds.mpr fun j => c (y i) (y j)
    have d : Continuous (fun A : Matrix (Fin k) (Fin k) ℂ => A.det) := continuous_id.matrix_det
    exact (d.tendsto _).comp h

theorem varying (hl : ∀ n, Measurable (label n))
    (c : ∀ s t, Tendsto (fun n => G n (x n (label n s)) (x n (label n t))) atTop (𝓝 (K s t)))
    (hd : 0 ≤ D) (b : ∀ n i j, ‖G n (x n i) (x n j)‖ ≤ D) :
    Tendsto (fun n => (1 + Minor.weighted (sample (G n) (x n)) (cell μ (label n))).det)
      atTop (𝓝 (Fredholm.det μ K)) := by
  let M := μ.real Set.univ
  have hm : 0 ≤ M := measureReal_nonneg
  have bd (n k) :
      ‖minors (Minor.weighted (sample (G n) (x n)) (cell μ (label n))) k‖ ≤
        (Real.sqrt k)^k * (D*M)^k / k.factorial :=
    Minor.bound _ _ hm hd (cell_nn μ _) (mass (hl n)).le (b n) k
  have t := tendsto_tsum_of_dominated_convergence
    (f := fun n => minors (Minor.weighted (sample (G n) (x n)) (cell μ (label n))))
    (majorant (mul_nonneg hd hm)) (order_limit hl c hd b) (Eventually.of_forall bd)
  apply t.congr'
  filter_upwards with n
  simpa using (series (Minor.weighted (sample (G n) (x n)) (cell μ (label n))) 1).symm

end Toda.SplitDet
