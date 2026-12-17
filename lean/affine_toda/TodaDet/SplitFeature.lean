module

public import TodaContinuum.Series

/-! Dominated convergence for the Fredholm series. The approximants
are continuous, but the limiting kernel needs only pointwise convergence. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

open Toda.Pais

variable {α ι : Type*} [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ]
    {B : ℝ} {K : α → α → ℂ}

theorem term_bound (hB : 0 ≤ B) (b : ∀ x y, ‖K x y‖ ≤ B) (k : ℕ) :
    ‖term μ K k‖ ≤ (Real.sqrt k)^k * (B * μ.real Set.univ)^k / k.factorial := by
  have h : ‖∫ x, integrand K x ∂product μ k‖ ≤
      (Real.sqrt k)^k * B^k * (product μ k).real Set.univ :=
    norm_integral_le_of_norm_le_const (Eventually.of_forall fun x =>
      hadamard _ hB (fun i j => b (x i) (x j)))
  have e : (product μ k).real Set.univ = (μ.real Set.univ)^k := by
    simp [measureReal_def, product, Measure.pi_univ, ENNReal.toReal_pow]
  rw [term,norm_div,Complex.norm_natCast,mul_pow,← mul_assoc,← e]
  exact div_le_div_of_nonneg_right h (by positivity)

variable [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
    {G : ι → α → α → ℂ} {l : Filter ι} [l.IsCountablyGenerated]

theorem det_limit (c : ∀ i, Continuous (Function.uncurry (G i)))
    (hB : 0 ≤ B) (b : ∀ i x y, ‖G i x y‖ ≤ B)
    (u : ∀ x y, Tendsto (fun i => G i x y) l (𝓝 (K x y))) :
    Tendsto (fun i => Fredholm.det μ (G i)) l (𝓝 (Fredholm.det μ K)) := by
  refine tendsto_tsum_of_dominated_convergence (f := fun i => term μ (G i))
    (g := term μ K) (majorant (mul_nonneg hB measureReal_nonneg)) ?_
    (Eventually.of_forall fun i => term_bound hB (b i))
  intro k
  unfold term
  apply Tendsto.div_const
  refine tendsto_integral_filter_of_dominated_convergence (fun _ => (Real.sqrt k)^k * B^k)
    (Eventually.of_forall fun i => (continuous_integrand (c i) k).aestronglyMeasurable)
    (Eventually.of_forall fun i => Eventually.of_forall fun x =>
      hadamard _ hB (fun a d => b i (x a) (x d))) (integrable_const _) ?_
  refine Eventually.of_forall fun x => ?_
  have v : Tendsto (fun i => sample (G i) x) l (𝓝 (sample K x)) :=
    tendsto_pi_nhds.mpr fun a => tendsto_pi_nhds.mpr fun d => u (x a) (x d)
  have t : Continuous (fun A : Matrix (Fin k) (Fin k) ℂ => A.det) := continuous_id.matrix_det
  exact (t.tendsto _).comp v

end Toda.SplitDet
