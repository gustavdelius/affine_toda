module

public import TodaDet.OdeFeature
public import TodaNet.PairBase
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Bundle the causal features over the physical channels.
A bounded continuous amplitude gives a bounded continuous vector field. -/
@[expose] public section
noncomputable section
namespace Toda.Feature
open MeasureTheory Toda.CyclicLimit

abbrev Space (h : ℕ) := PiLp 2 (fun _ : Particle h => Lp ℂ 2 (volume : Measure ℝ))

variable {h : ℕ} {k : Particle h → ℂ} {A : Particle h → ℝ × Fin h → ℂ}

def bundle (k : Particle h → ℂ) (hk : ∀ i, 0 < (k i).re)
    (A : Particle h → ℝ × Fin h → ℂ) (s : ℝ × Fin h) : Space h :=
  WithLp.toLp 2 (fun i => A i s • vec (k i) (hk i) s.1)

theorem bundle_cont (hk : ∀ i, 0 < (k i).re) (c : ∀ i, Continuous (A i)) :
    Continuous (bundle k hk A) := by
  have v : Continuous (fun s : ℝ × Fin h => fun i => A i s • vec (k i) (hk i) s.1) :=
    continuous_pi fun i => (c i).smul ((continuous_vec (hk i)).comp continuous_fst)
  exact (PiLp.continuous_toLp 2 _).comp v

variable [NeZero h]

theorem bundle_bound (hk : ∀ i, 0 < (k i).re) {B : ℝ} (b : ∀ i s, ‖A i s‖ ≤ B) :
    ∃ D : ℝ, ∀ s, ‖bundle k hk A s‖ ≤ D := by
  refine ⟨Real.sqrt (∑ i, (B * ‖vec (k i) (hk i) 0‖)^2),?_⟩
  intro s
  rw [PiLp.norm_eq_of_L2]
  apply Real.sqrt_le_sqrt
  refine Finset.sum_le_sum fun i _ => ?_
  apply pow_le_pow_left₀ (norm_nonneg _)
  rw [bundle,PiLp.toLp_apply,norm_smul,norm_eq (hk i) s.1]
  exact mul_le_mul_of_nonneg_right (b i s) (norm_nonneg _)

end Toda.Feature
