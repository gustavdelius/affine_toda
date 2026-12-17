module

public import TodaDet.Bounds
public import TodaContinuum.Limit

/-! Half of the exponential weight remains in the integration measure.
The other half will be split between row and column factors. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

abbrev Site (h : ℕ) := ℝ × Fin h

def aux (h : ℕ) (d : ℝ) := (Physical.μ (d/2)).prod (Measure.count : Measure (Fin h))

theorem aux_finite (h : ℕ) (p : 0 < d) : IsFiniteMeasure (aux h d) := by
  have := Physical.finite (half_pos p)
  unfold aux
  infer_instance

theorem densities (d x : ℝ) :
    Physical.density d x = Physical.density (d/2) x * Physical.density (d/2) x := by
  unfold Physical.density
  rw [← Real.exp_add]
  congr 1
  ring

omit [NeZero h] in
theorem weights (m : ℝ) (a : ZMod h) :
    CyclicLimit.measure m a = (aux h (particleMass m a)).withDensity
      (fun s => ENNReal.ofReal (Physical.density (particleMass m a/2) s.1)) := by
  have e (d : ℝ) : Physical.μ d = (Physical.μ (d/2)).withDensity
      (fun x => ENNReal.ofReal (Physical.density (d/2) x)) := by
    rw [Physical.μ,Physical.μ,← withDensity_mul volume (Physical.measurable_density _)
      (Physical.measurable_density _)]
    congr 1
    funext x
    rw [Pi.mul_apply,densities,ENNReal.ofReal_mul (Physical.density_pos _ _).le]
  rw [CyclicLimit.measure,e,prod_withDensity_left (Physical.measurable_density _)]
  rfl

omit [NeZero h] in
theorem transfer {F : Site h → ℂ} (p : 0 < d) (q : BC F) :
    Integrable (fun x : ℝ => (Physical.density (d/2) x : ℂ) * ∑ i, F (x,i)) ∧
    (∫ t, F t ∂aux h d) = ∫ x : ℝ, (Physical.density (d/2) x : ℂ) * ∑ i, F (x,i) := by
  have := aux_finite h p
  have := Physical.finite (half_pos p)
  have t : Integrable F ((Physical.μ (d/2)).prod Measure.count) :=
    q.integrable (μ := aux h d)
  have e : (fun x => ∫ i, F (x,i) ∂Measure.count) = fun x => ∑ i, F (x,i) := by
    funext x
    rw [integral_fintype Integrable.of_finite]
    simp [Measure.real]
  constructor
  · have s := t.integral_prod_left
    rw [e,Physical.μ,integrable_withDensity_iff_integrable_smul' (Physical.measurable_density _)
      (Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)] at s
    simpa only [ENNReal.toReal_ofReal (Physical.density_pos _ _).le,Complex.real_smul] using s
  · rw [aux,integral_prod _ t,e,Physical.integral]

end Toda.Det
