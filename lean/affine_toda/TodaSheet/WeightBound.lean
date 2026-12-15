module

public import TodaSheet.WeightBase

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

theorem mass (g : Aux m a) (j : Fin h) :
    Integrable (fun x => Physical.density (particleMass m a) x * ‖g (x,j)‖^2) ∧
    (∫ x, Physical.density (particleMass m a) x * ‖g (x,j)‖^2) ≤ ‖g‖^2 := by
  have p := (column g j).norm.integrable_sq
  have q := column_bound g j
  rw [Physical.μ,integrable_withDensity_iff_integrable_smul' (Physical.measurable_density _)
    (Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)] at p
  rw [Physical.μ,integral_withDensity_eq_integral_toReal_smul (Physical.measurable_density _)
    (Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)] at q
  simpa only [ENNReal.toReal_ofReal (Physical.density_pos _ _).le,smul_eq_mul] using And.intro p q

variable {C : ℝ} {D : ℝ → ℂ}

theorem bound (d : 0 < particleMass m a) (c : Continuous D)
    (b : ∀ x, ‖D x‖ ≤ C * Physical.density (particleMass m a) x)
    (g : Aux m a) (j : Fin h) :
    MemLp (fun x => D x * g (x,j)) 2 volume ∧
      (∫ x, ‖D x * g (x,j)‖^2) ≤ C^2 * ‖g‖^2 := by
  have e (x) : ‖D x * g (x,j)‖^2 ≤ C^2 *
      (Physical.density (particleMass m a) x * ‖g (x,j)‖^2) := by
    rw [norm_mul,mul_pow,← mul_assoc]
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    refine (pow_le_pow_left₀ (norm_nonneg _) (b x) 2).trans ?_
    rw [mul_pow,sq (Physical.density _ _)]
    exact mul_le_mul_of_nonneg_left
      (mul_le_of_le_one_right (Physical.density_pos _ _).le (decay d x)) (sq_nonneg _)
  have s : AEStronglyMeasurable (fun x => D x * g (x,j)) volume :=
    c.aestronglyMeasurable.mul ((Lp.stronglyMeasurable g).comp_measurable
      measurable_prodMk_right).aestronglyMeasurable
  obtain ⟨p,q⟩ := mass g j
  have i := p.const_mul (C^2)
  have u : Integrable (fun x => ‖D x * g (x,j)‖^2) :=
    i.mono_nonneg (s.norm.pow 2) (Eventually.of_forall fun _ => sq_nonneg _)
      (Eventually.of_forall e)
  refine ⟨(memLp_two_iff_integrable_sq_norm s).mpr u,(integral_mono u i e).trans ?_⟩
  rw [integral_const_mul]
  exact mul_le_mul_of_nonneg_left q (sq_nonneg _)

end Toda.Weight
