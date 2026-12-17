module

public import TodaDet.Inputs

/-! Integrate a separated row against the incident column. The weighted
product measure inserts precisely the physical source in the ODE. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

variable (H : Inputs m a ξ z R k)
include H

theorem Inputs.integral (b c : Particle h) {v w : ℝ → ℂ}
    (hv : BC v) (eq : ∀ x, v x = w x * j (particleMass m a) R x) :
    Integrable (fun x => w x * f m a ξ z b c x) ∧
    (∫ t, v t.1 * first m a ξ t.1 b t.2 * Y m a ξ z R t c ∂aux h (particleMass m a)) =
      ∫ x, w x * f m a ξ z b c x := by
  have bc : BC (fun t : Site h => v t.1 * first m a ξ t.1 b t.2 * Y m a ξ z R t c) :=
    ((hv.comp continuous_fst).mul (U₁ H.hm H.ha H.reg b)).mul (H.column c)
  have e : (fun x => w x * f m a ξ z b c x) = fun x =>
      (Physical.density (particleMass m a/2) x : ℂ) *
        ∑ i, v x * first m a ξ x b i * Y m a ξ z R (x,i) c := by
    funext x
    simp only [f,Y,Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [eq,densities (particleMass m a),ofReal_mul,← cancel _ R]
    ring
  rw [e]
  exact transfer H.mass bc

theorem Inputs.force (b c : Particle h) :
    Integrable (fun x : ℝ => exp (-(k b:ℂ)*x) * f m a ξ z b c x) :=
  (H.integral b c (w := fun x : ℝ => exp (-(k b:ℂ)*x))
    (back_bound (H.close b)) (fun _ => mul_comm _ _)).1

theorem Inputs.moment (b c : Particle h) :
    (∫ t, Q m a ξ R k b t * Y m a ξ z R t c ∂aux h (particleMass m a)) =
      ∫ x : ℝ, exp (-(k b:ℂ)*x) / (2*(k b:ℂ)) * f m a ξ z b c x := by
  have p : BC (fun x => back (particleMass m a) R (k b) x / (2*(k b:ℂ))) := by
    simp only [div_eq_mul_inv]
    exact (back_bound (H.close b)).mul (BC.const _)
  exact (H.integral b c (w := fun x : ℝ => exp (-(k b:ℂ)*x)/(2*(k b:ℂ))) p
    (by intro x; unfold back; ring)).2

theorem Inputs.lower (b c : Particle h) (x : ℝ) :
    (∫ t, tri (particleMass m a) R (k b) x t.1 * first m a ξ t.1 b t.2 * Y m a ξ z R t c
      ∂aux h (particleMass m a)) =
      g (particleMass m a) R x * ∫ t : ℝ, (Pais.green (k b) x t -
        exp ((k b:ℂ)*x) * (exp (-(k b:ℂ)*t)/(2*(k b:ℂ)))) * f m a ξ z b c t := by
  have p : BC (tri (particleMass m a) R (k b) x) :=
    (tri_bound (H.close b) (H.pos b)).comp (g := fun t : ℝ => (x,t)) (by fun_prop)
  rw [← integral_const_mul]
  simp_rw [← mul_assoc]
  exact (H.integral b c (w := fun t : ℝ => g (particleMass m a) R x * (Pais.green (k b) x t -
    exp ((k b:ℂ)*x) * (exp (-(k b:ℂ)*t)/(2*(k b:ℂ))))) p (fun _ => rfl)).2

end Toda.Det
