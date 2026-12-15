module

public import TodaDet.Moments
public import TodaDet.OdeFormula

/-! The incoming Fourier solutions give the Volterra columns and the
diagonal transmission matrix simultaneously. -/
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

theorem Inputs.equations (b c : Particle h) :
    (∀ x : ℝ, g (particleMass m a) R x * u m a ξ z b c x +
      (∫ t, tri (particleMass m a) R (k b) x t.1 * first m a ξ t.1 b t.2 * Y m a ξ z R t c
        ∂aux h (particleMass m a)) =
      front (particleMass m a) R (k b) x * (if b = c then 1 else 0)) ∧
    (if b = c then 1 else 0) + (∫ t, Q m a ξ R k b t * Y m a ξ z R t c
      ∂aux h (particleMass m a)) = (if b = c then Regular.X m a c.val z else 0) := by
  obtain ⟨v,du,dv⟩ := ProfileDet.ode H.hm H.ha H.reg H.rates H.away b c
  obtain ⟨l,r⟩ := ProfileDet.limits H.hm H.ha H.reg H.rates H.gap b c
  obtain ⟨t,w⟩ := OdeDet.formula (H.pos b) du dv (H.force b c) l r
  rw [H.moment]
  refine ⟨fun x => ?_,w⟩
  rw [H.lower,← mul_add,t,front,mul_assoc]

theorem Inputs.volterra (s : Site h) (c : Particle h) :
    Y m a ξ z R s c + (∫ t, L m a ξ R k s t * Y m a ξ z R t c ∂aux h (particleMass m a)) =
    P h (particleMass m a) R k s c := by
  have := aux_finite h H.mass
  let F (b : Particle h) (t : Site h) := tri (particleMass m a) R (k b) s.1 t.1 *
    first m a ξ t.1 b t.2 * Y m a ξ z R t c
  have ok (b) : Integrable (F b) (aux h (particleMass m a)) := by
    have tr : BC (fun t : Site h => tri (particleMass m a) R (k b) s.1 t.1) :=
      (tri_bound (H.close b) (H.pos b)).comp (g := fun t : Site h => (s.1,t.1)) (by fun_prop)
    exact ((tr.mul (U₁ H.hm H.ha H.reg b)).mul (H.column c)).integrable
  have e (t) : L m a ξ R k s t * Y m a ξ z R t c = ∑ b, second h s.1 s.2 b * F b t := by
    simp only [L,Finset.sum_mul,F,mul_assoc]
  simp_rw [e]
  rw [integral_finsetSum _ (fun b _ => (ok b).const_mul (second h s.1 s.2 b)),Y,y,
    Finset.mul_sum,← Finset.sum_add_distrib]
  have v (b) : g (particleMass m a) R s.1 * (second h s.1 s.2 b * u m a ξ z b c s.1) +
      (∫ t, second h s.1 s.2 b * F b t ∂aux h (particleMass m a)) =
      P h (particleMass m a) R k s b * (if b = c then 1 else 0) := by
    rw [integral_const_mul,mul_left_comm,← mul_add]
    unfold F
    rw [(H.equations b c).1,P,mul_assoc]
  simp_rw [v]
  simp

end Toda.Det
