module

public import TodaSheet.WeightBound

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

theorem read {C : ℝ} {D : ℝ → ℂ} (d : 0 < particleMass m a) (c : Continuous D)
    (hC : 0 ≤ C) (b : ∀ x, ‖D x‖ ≤ C * Physical.density (particleMass m a) x)
    (j : Fin h) :
    ∃ T : Aux m a →L[ℂ] H, ∀ g, ∀ᵐ x : ℝ, T g x = D x * g (x,j) := by
  let S := fun g : Aux m a => (bound d c b g j).1.toLp _
  have s (g : Aux m a) : S g =ᵐ[volume] fun x => D x * g (x,j) :=
    (bound d c b g j).1.coeFn_toLp
  let A : Aux m a →ₗ[ℂ] H := {
    toFun := S
    map_add' := by
      intro f g
      apply Lp.ext
      have t := (ae_iff m a (fun p => (f+g) p = f p + g p)).mp (Lp.coeFn_add f g) j
      filter_upwards [t,s f,s g,s (f+g),Lp.coeFn_add (S f) (S g)] with x e u v w l
      rw [w,l,Pi.add_apply,u,v,e,mul_add]
    map_smul' := by
      intro z f
      rw [RingHom.id_apply]
      apply Lp.ext
      have t := (ae_iff m a (fun p => (z • f) p = z * f p)).mp (Lp.coeFn_smul z f) j
      filter_upwards [t,s f,s (z • f),Lp.coeFn_smul z (S f)] with x e u w l
      rw [w,l,Pi.smul_apply,smul_eq_mul,u,e,mul_left_comm] }
  refine ⟨A.mkContinuous C ?_,s⟩
  intro g
  apply le_of_sq_le_sq _ (mul_nonneg hC (norm_nonneg _))
  rw [NuclearDet.square (A g) (s g),mul_pow]
  exact (bound d c b g j).2

end Toda.Weight
