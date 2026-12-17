module

public import TodaSheet.WeightBase

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

variable [NeZero h]

theorem pack_mem (d : 0 < particleMass m a) (f : State (ZMod h)) :
    MemLp (fun t : ℝ × Fin h => f (ZMod.finEquiv h t.2) t.1) 2 (measure m a) := by
  let F := fun t : ℝ × Fin h => f (ZMod.finEquiv h t.2) t.1
  have p (i : Fin h) : MemLp F 2 (Measure.map (fun x => (x,i)) (Physical.μ (particleMass m a))) :=
    (measurableEmbedding_prod_mk_right i).memLp_map_measure_iff.mpr
      ((Lp.memLp (f (ZMod.finEquiv h i))).mono_measure (dominated d))
  rw [slices]
  apply (memLp_two_iff_integrable_sq_norm
    (aestronglyMeasurable_sum_measure_iff.mpr fun i => (p i).aestronglyMeasurable)).mpr
  exact integrable_sum_measure (fun i => (p i).norm.integrable_sq) (hasSum_fintype _).summable

theorem pack (d : 0 < particleMass m a) :
    ∃ L : State (ZMod h) →L[ℂ] Aux m a,
      ∀ f (i : Fin h), ∀ᵐ x : ℝ, L f (x,i) = f (ZMod.finEquiv h i) x := by
  let T := fun f : State (ZMod h) => (pack_mem d f).toLp _
  have t (f : State (ZMod h)) (i : Fin h) :
      ∀ᵐ x : ℝ, T f (x,i) = f (ZMod.finEquiv h i) x :=
    (ae_iff m a (fun s => T f s = f (ZMod.finEquiv h s.2) s.1)).mp
      (pack_mem d f).coeFn_toLp i
  let A : State (ZMod h) →ₗ[ℂ] Aux m a := {
    toFun := T
    map_add' := by
      intro f g
      apply Lp.ext
      refine EventuallyEq.trans ?_ (Lp.coeFn_add (T f) (T g)).symm
      refine (ae_iff m a _).mpr fun i => ?_
      filter_upwards [t (f+g) i,t f i,t g i,Lp.coeFn_add (f (ZMod.finEquiv h i))
        (g (ZMod.finEquiv h i))] with x a b c e
      simp only [a,Pi.add_apply,b,c,e]
    map_smul' := by
      intro c f
      rw [RingHom.id_apply]
      apply Lp.ext
      refine EventuallyEq.trans ?_ (Lp.coeFn_smul c (T f)).symm
      refine (ae_iff m a _).mpr fun i => ?_
      filter_upwards [t (c • f) i,t f i,Lp.coeFn_smul c (f (ZMod.finEquiv h i))] with x a b e
      simp only [a,Pi.smul_apply,b,e] }
  refine ⟨A.mkContinuous (Real.sqrt h) ?_,t⟩
  intro f
  apply le_of_sq_le_sq _ (by positivity)
  rw [NuclearDet.square (A f) (pack_mem d f).coeFn_toLp,
    integrals (pack_mem d f).norm.integrable_sq,mul_pow,Real.sq_sqrt (by positivity)]
  calc
    _ ≤ ∑ _i : Fin h, ‖f‖^2 := by
      apply Finset.sum_le_sum
      intro i _
      refine (integral_mono_measure (dominated d) (Eventually.of_forall fun _ => sq_nonneg _)
        (Lp.memLp (f (ZMod.finEquiv h i))).norm.integrable_sq).trans ?_
      rw [← NuclearDet.square (f (ZMod.finEquiv h i)) EventuallyEq.rfl]
      exact pow_le_pow_left₀ (norm_nonneg _) (norm_le_pi_norm f _) _
    _ = _ := by simp

end Toda.Weight
