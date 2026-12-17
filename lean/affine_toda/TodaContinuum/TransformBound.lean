module

public import TodaContinuum.Transform

/-! A modal left-end uniqueness estimate controls the original vector equation. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {V : ℝ → ι → ι → ℂ}
  {A B : Matrix ι ι ℂ} {z : ℂ} {k : ι → ℂ}

theorem inject (ba : B * A = 1) {f : FieldVec ι} (g : mix A f = 0) : f = 0 := by
  funext i x
  have t : A *ᵥ (fun j => f j x) = 0 := funext fun j => congrFun (congrFun g j) x
  have e := congrArg (fun v => B *ᵥ v) t
  rw [mulVec_mulVec,ba,one_mulVec,mulVec_zero] at e
  exact congrFun e i

theorem equation (ba : B * A = 1) {f : FieldVec ι} (h : f ∈ twice ι)
    (eq : op V z f = 0) : op (change A B V) z (mix A f) = 0 := by
  funext i x
  have act : applyV (change A B V) (mix A f) i x = ∑ j, A i j * applyV V f j x := by
    change ((A * Matrix.of (V x) * B) *ᵥ (A *ᵥ fun j => f j x)) i =
      (A *ᵥ ((Matrix.of (V x)) *ᵥ fun j => f j x)) i
    rw [mulVec_mulVec,mulVec_mulVec,Matrix.mul_assoc _ B A,ba,mul_one]
  have t (j) : deriv (deriv (f j)) x = applyV V f j x - z * f j x :=
    (sub_eq_zero.mp (congrFun (congrFun eq j) x)).symm
  rw [op,act,(regular A h i).2.2.2]
  simp only [t,mul_sub,Finset.sum_sub_distrib,mix,Finset.mul_sum,Pi.zero_apply]
  simp_rw [mul_left_comm (A i _) z, sub_self]

theorem bound (ba : B * A = 1) (pot : Potential V)
    (a : Exponential (change A B V) z k) (hk : ∀ i, 0 ≤ (k i).re) :
    LeftBound V z (Fintype.card (Closed k)) := by
  obtain ⟨b,hb⟩ := determining (potential A B pot) a hk
  intro K adm
  let E : K →ₗ[ℂ] (Closed k → ℂ) :=
    { toFun := fun u i => mix A u.val i.val b
      map_add' := by
        intro u v
        funext i
        simp [mix,mul_add,Finset.sum_add_distrib]
      map_smul' := by
        intro c u
        funext i
        simp only [mix,Submodule.coe_smul_of_tower,Pi.smul_apply,smul_eq_mul,
          RingHom.id_apply,Finset.mul_sum,mul_left_comm] }
  have inj : Function.Injective E := by
    apply (injective_iff_map_eq_zero E).mpr
    intro u hu
    obtain ⟨d,l,e⟩ := adm u.val u.property
    have r : mix A u.val ∈ twice ι := fun i => ⟨(regular A d i).1,
      (regular A d i).2.1,(regular A d i).2.2.1⟩
    exact Subtype.ext (inject ba (hb _ r (left A l) (equation ba d e) (fun i => congrFun hu i)))
  have fin := FiniteDimensional.of_injective E inj
  exact ⟨fin,(LinearMap.finrank_le_finrank_of_injective inj).trans_eq
    (Module.finrank_fintype_fun_eq_card ℂ)⟩

end Toda.Modal
