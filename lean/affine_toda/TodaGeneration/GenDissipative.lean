module

public import TodaGeneration.GenMap

/-! The sharp inverse bounds give maximal dissipativity in the original
Banach norm. Surjectivity need only be checked at one positive point. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open TauCeti.Semigroups
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

def Sharp (G : E → E → Prop) : Prop :=
  ∀ s : ℝ, 0 < s → ∃ R : E →L[ℂ] E,
    (∀ v f : E, G v (f - (s:ℂ) • v) ↔ R f = v) ∧
    Function.Injective R ∧ DenseRange R ∧ ‖R‖ ≤ s⁻¹

theorem Realizes.maximal {G : E → E → Prop} {A : E →ₗ.[ℂ] E}
    (g : Realizes G A) (res : Sharp G) :
    IsMDissipative (A.restrictScalars ℝ) := by
  refine ⟨?_,1,zero_lt_one,?_⟩
  · intro s hs x
    obtain ⟨R,p,_,_,b⟩ := res s hs
    let v : A.domain := ⟨x.val,(A.mem_restrictScalars_domain ℝ).mp x.property⟩
    rw [LinearPMap.restrictScalars_apply]
    change s * ‖v.val‖ ≤ ‖s • v.val - A v‖
    let f := s • v.val - A v
    have e : R f = v.val := by
      apply (p _ _).mp
      rw [Complex.coe_smul]
      have t : f - s • v.val = -A v := by unfold f; abel
      rw [t]
      exact (g _ _).mpr ⟨v.property,(neg_neg _).symm⟩
    have q := (R.le_opNorm f).trans (mul_le_mul_of_nonneg_right b (norm_nonneg f))
    rw [e] at q
    exact (mul_le_mul_of_nonneg_left q hs.le).trans_eq (mul_inv_cancel_left₀ hs.ne' _)
  · intro f
    obtain ⟨R,p,_⟩ := res 1 zero_lt_one
    have t := (p _ f).mpr (rfl : R f = R f)
    rw [Complex.ofReal_one,one_smul] at t
    obtain ⟨h,e⟩ := (g _ _).mp t
    refine ⟨⟨R f,(A.mem_restrictScalars_domain ℝ).mpr h⟩,?_⟩
    dsimp only
    rw [LinearPMap.restrictScalars_apply]
    change (1:ℝ) • R f - A ⟨R f,h⟩ = f
    rw [one_smul,e]
    abel

theorem maximal_map {G : E → E → Prop} (res : Sharp G) :
    ∃ A : E →ₗ.[ℂ] E, Realizes G A ∧ Dense (A.domain : Set E) ∧
      IsMDissipative (A.restrictScalars ℝ) := by
  obtain ⟨_,p,i,d,_⟩ := res 1 zero_lt_one
  obtain ⟨A,g,t⟩ := map_of_inverse p i d
  exact ⟨A,g,t,g.maximal res⟩

end Toda.Generation
