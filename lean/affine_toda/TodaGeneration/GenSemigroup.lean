module

public import TodaGeneration.GenDissipative
public import TodaGeneration.Base

/-! Lumer–Phillips and bounded perturbation in Tau Ceti supply real
operators. The generator identifies their complex linearity. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open TauCeti.Semigroups
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

theorem realize_semigroup {G : E → E → Prop} {A : E →ₗ.[ℂ] E}
    (g : Realizes G A) (S : StronglyContinuousSemigroup E)
    (h : S.generator = A.restrictScalars ℝ) (b : S.IsComplexLinear) :
    CZero G (fun t => S.complexLinearOperator b t.toNNReal) := by
  have e (t : ℝ) (v : E) : S.complexLinearOperator b t.toNNReal v = S.realOperator t v := by
    rw [S.complexLinearOperator_apply,S.realOperator_def]
  refine ⟨?_,?_,?_,?_⟩
  · ext1 x
    exact (e 0 x).trans (S.realOperator_zero_apply x)
  · intro t u ht hu
    ext1 x
    change S.complexLinearOperator b (t+u).toNNReal x =
      S.complexLinearOperator b t.toNNReal (S.complexLinearOperator b u.toNNReal x)
    rw [e,e,e,S.realOperator_add_apply t u ht.le hu.le]
  · intro x
    simpa only [e] using S.realOperator_continuousOn_Ici x
  · intro v f
    simp only [e]
    rw [S.realOperator_hasDerivWithinAt_zero_iff,g v f]
    have d : v ∈ S.domain ↔ v ∈ A.domain :=
      S.mem_domain_iff_of_generator_eq_restrictScalars h
    constructor
    · rintro ⟨hv,e⟩
      have hv' : v ∈ S.generator.domain := by rw [S.generator_domain]; exact d.mpr hv
      exact ⟨d.mpr hv,(LinearPMap.congr_fun_restrictScalars ℝ h hv' hv).trans e⟩
    · rintro ⟨hv,e⟩
      have hv' : v ∈ S.generator.domain := by rw [S.generator_domain]; exact hv
      exact ⟨d.mp hv,(LinearPMap.congr_fun_restrictScalars ℝ h hv' (d.mp hv)).symm.trans e⟩

theorem generate (G : E → E → Prop) (res : Sharp G) (D : E →L[ℂ] E) :
    ∃ U : ℝ → E →L[ℂ] E, CZero (fun v f => G v (f - D v)) U := by
  obtain ⟨A,g,d,p⟩ := maximal_map res
  have d' : Dense ((A.restrictScalars ℝ).domain : Set E) := by
    rw [LinearPMap.restrictScalars_domain,Submodule.coe_restrictScalars]
    exact d
  obtain ⟨S,q,_⟩ := p.exists_stronglyContinuousSemigroup_generator_eq_vadd d'
    ((-D).restrictScalars ℝ)
  have h : S.generator = ((-D.toLinearMap) +ᵥ A).restrictScalars ℝ := by
    rw [q]
    refine LinearPMap.ext ?_ ?_
    · rw [LinearPMap.vadd_domain,LinearPMap.restrictScalars_domain,
        LinearPMap.restrictScalars_domain,LinearPMap.vadd_domain]
    · intro x hx hy
      rw [LinearPMap.vadd_apply,LinearPMap.restrictScalars_apply,LinearPMap.restrictScalars_apply,
        LinearPMap.vadd_apply]
      rfl
  exact ⟨_,realize_semigroup (g.perturb D) S h (S.isComplexLinear_of_generator_eq_restrictScalars h)⟩

end Toda.Generation
