module

public import TodaHeat.LaplaceTrace

/-! Two-sided bounds for the finite-dimensional partial traces of a
nuclear integral. Only the finite-rank trace approximation enters. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {P : PartialTrace E} {D F : E →L[ℂ] E}

def Controlled (P : PartialTrace E) (D : E →L[ℂ] E) : Prop :=
  ∃ C : ℝ, 0 ≤ C ∧ ∀ A B : E →L[ℂ] E,
    (∃ l, Tendsto (fun n => P.tr n (A * D * B)) atTop (𝓝 l)) ∧
      ∀ n, ‖P.tr n (A * D * B)‖ ≤ C * ‖A‖ * ‖B‖

theorem Controlled.sub (d : Controlled P D) (f : Controlled P F) :
    Controlled P (D-F) := by
  obtain ⟨U,u,b⟩ := d
  obtain ⟨V,v,c⟩ := f
  refine ⟨U+V,add_nonneg u v,fun A B => ?_⟩
  obtain ⟨⟨_,h⟩,p⟩ := b A B
  obtain ⟨⟨_,k⟩,q⟩ := c A B
  simp only [mul_sub,sub_mul,map_sub]
  refine ⟨⟨_,h.sub k⟩,fun n => ?_⟩
  rw [add_mul,add_mul]
  exact (norm_sub_le _ _).trans (add_le_add (p n) (q n))

variable {α : Type*} [TopologicalSpace α] {u : α → E} {v : α → E →L[ℂ] ℂ}

theorem RankFamily.compose (r : RankFamily u v) (A B : E →L[ℂ] E) :
    RankFamily (fun x => A (u x)) (fun x => (v x).comp B) := by
  obtain ⟨U,p⟩ := r.bu
  obtain ⟨V,q⟩ := r.bv
  refine ⟨A.continuous.comp r.cu,r.cv.clm_comp continuous_const,⟨‖A‖*U,fun x => ?_⟩,?_⟩
  · exact (A.le_opNorm _).trans (mul_le_mul_of_nonneg_left (p x) (norm_nonneg _))
  exact ⟨V*‖B‖,fun x => ((v x).opNorm_comp_le _).trans
    (mul_le_mul_of_nonneg_right (q x) (norm_nonneg _))⟩

variable [MeasurableSpace α] [BorelSpace α] [SecondCountableTopology α]
  {μ : Measure α} [IsFiniteMeasure μ] [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

theorem RankFamily.controlled (r : RankFamily u v) (P : PartialTrace E) :
    Controlled P (∫ x, (v x).smulRight (u x) ∂μ) := by
  obtain ⟨C,c,h⟩ := P.bound
  obtain ⟨U,p⟩ := r.bu
  obtain ⟨V,q⟩ := r.bv
  refine ⟨|V| * C * |U| * μ.real Set.univ,by positivity,fun A B => ?_⟩
  have t := r.compose A B
  have e : A * (∫ x, (v x).smulRight (u x) ∂μ) * B =
      ∫ x, ((v x).comp B).smulRight (A (u x)) ∂μ := by
    apply ContinuousLinearMap.ext
    intro y
    change A ((∫ x, (v x).smulRight (u x) ∂μ) (B y)) = _
    have i := (ContinuousLinearMap.apply ℂ E (B y)).integrable_comp (r.integrable (μ := μ))
    rw [ContinuousLinearMap.integral_apply r.integrable,
      ContinuousLinearMap.integral_apply t.integrable]
    change A (∫ x, v x (B y) • u x ∂μ) = _
    have j : Integrable (fun x => v x (B y) • u x) μ := i
    rw [← A.integral_comp_comm j]
    simp only [map_smul,ContinuousLinearMap.smulRight_apply,ContinuousLinearMap.comp_apply]
  rw [e]
  refine ⟨⟨_,t.limit P⟩,fun n => ?_⟩
  rw [← (P.tr n).integral_comp_comm t.integrable]
  refine (norm_integral_le_of_norm_le_const (C :=
    (|V| * ‖B‖) * (C * (‖A‖ * |U|))) ?_).trans (le_of_eq (by ring))
  filter_upwards with x
  rw [P.rank]
  apply (((v x).comp B).le_opNorm _).trans
  refine mul_le_mul ?_ ?_ (norm_nonneg _) (by positivity)
  · exact ((v x).opNorm_comp_le B).trans
      (mul_le_mul_of_nonneg_right ((q x).trans (le_abs_self _)) (norm_nonneg _))
  refine ((P.p n).le_opNorm _).trans (mul_le_mul (h n) ?_ (norm_nonneg _) c)
  exact (A.le_opNorm _).trans (mul_le_mul_of_nonneg_left ((p x).trans (le_abs_self _)) (norm_nonneg _))

theorem controlled (P : PartialTrace E) {K : α → α → ℂ} (k : Minor.Good K) (r : RankFamily u v)
    (hD : ∀ f, D f = (∫ x, v x f • u x ∂μ) - ∫ x, ∫ y, (K x y * v y f) • u x ∂μ ∂μ) :
    Controlled P D := by
  rw [(nuclear_integrals k r hD).2.2]
  exact (r.controlled P).sub ((r.product k).controlled P)

end Toda.Heat
