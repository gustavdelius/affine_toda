module

public import TodaContinuum.MinorAction

/-! Bounded operators on the actual space of L² classes. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
  {μ : Measure α} [IsFiniteMeasure μ]

def one (μ : Measure α) [IsFiniteMeasure μ] : Lp ℝ 2 μ :=
  (memLp_const (1:ℝ)).toLp _

omit [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α] in
theorem area (u : Lp ℂ 2 μ) : (∫ y, ‖u y‖ ∂μ) ≤ ‖one μ‖ * ‖u‖ := by
  let v : Lp ℝ 2 μ := (Lp.memLp u).norm.toLp _
  have n : ‖v‖ = ‖u‖ := by
    unfold v
    rw [Lp.norm_toLp,eLpNorm_norm _ (Lp.aestronglyMeasurable u),Lp.norm_def]
  have e : (∫ y, ‖u y‖ ∂μ) = inner ℝ (one μ) v := by
    rw [MeasureTheory.L2.inner_def]
    apply integral_congr_ae
    filter_upwards [(memLp_const (μ := μ) (p := 2) (1:ℝ)).coeFn_toLp,
      (Lp.memLp u).norm.coeFn_toLp] with y h k
    change ‖u y‖ = inner ℝ (one μ y) (v y)
    rw [show one μ y = 1 from h,show v y = ‖u y‖ from k]
    simp
  rw [e,← n]
  exact (Real.le_norm_self _).trans (norm_inner_le_norm _ _)

omit [BorelSpace α] [SecondCountableTopology α] [TopologicalSpace α] in
theorem output (u : Lp ℂ 2 μ) (hD : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D) (x : α) :
    ‖action μ K u x‖ ≤ D * ‖one μ‖ * ‖u‖ := by
  have i := (Lp.memLp u).integrable (by norm_num)
  refine (norm_integral_le_of_norm_le (i.norm.const_mul D) ?_).trans ?_
  · exact Eventually.of_forall fun y => by
      rw [norm_mul]; exact mul_le_mul_of_nonneg_right (b x y) (norm_nonneg _)
  · rw [integral_const_mul,mul_assoc]
    exact mul_le_mul_of_nonneg_left (area u) hD

theorem square (μ : Measure α) [IsFiniteMeasure μ] (h : Good K) (u : Lp ℂ 2 μ) :
    MemLp (action μ K u) 2 μ := by
  obtain ⟨_,p,b⟩ := h.bound
  have i := (Lp.memLp u).integrable (by norm_num)
  exact MemLp.of_bound (acts h i).aestronglyMeasurable _ (Eventually.of_forall (output u p b))

def linear (μ : Measure α) [IsFiniteMeasure μ] (h : Good K) : Lp ℂ 2 μ →ₗ[ℂ] Lp ℂ 2 μ where
  toFun u := (square μ h u).toLp _
  map_add' u v := by
    apply Lp.ext
    filter_upwards [(square μ h (u+v)).coeFn_toLp,(square μ h u).coeFn_toLp,
      (square μ h v).coeFn_toLp,Lp.coeFn_add ((square μ h u).toLp _) ((square μ h v).toLp _)]
      with x a b c d
    rw [a,d,Pi.add_apply,b,c]
    unfold action
    rw [← integral_add (row h ((Lp.memLp u).integrable (by norm_num)) x)
      (row h ((Lp.memLp v).integrable (by norm_num)) x)]
    apply integral_congr_ae
    filter_upwards [Lp.coeFn_add u v] with y e
    simp only [e,Pi.add_apply,mul_add]
  map_smul' c u := by
    apply Lp.ext
    filter_upwards [(square μ h (c • u)).coeFn_toLp,(square μ h u).coeFn_toLp,
      Lp.coeFn_smul c ((square μ h u).toLp _)] with x a b d
    rw [a,RingHom.id_apply,d,Pi.smul_apply,b,smul_eq_mul]
    unfold action
    rw [← integral_const_mul]
    apply integral_congr_ae
    filter_upwards [Lp.coeFn_smul c u] with y e
    simp only [e,Pi.smul_apply,smul_eq_mul,mul_left_comm]

def operator (μ : Measure α) [IsFiniteMeasure μ] (h : Good K) :
    Lp ℂ 2 μ →L[ℂ] Lp ℂ 2 μ := by
  let D := h.bound.choose
  obtain ⟨p,b⟩ := h.bound.choose_spec
  refine (linear μ h).mkContinuous (D * ‖one μ‖ * ‖one μ‖) fun u => ?_
  rw [mul_right_comm _ ‖one μ‖ ‖u‖]
  apply Lp.norm_le_mul_norm_of_ae_le_mul
  filter_upwards [(square μ h u).coeFn_toLp,(memLp_const (μ := μ) (p := 2) (1:ℝ)).coeFn_toLp]
    with x a t
  rw [show linear μ h u x = action μ K u x from a,show one μ x = 1 from t,norm_one,mul_one]
  exact output u p b x

theorem representation (h : Good K) (u : Lp ℂ 2 μ) :
    operator μ h u =ᵐ[μ] action μ K u := (square μ h u).coeFn_toLp

end Toda.Minor
