module

public import TodaFredholm.AtomMajor
public import Mathlib.Analysis.Complex.Schwarz

/-! The Schwarz lemma on each finite section gives the same local Lipschitz
estimate after passing to the limit. The centre may be singular. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Metric Toda.Det
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E] {A H : E →L[ℂ] E}

omit [SecondCountableTopology E] in
theorem line_bound (a : Summable A.singularValue) (b : Summable H.singularValue) (z : ℂ) :
    Summable (A + z • H).singularValue ∧
    (A + z • H).nuclearENorm.toReal ≤ A.nuclearENorm.toReal + ‖z‖ * H.nuclearENorm.toReal := by
  have p := A.nuclearENorm_ne_top_iff_summable.mpr a
  have q : (z • H).nuclearENorm ≠ ⊤ := by
    rw [ContinuousLinearMap.nuclearENorm_smul]
    exact ENNReal.mul_ne_top eNorm_ne_top (H.nuclearENorm_ne_top_iff_summable.mpr b)
  have r := ENNReal.add_ne_top.mpr ⟨p,q⟩
  have s := A.nuclearENorm_add_le (z • H)
  refine ⟨(A + z • H).nuclearENorm_ne_top_iff_summable.mp (s.trans_lt r.lt_top).ne,?_⟩
  have t := ENNReal.toReal_mono r s
  rw [ENNReal.toReal_add p q,ContinuousLinearMap.nuclearENorm_smul,ENNReal.toReal_mul,
    toReal_eNorm] at t
  exact t

theorem det_lipschitz (M : ℝ) : ∃ L : ℝ, ∀ A H : E →L[ℂ] E,
    Summable A.singularValue → A.nuclearENorm.toReal ≤ M → Summable H.singularValue →
    H.nuclearENorm.toReal < 1 →
    dist (detOneAdd (A + H)) (detOneAdd A) ≤ L * H.nuclearENorm.toReal := by
  obtain ⟨C,c⟩ := section_bound (E := E) (M + 1)
  refine ⟨C + C,fun A H a m b h => ?_⟩
  by_cases hz : H = 0
  · simp [hz]
  let r := H.nuclearENorm.toReal
  have p : 0 < r := (norm_pos_iff.mpr hz).trans_le (by
    simpa [r] using ENNReal.toReal_mono
      (H.nuclearENorm_ne_top_iff_summable.mpr b) H.enorm_le_nuclearENorm)
  have one : (1 : ℂ) ∈ ball 0 r⁻¹ := by
    rw [mem_ball,dist_zero_right,norm_one,lt_inv_comm₀ zero_lt_one p,inv_one]
    exact h
  have zero : (0 : ℂ) ∈ ball 0 r⁻¹ := mem_ball_self (inv_pos.mpr p)
  obtain ⟨ι,e,_⟩ := exists_hilbertBasis ℂ E
  have ab : Summable (A + H).singularValue := by simpa using (line_bound a b 1).1
  refine le_of_tendsto ((section_limit ab e).dist (section_limit a e)) ?_
  filter_upwards with s
  let f := fun z : ℂ => sectionDet (A + z • H) e s
  have d : DifferentiableOn ℂ f (ball 0 r⁻¹) := by
    simp only [f,sectionDet,Matrix.det_apply',Matrix.add_apply,Matrix.of_apply,
      add_apply,smul_apply,inner_add_right,inner_smul_right]
    fun_prop
  have u (z : ℂ) (hz : z ∈ ball 0 r⁻¹) : ‖f z‖ ≤ C := by
    have q := line_bound a b z
    apply c _ q.1 (q.2.trans (add_le_add m ?_)) e s
    rw [mem_ball,dist_zero_right] at hz
    exact (mul_le_mul_of_nonneg_right hz.le p.le).trans_eq (inv_mul_cancel₀ p.ne')
  have v : Set.MapsTo f (ball 0 r⁻¹) (closedBall (f 0) (C + C)) := by
    intro z hz
    rw [mem_closedBall,dist_eq_norm]
    exact (norm_sub_le _ _).trans (add_le_add (u z hz) (u 0 zero))
  simpa [f,r,div_inv_eq_mul] using Complex.dist_le_div_mul_dist_of_mapsTo_ball d v one

theorem det_tendsto {ι : Type*} {l : Filter ι} {F : ι → E →L[ℂ] E}
    (a : Summable A.singularValue) (b : ∀ᶠ i in l, Summable (F i - A).singularValue)
    (t : Tendsto (fun i => (F i - A).nuclearENorm.toReal) l (𝓝 0)) :
    Tendsto (fun i => detOneAdd (F i)) l (𝓝 (detOneAdd A)) := by
  obtain ⟨L,d⟩ := det_lipschitz (E := E) A.nuclearENorm.toReal
  rw [tendsto_iff_dist_tendsto_zero]
  have q : Tendsto (fun i => L * (F i - A).nuclearENorm.toReal) l (𝓝 0) := by
    simpa only [mul_zero] using t.const_mul L
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ q
  filter_upwards [b,t.eventually (gt_mem_nhds zero_lt_one)] with i hi h
  simpa only [add_sub_cancel] using d A (F i - A) a le_rfl hi h

end Toda.Fred
