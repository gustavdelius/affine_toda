module

public import TodaFredholm.AtomBound
public import TodaFredholm.AtomRank
public import TodaSector.Trace

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Schatten (trace trace_of_summable)
open Toda.Det (detOneAdd)

theorem scaled_bound {C M : ℝ} (c : 0 ≤ C)
    (b : ∀ X : E →L[ℂ] E, X.nuclearENorm ≠ ⊤ → X.nuclearENorm.toReal < 1 →
      ‖detOneAdd X - 1 - trace X‖ ≤ C * X.nuclearENorm.toReal ^ 2)
    (s : Summable A.singularValue) (m : A.nuclearENorm.toReal ≤ M)
    {a : ℂ} (p : a ≠ 0) (h : ‖a‖ * M < 1) :
    dist (trace A) (a⁻¹ • (detOneAdd (a • A) - 1)) ≤ C * ‖a‖ * M ^ 2 := by
  have t := Sector.trace_smul a (trace_of_summable s)
  have q : (a • A).nuclearENorm.toReal ≤ ‖a‖ * M := by
    rw [ContinuousLinearMap.nuclearENorm_smul,ENNReal.toReal_mul, toReal_eNorm]
    exact mul_le_mul_of_nonneg_left m (norm_nonneg _)
  have z := b _ ((a • A).nuclearENorm_ne_top_iff_summable.mpr t.singular) (q.trans_lt h)
  rw [t.value] at z
  rw [dist_comm,dist_eq_norm,← inv_smul_smul₀ p (trace A),← smul_sub,norm_smul,norm_inv]
  refine (mul_le_mul_of_nonneg_left (z.trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ ENNReal.toReal_nonneg q 2) c)) (by positivity : 0 ≤ ‖a‖⁻¹)).trans ?_
  have := norm_ne_zero_iff.mpr p
  exact le_of_eq (by field_simp)

theorem first_deriv {H : ℂ → E →L[ℂ] E} {w : ℂ} {g : ℂ → ℝ}
    (s : ∀ z, Summable (H z).singularValue)
    (m : ∀ z, (H z).nuclearENorm.toReal ≤ g z) (p : ContinuousAt g w)
    (t : ContinuousAt (fun z => trace (H z)) w) :
    HasDerivAt (fun z => detOneAdd ((z-w) • H z)) (trace (H w)) w := by
  obtain ⟨C,c,b⟩ := det_bound (E := E)
  have n : Tendsto (fun z : ℂ => ‖z-w‖) (𝓝[≠] w) (𝓝 0) := by
    simpa using (((tendsto_id : Tendsto id (𝓝 w) (𝓝 w)).mono_left (nhdsWithin_le_nhds (s := {w}ᶜ))).sub
      (tendsto_const_nhds (x := w))).norm
  have a := p.tendsto.mono_left (nhdsWithin_le_nhds (s := {w}ᶜ))
  have d : Tendsto (fun z => C * ‖z-w‖ * g z ^ 2) (𝓝[≠] w) (𝓝 0) := by
    simpa only [mul_zero,zero_mul] using ((tendsto_const_nhds (x := C)).mul n).mul (a.pow 2)
  have e := (n.mul a).eventually (gt_mem_nhds (by simp : 0 * g w < 1))
  rw [hasDerivAt_iff_tendsto_slope]
  apply (t.tendsto.mono_left nhdsWithin_le_nhds).congr_dist
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ d
  filter_upwards [e,self_mem_nhdsWithin] with z hz nz
  rw [slope_def_module,sub_self,zero_smul,det_zero]
  exact scaled_bound c b (s z) (m z) (sub_ne_zero.mpr nz) hz

end Toda.Fred
