module

public import TodaFluctuation.FoldProfile
public import TodaAnalysis.Schrodinger
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

/-! Two spatial charts for the folded mode. On the right, normalize
the denominator by dividing by the square of the growing exponential. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Filter Topology MeasureTheory Set

def rev (c d : ℂ) (μ x : ℝ) := R (-μ) x ^ 2 + c*R (-μ) x + d
def tail (c d : ℂ) (μ : ℝ) := (c/(2*(μ:ℂ)) * (1 / d)) * (-(2*(μ:ℂ))⁻¹)

variable {μ : ℝ} {c d : ℂ}

theorem R_ne (μ x : ℝ) : R μ x ≠ 0 := Complex.exp_ne_zero _
theorem R_neg (μ x : ℝ) : R (-μ) x = (R μ x)⁻¹ := by
  simp only [R, Complex.ofReal_neg, neg_mul, Complex.exp_neg]

theorem rev_eq (c d : ℂ) (μ x : ℝ) : rev c d μ x = tau c d μ x / R μ x ^ 2 := by
  rw [rev, R_neg, tau]
  field_simp [R_ne]

theorem rev_ne (reg : ∀ x, tau c d μ x ≠ 0) (x : ℝ) : rev c d μ x ≠ 0 := by
  rw [rev_eq]
  exact div_ne_zero (reg x) (pow_ne_zero _ (R_ne _ _))

theorem head_rev (c d : ℂ) (μ x : ℝ) : head c d μ x = R (-μ) x / rev c d μ x := by
  rw [head, rev_eq, R_neg, div_div_eq_mul_div]
  congr 1
  field_simp [R_ne]

theorem R_left (hm : 0 < μ) : Tendsto (R μ) atBot (𝓝 0) := by
  have h := Real.tendsto_exp_atBot.comp ((tendsto_const_mul_atBot_of_pos hm).mpr tendsto_id)
  simpa only [Function.comp_def, id_eq, Complex.ofReal_exp, Complex.ofReal_mul, Complex.ofReal_zero, R]
    using! (Complex.continuous_ofReal.tendsto _).comp h

theorem R_right (hm : 0 < μ) : Tendsto (R (-μ)) atTop (𝓝 0) := by
  unfold R
  simpa only [Function.comp_def, R, Complex.ofReal_neg, mul_neg, neg_mul] using!
    (R_left hm).comp tendsto_neg_atTop_atBot

theorem xR_right (hm : 0 < μ) :
    Tendsto (fun x : ℝ => (x:ℂ)*R (-μ) x) atTop (𝓝 0) := by
  have h := tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero 1 μ hm
  simpa only [Function.comp_def, Real.rpow_one, Complex.ofReal_exp, Complex.ofReal_mul,
    Complex.ofReal_zero, R] using! (Complex.continuous_ofReal.tendsto _).comp h

theorem xR_left (hm : 0 < μ) : Tendsto (fun x : ℝ => (x:ℂ)*R μ x) atBot (𝓝 0) := by
  simpa only [Function.comp_def, R, Complex.ofReal_neg, neg_mul, mul_neg, neg_neg, neg_zero]
    using! ((xR_right hm).comp tendsto_neg_atBot_atTop).neg

theorem tau_left (hm : 0 < μ) (c d : ℂ) : Tendsto (tau c d μ) atBot (𝓝 1) := by
  have h := R_left hm
  simpa using! ((h.const_mul c).const_add 1).add ((h.pow 2).const_mul d)

theorem rev_right (hm : 0 < μ) (c d : ℂ) : Tendsto (rev c d μ) atTop (𝓝 d) := by
  have h := R_right hm
  simpa using! ((h.pow 2).add (h.const_mul c)).add_const d

theorem head_left (hm : 0 < μ) (c d : ℂ) : Tendsto (head c d μ) atBot (𝓝 0) := by
  simpa using! (R_left hm).div (tau_left hm c d) one_ne_zero

theorem head_right (hm : 0 < μ) (c : ℂ) (hd : d ≠ 0) :
    Tendsto (head c d μ) atTop (𝓝 0) := by
  rw [show head c d μ = _ from funext (head_rev c d μ)]
  simpa only [zero_div] using! (R_right hm).div (rev_right hm c d) hd

theorem tangent_left (hm : 0 < μ) (c d : ℂ) : Tendsto (tangent c d μ) atBot (𝓝 0) := by
  have h := tau_left hm c d
  have h₁ := (xR_left hm).div h one_ne_zero
  have h₂ := (((R_left hm).pow 2).div h one_ne_zero).const_mul (c / (2*(μ:ℂ)))
  unfold tangent
  simpa [head, mul_div_assoc] using! (h₁.add h₂).mul_const (-(2*(μ:ℂ))⁻¹)

theorem tangent_right (hm : 0 < μ) (c : ℂ) (hd : d ≠ 0) :
    Tendsto (tangent c d μ) atTop (𝓝 (tail c d μ)) := by
  have h := rev_right hm c d
  have h₁ := (xR_right hm).div h hd
  have h₂ := ((tendsto_const_nhds (x := (1:ℂ))).div h hd).const_mul (c / (2*(μ:ℂ)))
  have e (x : ℝ) : R μ x ^ 2 / tau c d μ x = 1 / rev c d μ x := by
    rw [rev_eq, one_div, inv_div]
  unfold tangent
  simp_rw [head_rev, e, ← mul_div_assoc]
  simpa only [Pi.div_apply, zero_div, zero_add, tail, ← mul_div_assoc] using!
    (h₁.add h₂).mul_const (-(2*(μ:ℂ))⁻¹)

theorem tau_cont (c d : ℂ) (μ : ℝ) : Continuous (tau c d μ) := by
  unfold tau R
  fun_prop

theorem rev_cont (c d : ℂ) (μ : ℝ) : Continuous (rev c d μ) := by
  unfold rev R
  fun_prop

theorem head_cont (reg : ∀ x, tau c d μ x ≠ 0) : Continuous (head c d μ) :=
  Continuous.div (by unfold R; fun_prop) (tau_cont c d μ) reg

theorem tangent_cont (reg : ∀ x, tau c d μ x ≠ 0) : Continuous (tangent c d μ) := by
  have h := head_cont reg
  have g := tau_cont c d μ
  unfold tangent
  have r : Continuous (R μ) := by unfold R; fun_prop
  fun_prop (disch := exact reg _)

private theorem tail_div {f g : ℝ → ℂ} {l : Filter ℝ} {z : ℂ}
    (hf : IntegrableAtFilter f l) (hg : Continuous g) (reg : ∀ x, g x ≠ 0)
    (ht : Tendsto g l (𝓝 z)) (hz : z ≠ 0) :
    IntegrableAtFilter (fun x => f x / g x) l := by
  obtain ⟨s,hs,hf⟩ := hf
  let C := ‖z⁻¹‖ + 1
  have he : ∀ᶠ x in l, ‖(g x)⁻¹‖ ≤ C :=
    (ht.inv₀ hz).norm.eventually_le_const (show ‖z⁻¹‖ < C by unfold C; linarith)
  refine ⟨s ∩ {x | ‖(g x)⁻¹‖ ≤ C}, inter_mem hs he, ?_⟩
  simp only [div_eq_mul_inv]
  have hi := hf.mono_set (inter_subset_left (t := {x | ‖(g x)⁻¹‖ ≤ C}))
  exact Integrable.mul_bdd (c := C) hi (hg.inv₀ reg).aestronglyMeasurable
    ((ae_restrict_iff (measurableSet_le (hg.inv₀ reg).norm.measurable measurable_const)).mpr
      (ae_of_all _ fun _ hx => hx.2))

theorem head_integrable (hm : 0 < μ) (hd : d ≠ 0) (reg : ∀ x, tau c d μ x ≠ 0) :
    Integrable (head c d μ) := by
  apply integrable_iff_integrableAtFilter_atBot_atTop.mpr
  refine ⟨⟨?_, ?_⟩, (head_cont reg).locallyIntegrable⟩
  · have h : IntegrableAtFilter (R μ) atBot :=
      ⟨Iic 0, Iic_mem_atBot _, integrableOn_exp_mul_complex_Iic (a := μ) hm _⟩
    exact tail_div h (tau_cont c d μ) reg (tau_left hm c d) one_ne_zero
  · have h : IntegrableAtFilter (R (-μ)) atTop :=
      ⟨Ioi 0, Ioi_mem_atTop _,
        integrableOn_exp_mul_complex_Ioi (a := ↑(-μ)) (neg_neg_of_pos hm) _⟩
    rw [show head c d μ = _ from funext (head_rev c d μ)]
    exact tail_div h (rev_cont c d μ) (rev_ne reg) (rev_right hm c d) hd

theorem head_L2 (hm : 0 < μ) (hd : d ≠ 0) (reg : ∀ x, tau c d μ x ≠ 0) :
    MemLp (head c d μ) 2 volume := by
  obtain ⟨M,hM⟩ := Domain.bounded (head_cont reg) (head_left hm c d) (head_right hm c hd)
  have h := head_integrable hm hd reg
  apply (memLp_two_iff_integrable_sq_norm h.aestronglyMeasurable).mpr
  simpa only [norm_mul, sq] using!
    (h.mul_bdd (c := M) h.aestronglyMeasurable (ae_of_all _ hM)).norm

end Toda.Folded
