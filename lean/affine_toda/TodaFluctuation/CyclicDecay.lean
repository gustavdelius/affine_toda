module

public import TodaAnalysis.Schrodinger
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

/-! A two-sided L² test including the borderline case where the
leading coefficient is nonzero and the right exponent vanishes. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Complex Filter Topology MeasureTheory Set

private theorem tail_mul {f g : ℝ → ℝ} {l : Filter ℝ} {z : ℝ}
    (hf : IntegrableAtFilter f l) (hg : Continuous g) (ht : Tendsto g l (𝓝 z)) :
    IntegrableAtFilter (fun x => f x * g x) l := by
  obtain ⟨s,hs,hf⟩ := hf
  let C := ‖z‖ + 1
  have he : ∀ᶠ x in l, ‖g x‖ ≤ C :=
    ht.norm.eventually_le_const (show ‖z‖ < C by unfold C; linarith)
  refine ⟨s ∩ {x | ‖g x‖ ≤ C}, inter_mem hs he, ?_⟩
  have hi := hf.mono_set (inter_subset_left (t := {x | ‖g x‖ ≤ C}))
  exact Integrable.mul_bdd (c := C) hi hg.aestronglyMeasurable
    ((ae_restrict_iff (measurableSet_le hg.norm.measurable measurable_const)).mpr
      (ae_of_all _ fun _ hx => hx.2))

variable {f : ℝ → ℂ} {l r : ℂ} {p q : ℝ}

private theorem unscale (q x : ℝ) (y : ℂ) :
    (Real.exp (q*x) : ℂ) * (Real.exp (-q*x) * y) = y := by
  rw [← mul_assoc, ← ofReal_mul, ← Real.exp_add, neg_mul, add_neg_cancel, Real.exp_zero,
    ofReal_one, one_mul]

private theorem tail_sq {L : Filter ℝ} (cf : Continuous f)
    (hr : Tendsto (fun x : ℝ => (Real.exp (-q*x):ℂ) * f x) L (𝓝 r))
    (int : IntegrableAtFilter (fun x : ℝ => Real.exp (2*q*x)) L) :
    IntegrableAtFilter (fun x => ‖f x‖^2) L := by
  have e : (fun x => ‖f x‖^2) =
      fun x : ℝ => Real.exp (2*q*x) * ‖(Real.exp (-q*x):ℂ) * f x‖^2 := by
    funext x
    rw [mul_assoc, two_mul, Real.exp_add, ← sq, ← mul_pow,
      ← Real.norm_of_nonneg (Real.exp_pos (q*x)).le, ← Complex.norm_real, ← norm_mul, unscale]
  rw [e]
  exact tail_mul int (by fun_prop) (hr.norm.pow 2)

theorem mem_iff (cf : Continuous f) (hp : 0 < p) (nr : r ≠ 0)
    (hl : Tendsto (fun x : ℝ => (Real.exp (-p*x):ℂ) * f x) atBot (𝓝 l))
    (hr : Tendsto (fun x : ℝ => (Real.exp (-q*x):ℂ) * f x) atTop (𝓝 r)) :
    MemLp f 2 volume ↔ q < 0 := by
  constructor
  · intro h
    by_contra! hq
    have pos : 0 < ‖r‖ / 2 := half_pos (norm_pos_iff.mpr nr)
    obtain ⟨A,hA⟩ := eventually_atTop.mp ((hr.norm.eventually
      (lt_mem_nhds (show ‖r‖ / 2 < ‖r‖ from half_lt_self (norm_pos_iff.mpr nr)))).and
        (eventually_ge_atTop (0:ℝ)))
    let μ := volume.restrict (Ioi A)
    have ll : MemLp f 2 μ := h.restrict _
    have cc : MemLp (fun _ : ℝ => ‖r‖ / 2) 2 μ := by
      apply ll.of_le aestronglyMeasurable_const
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
      obtain ⟨hu,hv⟩ := hA x (le_of_lt hx)
      rw [Real.norm_of_nonneg pos.le]
      rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le] at hu
      exact hu.le.trans (mul_le_of_le_one_left (norm_nonneg _)
        (Real.exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hq) hv)))
    have lt := ((memLp_const_iff (by norm_num) (by norm_num)).mp cc).resolve_left pos.ne'
    simp [μ, Measure.restrict_apply, Real.volume_Ioi] at lt
  · intro hq
    apply (memLp_two_iff_integrable_sq_norm cf.aestronglyMeasurable).mpr
    apply integrable_iff_integrableAtFilter_atBot_atTop.mpr
    refine ⟨⟨tail_sq cf hl ?_,tail_sq cf hr ?_⟩, (cf.norm.pow 2).locallyIntegrable⟩
    · exact ⟨Iic 0, Iic_mem_atBot _, integrableOn_exp_mul_Iic (by positivity) _⟩
    · exact ⟨Ioi 0, Ioi_mem_atTop _, integrableOn_exp_mul_Ioi (by linarith) _⟩

theorem growing (hq : 0 < q) (nr : r ≠ 0)
    (hr : Tendsto (fun x : ℝ => (Real.exp (-q*x):ℂ) * f x) atTop (𝓝 r)) :
    Tendsto (fun x => ‖f x‖) atTop atTop := by
  have t : Tendsto (fun x : ℝ => Real.exp (q*x)) atTop atTop :=
    Real.tendsto_exp_atTop.comp ((tendsto_const_mul_atTop_of_pos hq).mpr tendsto_id)
  apply (t.atTop_mul_pos (norm_pos_iff.mpr nr) hr.norm).congr'
  filter_upwards with x
  rw [← Real.norm_of_nonneg (Real.exp_pos (q*x)).le, ← Complex.norm_real, ← norm_mul, unscale]

theorem decaying {L : Filter ℝ} (t : Tendsto (fun x : ℝ => p*x) L atBot)
    (hl : Tendsto (fun x : ℝ => (Real.exp (-p*x):ℂ) * f x) L (𝓝 l)) :
    Tendsto f L (𝓝 0) := by
  have h : Tendsto (fun x : ℝ => (Real.exp (p*x):ℂ)) L (𝓝 0) := by
    rw [← ofReal_zero]
    exact tendsto_ofReal_iff.mpr (Real.tendsto_exp_atBot.comp t)
  simpa only [unscale, zero_mul] using h.mul hl

end Toda.Cyclic
