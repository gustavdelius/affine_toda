module

public import TodaProof.Contraction
public import TodaProof.Tail
public import TodaSpectral.Wronskian
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

/-! Completeness of a decaying Jost frame from the incoming dimension
bound. Reflection makes the same result applicable at the other end. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Complex MeasureTheory Toda.Domain Toda.Spectrum
open Toda.Wronskian (Wave Solves)

theorem decays {f : ℝ → ℂ} {κ a : ℂ} (cf : Continuous f) (hk : 0 < κ.re)
    (h : Tendsto (fun x : ℝ => exp (-κ*x)*f x) atBot (𝓝 a)) : MemLp f 2 leftMeasure := by
  let g (x : ℝ) := exp (-κ*x)*f x
  have cg : Continuous g := by unfold g; fun_prop
  have l : Tendsto (fun x : ℝ => g (min x 0)) atBot (𝓝 a) := by
    refine h.congr' ?_
    filter_upwards [eventually_le_atBot (0:ℝ)] with x hx using by rw [min_eq_left hx]
  have r : Tendsto (fun x : ℝ => g (min x 0)) atTop (𝓝 (g 0)) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx using by rw [min_eq_right hx]
  obtain ⟨C,hC⟩ := bounded (cg.comp (continuous_id.min continuous_const)) l r
  apply (memLp_two_iff_integrable_sq_norm cf.aestronglyMeasurable).mpr
  have p : 0 < κ.re + κ.re := add_pos hk hk
  apply ((integrableOn_exp_mul_Iic p 0).const_mul (C^2)).mono'
    (cf.norm.pow 2).aestronglyMeasurable
  filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx
  have b : ‖g x‖ ≤ C := by simpa only [Function.comp_apply,id_eq,min_eq_left hx] using hC x
  have t : f x = g x * exp (κ*x) := by
    rw [show g x = exp (-κ*x)*f x from rfl, mul_comm _ (f x), mul_assoc,
      ← exp_add, neg_mul, neg_add_cancel, exp_zero, mul_one]
  change ‖‖f x‖ ^ 2‖ ≤ C ^ 2 * Real.exp ((κ.re + κ.re) * x)
  rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _), t, norm_mul, norm_exp,
    mul_re, ofReal_re, ofReal_im, mul_zero, sub_zero, mul_pow, sq (Real.exp _),
    ← Real.exp_add, add_mul]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) b _) (Real.exp_pos _).le

variable {C ι : Type*} {V : Wronskian.Potential ι} {z : ℂ} {u : Wave ι}

def mirror (u : Wave ι) : Wave ι where
  f := fun i x => u.f i (-x)
  d := fun i x => -u.d i (-x)

variable [Fintype ι]

theorem solves_mirror (hu : Solves V z u) : Solves (fun x => V (-x)) z (mirror u) := by
  constructor
  · intro i x
    simpa [mirror, Function.comp_def] using
      (hu.first i (-x)).scomp_of_eq x (hasDerivAt_id' x).neg rfl
  · intro i x
    simpa [mirror, Wronskian.action, Function.comp_def] using!
      ((hu.second i (-x)).scomp_of_eq x (hasDerivAt_id' x).neg rfl).neg

theorem classical_wave (hV : Potential V) (hu : Solves V z u) :
    u.f ∈ twice ι ∧ op V z u.f = 0 := by
  have d (i) : deriv (u.f i) = u.d i := funext fun x => (hu.first i x).deriv
  have c (i) : Differentiable ℝ (u.f i) := fun x => (hu.first i x).differentiableAt
  constructor
  · intro i
    rw [d]
    refine ⟨c i,fun x => (hu.second i x).differentiableAt,?_⟩
    rw [show deriv (u.d i) = fun x => Wronskian.action V u i x - z*u.f i x from
      funext fun x => (hu.second i x).deriv]
    exact (continuous_finsetSum _ fun j _ => (hV.cont i j).mul (c j).continuous).sub
      (continuous_const.mul (c i).continuous)
  · funext i x
    rw [op,d,(hu.second i x).deriv]
    exact sub_self _

variable [Fintype C] {κ : C → ℂ} {e : C → ι → ℂ} {f g : C → Wave ι}

def Incoming (f : C → Wave ι) (κ : C → ℂ) (e : C → ι → ℂ) : Prop :=
  ∀ c i, Tendsto (fun x : ℝ => exp (-(κ c)*x) * (f c).f i x) atBot (𝓝 (e c i))

theorem spans_left (hV : Potential V) (bound : LeftBound V z (Fintype.card C))
    (hk : ∀ c, 0 < (κ c).re) (he : LinearIndependent ℂ e)
    (hf : ∀ c, Solves V z (f c)) (p : Incoming f κ e)
    {u : FieldVec ι} (hu : u ∈ twice ι) (hs : u ∈ square ι leftMeasure)
    (eqn : op V z u = 0) : ∃ a : C → ℂ, u = ∑ c, a c • (f c).f := by
  obtain ⟨T,hT⟩ := extension V z
  let K := (twice ι ⊓ square ι leftMeasure) ⊓ LinearMap.ker T
  obtain ⟨fin,dim⟩ := bound K fun w hw =>
    ⟨hw.1.1,hw.1.2,(hT w hw.1.1).symm.trans hw.2⟩
  have mem {u : C → Wave ι} (h : ∀ c, Solves V z (u c)) (s : Incoming u κ e)
      (c : C) : (u c).f ∈ K := by
    obtain ⟨t,eq⟩ := classical_wave hV (h c)
    exact ⟨⟨t,fun i => decays (t i).1.continuous (hk c) (s c i)⟩,(hT _ t).trans eq⟩
  have low : Submodule.span ℂ (Set.range fun c => (f c).f) ≤ K :=
    Submodule.span_le.mpr (Set.range_subset_iff.mpr (mem hf p))
  have hi : LinearIndependent ℂ (fun c => (f c).f) := Asymptotic.left_independent he p
  have mem_u : u ∈ Submodule.span ℂ (Set.range fun c => (f c).f) := by
    rw [Submodule.eq_of_le_of_finrank_le low (by rw [finrank_span_eq_card hi]; exact dim)]
    exact ⟨⟨hu,hs⟩,(hT _ hu).trans eqn⟩
  obtain ⟨a,ha⟩ := (Submodule.mem_span_range_iff_exists_fun ℂ).mp mem_u
  exact ⟨a,ha.symm⟩

theorem spans (hV : Potential V) (bound : LeftBound V z (Fintype.card C))
    (hk : ∀ c, 0 < (κ c).re) (he : LinearIndependent ℂ e)
    (hf : ∀ c, Solves V z (f c)) (hg : ∀ c, Solves V z (g c))
    (p : Incoming f κ e) (q : Incoming g κ e) (b : C) :
    (g b).f ∈ Submodule.span ℂ (Set.range (fun c => (f c).f)) := by
  obtain ⟨hu,eqn⟩ := classical_wave hV (hg b)
  obtain ⟨a,ha⟩ := spans_left hV bound hk he hf p hu
    (fun i => decays (hu i).1.continuous (hk b) (q b i)) eqn
  exact (Submodule.mem_span_range_iff_exists_fun ℂ).mpr ⟨a,ha.symm⟩

end Toda.Jost
