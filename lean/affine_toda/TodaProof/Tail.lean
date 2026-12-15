module

public import TodaAnalysis.HalfLines
public import TodaAnalysis.Schrodinger
public import Mathlib.LinearAlgebra.Basis.VectorSpace
public import Mathlib.Topology.Algebra.Module.FiniteDimension
public import Mathlib.Analysis.Normed.Ring.Lemmas
public import Mathlib.Analysis.SpecialFunctions.Exp

/-! Separation of asymptotic modes, allowing equal real growth rates and
distinct oscillatory parts. The scalar projection kills all other leading
directions. Their errors after division by the fastest mode tend to zero. -/
@[expose] public section
noncomputable section
namespace Toda.Asymptotic
open Filter Topology MeasureTheory Complex Toda.Domain

variable {C ι : Type*} {κ : C → ℂ} {e : C → ι → ℂ} {f : C → FieldVec ι}

private theorem projection (he : LinearIndependent ℂ e) (b : C) :
    ∃ P : (ι → ℂ) →ₗ[ℂ] ℂ, P (e b) = 1 ∧ ∀ c, c ≠ b → P (e c) = 0 := by
  classical
  obtain ⟨L,hL⟩ := (Finsupp.linearCombination ℂ e).exists_leftInverse_of_injective
    (linearIndependent_iff_ker.mp he)
  have at_e (c : C) : L (e c) = Finsupp.single c 1 := by
    simpa using LinearMap.congr_fun hL (Finsupp.single c 1)
  refine ⟨(Finsupp.lapply b).comp L, ?_, fun c h => ?_⟩
  · change L (e b) b = 1
    rw [at_e, Finsupp.single_eq_same]
  · change L (e c) b = 0
    rw [at_e, Finsupp.single_eq_of_ne h.symm]

variable [Fintype ι]

private theorem project_mem (P : (ι → ℂ) →ₗ[ℂ] ℂ) (g : FieldVec ι)
    (l : ∀ i, MemLp (g i) 2 rightMeasure) :
    MemLp (fun x => P (fun i => g i x)) 2 rightMeasure := by
  classical
  let s := fun i j : ι => if i = j then (1 : ℂ) else 0
  have eq (x : ℝ) : P (fun i => g i x) = ∑ i, g i x * P (s i) := by
    have v : (fun i => g i x) = ∑ i, g i x • s i := by
      funext j
      simp [Finset.sum_apply, s]
    rw [v, map_sum]
    simp only [map_smul, smul_eq_mul]
  simp_rw [eq]
  exact memLp_finsetSum Finset.univ (f := fun i x => g i x * P (s i))
    (fun i _ => (l i).mul_const _)

private theorem small_exp {z : ℂ} (h : z.re ≤ 0) :
    ∀ᶠ x : ℝ in atTop, ‖exp (z * x)‖ ≤ 1 := by
  filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx
  rw [norm_exp, Real.exp_le_one_iff, mul_re, ofReal_re, ofReal_im, mul_zero, sub_zero]
  exact mul_nonpos_of_nonpos_of_nonneg h hx

private theorem no_growth {z b : ℂ} {g : ℝ → ℂ} (hz : 0 < z.re)
    (l : MemLp g 2 rightMeasure)
    (lim : Tendsto (fun x : ℝ => exp (-z * x) * g x) atTop (𝓝 b)) :
    b = 0 := by
  by_contra hb
  have pos : 0 < ‖b‖ / 2 := half_pos (norm_pos_iff.mpr hb)
  obtain ⟨A,hA⟩ := eventually_atTop.mp ((lim.norm.eventually
    (lt_mem_nhds (show ‖b‖ / 2 < ‖b‖ from half_lt_self (norm_pos_iff.mpr hb)))).and
      (small_exp (z := -z) (by simpa using hz.le)))
  let μ := volume.restrict (Set.Ioi (max A 0))
  have ll : MemLp g 2 μ :=
    l.mono_measure (Measure.restrict_mono_set _ (Set.Ioi_subset_Ioi (le_max_right _ _)))
  have cc : MemLp (fun _ : ℝ => ‖b‖ / 2) 2 μ := by
    apply ll.of_le aestronglyMeasurable_const
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    obtain ⟨hu,hv⟩ := hA x ((le_max_left A 0).trans (le_of_lt hx))
    rw [Real.norm_of_nonneg pos.le]
    rw [norm_mul] at hu
    exact hu.le.trans (mul_le_of_le_one_left (norm_nonneg _) hv)
  have lt := ((memLp_const_iff (by norm_num) (by norm_num)).mp cc).resolve_left pos.ne'
  simp [μ, Measure.restrict_apply, Real.volume_Ioi] at lt

variable [Fintype C]

/-- Some scalar projection has a nonzero leading coefficient at a maximal
occupied real rate. -/
theorem dominant (he : LinearIndependent ℂ e)
    (h : ∀ c i, Tendsto (fun x : ℝ => exp (-(κ c) * x) * f c i x) atTop (𝓝 (e c i)))
    (a : C → ℂ) (d : C) (hd : a d ≠ 0) :
    ∃ b : C, a b ≠ 0 ∧ ∃ P : (ι → ℂ) →ₗ[ℂ] ℂ,
      Tendsto (fun x : ℝ => exp (-(κ b) * x) *
        P (fun i => (∑ c, a c • f c) i x)) atTop (𝓝 (a b)) := by
  classical
  let s := Finset.univ.filter fun c => a c ≠ 0
  obtain ⟨b,hb,hm⟩ := s.exists_max_image (fun c => (κ c).re)
    ⟨d,Finset.mem_filter.mpr ⟨Finset.mem_univ _,hd⟩⟩
  obtain ⟨P,hP,hQ⟩ := projection he b
  refine ⟨b,(Finset.mem_filter.mp hb).2,P,?_⟩
  have t (c : C) : Tendsto (fun x : ℝ => exp (-(κ c) * x) * P (fun i => f c i x))
      atTop (𝓝 (P (e c))) := by
    have u : Tendsto (fun x : ℝ => exp (-(κ c) * x) • (fun i => f c i x))
        atTop (𝓝 (e c)) := tendsto_pi_nhds.mpr (h c)
    simpa only [Function.comp_def, map_smul, smul_eq_mul] using
      (P.continuous_of_finiteDimensional.tendsto (e c)).comp u
  have single (c : C) : Tendsto (fun x : ℝ => a c * (exp (-(κ b) * x) * P (fun i => f c i x)))
      atTop (𝓝 (if c = b then a b else 0)) := by
    by_cases hc : c = b
    · subst c
      simpa only [ite_true, hP, mul_one] using (t b).const_mul (a b)
    rw [ite_eq_right hc]
    by_cases ha : a c = 0
    · simp [ha]
    have bound : (κ c - κ b).re ≤ 0 := by
      rw [sub_re, sub_nonpos]
      exact hm c (Finset.mem_filter.mpr ⟨Finset.mem_univ _,ha⟩)
    have tc := t c
    rw [hQ c hc] at tc
    have v := isBoundedUnder_le_mul_tendsto_zero
      (f := fun x : ℝ => exp ((κ c - κ b)*x)) ⟨1, eventually_map.mpr (small_exp bound)⟩ tc
    have w := v.const_mul (a c)
    simpa only [← mul_assoc (exp _) (exp _) _, ← exp_add,
      show ∀ x : ℂ, (κ c - κ b)*x + -(κ c)*x = -(κ b)*x by intro x; ring, mul_zero] using w
  have sum := tendsto_finsetSum Finset.univ (fun c _ => single c)
  have eq (x : ℝ) : (fun i => (∑ c, a c • f c) i x) = ∑ c, a c • (fun i => f c i x) := by
    funext i
    simp only [Finset.sum_apply, Pi.smul_apply]
  simp only [eq, map_sum, map_smul, smul_eq_mul, Finset.mul_sum]
  simp only [Finset.sum_ite_eq', Finset.mem_univ, ite_true] at sum
  refine sum.congr' (Eventually.of_forall fun x => Finset.sum_congr rfl fun c _ => ?_)
  exact mul_left_comm _ _ _

theorem left_independent (he : LinearIndependent ℂ e)
    (h : ∀ c i, Tendsto (fun x : ℝ => exp (-(κ c) * x) * f c i x) atBot (𝓝 (e c i))) :
    LinearIndependent ℂ f := by
  apply Fintype.linearIndependent_iff.mpr
  intro a ha d
  by_contra hd
  let g := fun c i (x : ℝ) => f c i (-x)
  have u (c i) : Tendsto (fun x : ℝ => exp (-(-κ c) * x) * g c i x) atTop (𝓝 (e c i)) := by
    simpa only [g, Function.comp_def, ofReal_neg, mul_neg, neg_mul, neg_neg] using
      (h c i).comp tendsto_neg_atTop_atBot
  obtain ⟨b,hb,P,t⟩ := dominant (κ := fun c => -κ c) he u a d hd
  have v : ∑ c, a c • g c = 0 := by
    funext i x
    simpa only [g, Finset.sum_apply, Pi.smul_apply, Pi.zero_apply] using
      congrFun (congrFun ha i) (-x)
  simp only [v, Pi.zero_apply, show (fun _ : ι => (0:ℂ)) = 0 from rfl, map_zero, mul_zero] at t
  exact hb (tendsto_nhds_unique t tendsto_const_nhds)

theorem right_independent (he : LinearIndependent ℂ e)
    (h : ∀ c i, Tendsto (fun x : ℝ => exp (-(κ c) * x) * f c i x) atTop (𝓝 (e c i)))
    (hk : ∀ c, 0 < (κ c).re) (a : C → ℂ)
    (l : ∀ i, MemLp ((∑ c, a c • f c) i) 2 rightMeasure) : ∀ c, a c = 0 := by
  intro d
  by_contra hd
  obtain ⟨b,hb,P,t⟩ := dominant he h a d hd
  exact hb (no_growth (hk b) (project_mem P _ l) t)

end Toda.Asymptotic
