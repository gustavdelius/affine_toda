module

public import TodaResolvent.PaisGreen
public import TodaResolvent.PaisHolomorphic

/-! Kernel on the product of position and the intermediate fiber.
Spectral regularity is joint in the two positions. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory
variable {C F : Type*} [Fintype C] [DecidableEq C]
  {κ : ℂ → C → ℂ} {U : Set ℂ} {V₁ : ℝ → Matrix C F ℂ} {V₂ : ℝ → Matrix F C ℂ}

def kernel (κ : ℂ → C → ℂ) (V₁ : ℝ → Matrix C F ℂ) (V₂ : ℝ → Matrix F C ℂ)
    (z : ℂ) (s t : ℝ × F) := Pais.birman (κ z) V₁ V₂ s.1 t.1 s.2 t.2

theorem entries (κ : ℂ → C → ℂ) (V₁ : ℝ → Matrix C F ℂ) (V₂ : ℝ → Matrix F C ℂ)
    (z : ℂ) (s t : ℝ × F) :
    kernel κ V₁ V₂ z s t = ∑ c, V₂ s.1 s.2 c * Pais.green (κ z c) s.1 t.1 * V₁ t.1 c t.2 := by
  rw [kernel,Pais.birman,Matrix.mul_apply]
  simp only [Matrix.mul_diagonal]

omit [Fintype C] [DecidableEq C] in
theorem nonzero {k : ℂ} (h : 0 < k.re) : 2 * k ≠ 0 :=
  mul_ne_zero two_ne_zero (fun e => by simp [e] at h)

theorem kernel_diff (hd : ∀ c, DifferentiableOn ℂ (fun z => κ z c) U)
    (hk : ∀ z ∈ U, ∀ c, 0 < (κ z c).re) (s t : ℝ × F) :
    DifferentiableOn ℂ (fun z => kernel κ V₁ V₂ z s t) U := by
  simp_rw [entries]
  refine DifferentiableOn.fun_sum fun c _ => DifferentiableOn.mul_const ?_ _
  refine DifferentiableOn.const_mul ?_ _
  exact ((hd c).neg.mul_const _).cexp.fun_div ((hd c).const_mul 2)
    (fun z hz => nonzero (hk z hz c))

theorem kernel_cont [TopologicalSpace F] (hd : ∀ c, DifferentiableOn ℂ (fun z => κ z c) U)
    (hk : ∀ z ∈ U, ∀ c, 0 < (κ z c).re)
    (p : ∀ c, Continuous (fun t : ℝ × F => V₂ t.1 t.2 c))
    (q : ∀ c, Continuous (fun t : ℝ × F => V₁ t.1 c t.2)) :
    ContinuousOn (fun t : ℂ × (ℝ × F) × (ℝ × F) => kernel κ V₁ V₂ t.1 t.2.1 t.2.2)
      (U ×ˢ Set.univ) := by
  simp_rw [entries]
  refine continuousOn_finsetSum _ fun c _ => ?_
  have r : ContinuousOn (fun t : ℂ × (ℝ × F) × (ℝ × F) => κ t.1 c) (U ×ˢ Set.univ) :=
    (hd c).continuousOn.comp continuous_fst.continuousOn (fun _ h => h.1)
  have g : ContinuousOn (fun t : ℂ × (ℝ × F) × (ℝ × F) =>
      Pais.green (κ t.1 c) t.2.1.1 t.2.2.1) (U ×ˢ Set.univ) := by
    have b : Continuous (fun t : ℂ × (ℝ × F) × (ℝ × F) =>
        ((|t.2.1.1 - t.2.2.1|:ℝ) : ℂ)) := by fun_prop
    exact (r.neg.mul b.continuousOn).cexp.div (continuousOn_const.mul r)
      (fun t ht => nonzero (hk _ ht.1 c))
  exact (((p c).comp continuous_snd.fst).continuousOn.mul g).mul
    ((q c).comp continuous_snd.snd).continuousOn

end Toda.Minor
