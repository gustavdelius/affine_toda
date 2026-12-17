module

public import Mathlib.Analysis.Convolution
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.Analysis.Normed.Operator.Mul

/-! Positive-time convolution turns a semigroup law in a Banach algebra
into the resolvent moment identities. No commutativity is needed. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open MeasureTheory Set
variable {A : Type*} [NormedRing A] [NormedAlgebra ℝ A] [CompleteSpace A]
variable {V : ℝ → A}

theorem power_step (law : ∀ t u : ℝ, 0 < t → 0 < u → V (t+u) = V t * V u)
    (hv : IntegrableOn V (Ioi 0)) {w W : ℝ → ℝ}
    (hw : IntegrableOn (fun t => w t • V t) (Ioi 0)) (hW : ∀ x, (∫ t in (0:ℝ)..x, w t) = W x) :
    IntegrableOn (fun x => W x • V x) (Ioi 0) ∧
    (∫ x in Ioi (0:ℝ), W x • V x) =
      (∫ x in Ioi (0:ℝ), w x • V x) * (∫ x in Ioi (0:ℝ), V x) := by
  let L := ContinuousLinearMap.mul ℝ A
  let g (x : ℝ) := ∫ t in (0:ℝ)..x, L (w t • V t) (V (x-t))
  have e : EqOn g (fun x => W x • V x) (Ioi 0) := by
    intro x hx
    change 0 < x at hx
    change g x = W x • V x
    rw [← hW,← intervalIntegral.integral_smul_const]
    unfold g
    rw [intervalIntegral.integral_of_le hx.le,intervalIntegral.integral_of_le hx.le,
      integral_Ioc_eq_integral_Ioo,integral_Ioc_eq_integral_Ioo]
    refine setIntegral_congr_fun measurableSet_Ioo fun t ht => ?_
    change (w t • V t) * V (x-t) = _
    rw [smul_mul_assoc,← law t (x-t) ht.1 (sub_pos.mpr ht.2),show t+(x-t) = x by ring]
  have i : IntegrableOn g (Ioi 0) :=
    (integrable_indicator_iff measurableSet_Ioi).mp (integrable_posConvolution hw hv L)
  refine ⟨i.congr_fun e measurableSet_Ioi,?_⟩
  exact (setIntegral_congr_fun measurableSet_Ioi e.symm).trans (integral_posConvolution hw hv L)

theorem second_moment (law : ∀ t u : ℝ, 0 < t → 0 < u → V (t+u) = V t * V u)
    (hv : IntegrableOn V (Ioi 0)) :
    IntegrableOn (fun t => t^2 • V t) (Ioi 0) ∧
    (∫ t in Ioi (0:ℝ), t^2 • V t) = (2:ℝ) • (∫ t in Ioi (0:ℝ), V t)^3 := by
  have p := power_step (w := fun _ => 1) (W := fun t => t) law hv
    (by simpa only [one_smul] using hv) (fun x => by simp)
  simp only [one_smul] at p
  have q := power_step (w := fun t => t) (W := fun t => t^2/2) law hv p.1
    (fun x => by rw [integral_id]; norm_num)
  have e : (fun t => t^2 • V t) = fun t => (2:ℝ) • ((t^2/2:ℝ) • V t) := by
    funext t
    rw [smul_smul,mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)]
  rw [e]
  refine ⟨Integrable.smul (2:ℝ) q.1,?_⟩
  rw [integral_smul,q.2,p.2,pow_succ,sq]

end Toda.Gauss
