module

public import TodaFluctuation.FoldBounds
public import TodaFluctuation.JostSpan

/-! The λ derivative loses a factor of x at the incoming end. Taking
half the exponential rate still gives a square-integrable bound. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Filter Topology MeasureTheory
open Toda.Classical (wave)

variable {μ : ℝ}

theorem tangent_half (hm : 0 < μ) (c d : ℂ) :
    Tendsto (fun x : ℝ => Complex.exp (-((μ/2:ℝ):ℂ)*x) * tangent c d μ x) atBot (𝓝 0) := by
  have e (x : ℝ) : Complex.exp (-((μ/2:ℝ):ℂ)*x) * R μ x = R (μ/2) x := by
    rw [R, R, ← Complex.exp_add]
    push_cast
    ring_nf
  have p (x : ℝ) : Complex.exp (-((μ/2:ℝ):ℂ)*x) * tangent c d μ x =
      (((x:ℂ)*R (μ/2) x) / tau c d μ x +
        c/(2*(μ:ℂ)) * ((R (μ/2) x * R μ x) / tau c d μ x)) * (-(2*(μ:ℂ))⁻¹) := by
    rw [← e, tangent, head]
    ring
  have h := tau_left hm c d
  have l := (xR_left (half_pos hm)).div h one_ne_zero
  have r := (((R_left (half_pos hm)).mul (R_left hm)).div h one_ne_zero).const_mul
    (c/(2*(μ:ℂ)))
  simp_rw [p]
  simpa only [zero_mul, zero_div, mul_zero, zero_add] using!
    (l.add r).mul_const (-(2*(μ:ℂ))⁻¹)

theorem modeTangent_left_L2 {n a : ℕ} [NeZero (2*n)] {ξ : ℂ} (hm : 0 < μ)
    (reg : Regular n a ξ μ) (j : ZMod (2*n)) :
    MemLp (modeTangent a ξ μ j) 2 Domain.leftMeasure := by
  have cf := modeTangent_cont reg j
  apply Jost.decays (κ := ↑(μ/2:ℝ)) (a := 0) cf (half_pos hm)
  have e (i : ZMod (2*n)) :=
    (tangent_half hm (C a ξ i) (D n a ξ)).const_mul (wave n i)
  simp_rw [modeTangent, mul_sub, mul_left_comm (Complex.exp _)]
  simpa only [mul_zero, sub_zero] using! (e j).sub (e (j-1))

end Toda.Folded
