module

public import TodaContinuum.GreenBeam

/-! Inhomogeneous scalar equations for the two frames. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Complex Set MeasureTheory Filter Topology Toda.Wronskian
variable {A : ℝ} {C : Type*} [DecidableEq C] {κ : C → ℂ} {P Y Z : C → ℝ → ℂ}

theorem west_ode (p : Bump A P) (y : ∀ b, Continuous (Y b)) (k : ∀ b, κ b ≠ 0)
    (b i : C) (t : ℝ) :
    HasDerivAt ((westWave A κ P Y b).f i) ((westWave A κ P Y b).d i t) t ∧
    HasDerivAt ((westWave A κ P Y b).d i)
      (κ i ^ 2 * (westWave A κ P Y b).f i t + P i t * Y b t) t := by
  have cp := p.c
  have d := (front_deriv (A := A) (f := fun y => out κ P i y y * Y b y)
    (by unfold out; fun_prop) (fun s hs => by simp [out,p.off i s hs]) t).const_add
      ((1 : Matrix C C ℂ) i b)
  have e := (front_deriv (A := A) (f := fun y => out κ P i y (-y) * Y b y)
    (by unfold out; fun_prop) (fun s hs => by simp [out,p.off i s hs]) t).neg
  have r := beam_d (u := lp A κ P Y i b) (v := lm A κ P Y i b) (k := κ i)
    (a := P i t * Y b t / (2*κ i)) d e
    (by rw [out,neg_mul,exp_neg]; field_simp)
    (by simp only [out,ofReal_neg,neg_mul,mul_neg,neg_neg,exp_neg]; field_simp)
  rw [mul_div_cancel₀ _ (mul_ne_zero two_ne_zero (k i))] at r
  exact r

theorem east_ode (p : Bump A P) (z : ∀ b, Continuous (Z b)) (k : ∀ b, κ b ≠ 0)
    (b i : C) (t : ℝ) :
    HasDerivAt ((eastWave A κ P Z b).f i) ((eastWave A κ P Z b).d i t) t ∧
    HasDerivAt ((eastWave A κ P Z b).d i)
      (κ i ^ 2 * (eastWave A κ P Z b).f i t + P i t * (2 * κ b * Z b t)) t := by
  have cp := p.c
  have d := (back_deriv (A := A) (f := fun y => Z b y * inc κ P i y y)
    (by unfold inc; fun_prop) (fun s hs => by simp [inc,p.off i s hs]) t).const_add
      ((1 : Matrix C C ℂ) b i)
  have e := (back_deriv (A := A) (f := fun y => Z b y * inc κ P i y (-y))
    (by unfold inc; fun_prop) (fun s hs => by simp [inc,p.off i s hs]) t).neg
  have r := beam_d (u := rm A κ P Z i b) (v := rp A κ P Z i b) (k := -κ i)
    (a := -(P i t * Z b t)) d e
    (by rw [inc,neg_mul,exp_neg]; field_simp)
    (by rw [inc,neg_neg,ofReal_neg,mul_neg (κ i),exp_neg]; field_simp)
  refine ⟨r.1.const_mul _,(r.2.const_mul (κ b / κ i)).congr_deriv ?_⟩
  simp only [eastWave,neg_sq]
  field_simp [k i]

theorem cut (A : ℝ) (κ : C → ℂ) (P Y Z : C → ℝ → ℂ) (k : ∀ b, κ b ≠ 0) :
    Cut κ P P (box A) Y Z (westWave A κ P Y) (eastWave A κ P Z) := by
  constructor
  · intro b i
    simp only [westWave,beam,ofReal_zero,mul_zero,exp_zero,one_mul]
    rfl
  · intro b i
    simp only [westWave,slope,ofReal_zero,mul_zero,exp_zero,one_mul]
    rfl
  · intro b i
    simp only [eastWave,beam,ofReal_zero,mul_zero,exp_zero,one_mul]
    rfl
  · intro b i
    simp only [eastWave,slope,ofReal_zero,mul_zero,exp_zero,one_mul]
    change κ b / κ i * (-κ i * (rneg κ P (box A) Z i b - rpos κ P (box A) Z i b)) = _
    field_simp [k i]
    ring

end Toda.Green
