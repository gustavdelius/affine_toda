module

public import TodaContinuum.GreenBeam

/-! Scalar cut values as a free wave plus a Green correction. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Complex Set MeasureTheory Filter Topology Toda.Wronskian
variable {A : ℝ} {C : Type*} [DecidableEq C] {κ : C → ℂ} {P Y Z : C → ℝ → ℂ}

def wl (κ : C → ℂ) (P Y : C → ℝ → ℂ) (i b : C) (t s : ℝ) :=
  if s < t then exp (κ i*t) * (out κ P i s s * Y b s) -
    exp (-κ i*t) * (out κ P i s (-s) * Y b s) else 0

def er (κ : C → ℂ) (P Z : C → ℝ → ℂ) (i b : C) (t s : ℝ) :=
  if s < t then 0 else exp (-κ i*t) * (Z b s * inc κ P i s s) -
    exp (κ i*t) * (Z b s * inc κ P i s (-s))

theorem front_int (A t : ℝ) {f : ℝ → ℂ} (c : Continuous f) :
    Integrable (fun s => if s < t then f s else 0) (box A) :=
  (show Integrable f (box A) from c.integrableOn_Icc).indicator measurableSet_Iio

theorem back_int (A t : ℝ) {f : ℝ → ℂ} (c : Continuous f) :
    Integrable (fun s => if s < t then 0 else f s) (box A) := by
  have h := (show Integrable f (box A) from c.integrableOn_Icc).indicator
    (measurableSet_Iio (a := t)).compl
  apply h.congr
  filter_upwards with s
  by_cases e : s < t
  · rw [indicator_of_notMem (show s ∉ (Iio t)ᶜ from not_not.mpr e),ite_eq_left e]
  rw [indicator_of_mem (show s ∈ (Iio t)ᶜ from e),ite_eq_right e]

theorem west_read (κ : C → ℂ) (p : Bump A P) (y : ∀ i, Continuous (Y i)) (b i : C) (t : ℝ) :
    (westWave A κ P Y b).f i t = exp (κ i*t) * (1 : Matrix C C ℂ) i b +
      ∫ s, wl κ P Y i b t s ∂box A := by
  have cp := p.c
  have I := front_int A t (f := fun s => out κ P i s s * Y b s) (by unfold out; fun_prop)
  have J := front_int A t (f := fun s => out κ P i s (-s) * Y b s) (by unfold out; fun_prop)
  simp only [westWave,beam,lp,lm,front,mul_add,mul_neg]
  rw [add_assoc,← sub_eq_add_neg,← integral_const_mul,← integral_const_mul,
    ← integral_sub (I.const_mul _) (J.const_mul _)]
  congr 1
  apply integral_congr_ae
  filter_upwards with s
  unfold wl
  split <;> simp

theorem east_read (κ : C → ℂ) (p : Bump A P) (z : ∀ i, Continuous (Z i)) (b i : C) (t : ℝ) :
    beam (-κ i) (rm A κ P Z i b) (rp A κ P Z i b) t = exp (-κ i*t) * (1 : Matrix C C ℂ) b i +
      ∫ s, er κ P Z i b t s ∂box A := by
  have cp := p.c
  have I := back_int A t (f := fun s => Z b s * inc κ P i s s) (by unfold inc; fun_prop)
  have J := back_int A t (f := fun s => Z b s * inc κ P i s (-s)) (by unfold inc; fun_prop)
  simp only [beam,rm,rp,back,mul_add,mul_neg,neg_neg]
  rw [add_assoc,← sub_eq_add_neg,← integral_const_mul,← integral_const_mul,
    ← integral_sub (I.const_mul _) (J.const_mul _)]
  congr 1
  apply integral_congr_ae
  filter_upwards with s
  unfold er
  split <;> simp

end Toda.Green
