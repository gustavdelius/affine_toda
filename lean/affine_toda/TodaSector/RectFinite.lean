module

public import TodaSector.Base
public import Mathlib.Analysis.Complex.CauchyIntegral
public import Mathlib.Tactic.Abel

/-! Finite boxes avoiding the spectral strip. The vertical ends of the
two outer rectangles avoid the singular region separately. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Complex Filter Set MeasureTheory
open scoped Topology Interval
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {F : ℂ → E} {a b c y : ℝ}

def cross (F : ℂ → E) (b a v : ℝ) := ∫ x : ℝ in b..a, F (x + v * I)

def side (F : ℂ → E) (x l u : ℝ) := I • ∫ t : ℝ in l..u, F (x + t * I)

theorem box {l u : ℝ} (p : ∀ z : ℂ, z.re ∈ [[b,a]] → z.im ∈ [[l,u]] → DifferentiableAt ℂ F z) :
    cross F b a l - cross F b a u + side F a l u - side F b l u = 0 := by
  refine Complex.integral_boundary_rect_eq_zero_of_differentiableOn F ⟨b,l⟩ ⟨a,u⟩ ?_
  intro z hz
  exact (p z hz.1 hz.2).differentiableWithinAt

theorem shift_contour
    (h : b ≤ a)
    (d : ∀ z : ℂ, z.re ≤ a ∨ c ≤ |z.im| → DifferentiableAt ℂ F z)
    (i : ∀ u : ℝ, c ≤ |u| → IntegrableOn (fun x : ℝ => F (x + u * I)) (Ioi b))
    : contour F a c = contour F b c := by
  have e : cross F b a (-c) - cross F b a c + vertical F a c - vertical F b c = 0 :=
    box (F := F) (b := b) (a := a) (l := -c) (u := c) (by
      intro z hz _
      rw [uIcc_of_le h] at hz
      exact d z (.inl hz.2))
  have t (u : ℝ) (hu : c ≤ |u|) : ray F b u - ray F a u = cross F b a u :=
    intervalIntegral.integral_Ioi_sub_Ioi (i u hu) h
  rw [← t _ (le_abs_self c),← t (-c) (by rw [abs_neg]; exact le_abs_self c)] at e
  symm
  unfold contour
  rw [← sub_eq_zero,← e]
  abel

theorem two_boxes {x : ℝ} (hy : c ≤ y)
    (d : ∀ z : ℂ, c ≤ |z.im| → DifferentiableAt ℂ F z) :
    (cross F b x c - cross F b x y) + (cross F b x (-y) - cross F b x (-c)) +
      (side F x c y + side F x (-y) (-c)) = side F b c y + side F b (-y) (-c) := by
  have p := box (F := F) (b := b) (a := x) (l := c) (u := y) (by
    intro z _ hz
    rw [uIcc_of_le hy] at hz
    exact d z (hz.1.trans (le_abs_self _)))
  have q := box (F := F) (b := b) (a := x) (l := -y) (u := -c) (by
    intro z _ hz
    rw [uIcc_of_le (neg_le_neg hy)] at hz
    have p : c ≤ -z.im := by simpa only [neg_neg] using neg_le_neg hz.2
    exact d z (p.trans (neg_le_abs _)))
  rw [← sub_eq_zero]
  calc
    _ = (cross F b x c - cross F b x y + side F x c y - side F b c y) +
        (cross F b x (-y) - cross F b x (-c) + side F x (-y) (-c) - side F b (-y) (-c)) := by abel
    _ = 0 := by rw [p,q,zero_add]

end Toda.Sector
