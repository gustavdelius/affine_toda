module

public import TodaSector.RectFinite

/-! Deformation to a downward vertical line by two outer rectangles.
The right ends run only above and below the spectral strip. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Complex Filter Set MeasureTheory
open scoped Topology Interval
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {F : ℂ → E} {a b c y : ℝ}

theorem outer_sides
    (d : ∀ z : ℂ, c ≤ |z.im| → DifferentiableAt ℂ F z)
    (i : ∀ u : ℝ, c ≤ |u| → IntegrableOn (fun x : ℝ => F (x + u * I)) (Ioi b))
    (r : ∀ u : ℝ, c ≤ u → Tendsto (fun x : ℝ =>
      (I • ∫ t : ℝ in c..u, F (x + t * I)) +
      (I • ∫ t : ℝ in -u..-c, F (x + t * I))) atTop (𝓝 0))
    (hy : c ≤ y) :
    (ray F b c - ray F b y) + (ray F b (-y) - ray F b (-c)) =
      side F b c y + side F b (-y) (-c) := by
  have p (u : ℝ) (hu : c ≤ |u|) :
      Tendsto (fun x => cross F b x u) atTop (𝓝 (ray F b u)) :=
    intervalIntegral_tendsto_integral_Ioi b (i u hu) tendsto_id
  have sy : c ≤ |y| := hy.trans (le_abs_self y)
  have sc : c ≤ |c| := le_abs_self c
  have q := (((p c sc).sub (p y sy)).add
      ((p (-y) (by rwa [abs_neg])).sub (p (-c) (by rwa [abs_neg])))).add (r y hy)
  rw [add_zero] at q
  refine tendsto_nhds_unique q ?_
  exact tendsto_const_nhds.congr' (Eventually.of_forall fun x =>
    (two_boxes (b := b) (x := x) hy d).symm)

theorem split_vertical (p : ∀ z : ℂ, z.re = b → DifferentiableAt ℂ F z) :
    vertical F b y = side F b (-y) (-c) + vertical F b c + side F b c y := by
  have d : Continuous (fun t : ℝ => F (b + t * I)) := by
    apply continuous_iff_continuousAt.mpr
    intro t
    exact (p _ (by simp : ((b:ℂ) + t * I).re = b)).continuousAt.comp (f := fun t : ℝ => (b:ℂ) + t * I) (x := t)
      (show ContinuousAt (fun t : ℝ => (b:ℂ) + t * I) t by fun_prop)
  unfold side vertical
  rw [← smul_add,← smul_add,
    intervalIntegral.integral_add_adjacent_intervals (d.intervalIntegrable _ _) (d.intervalIntegrable _ _),
    intervalIntegral.integral_add_adjacent_intervals (d.intervalIntegrable _ _) (d.intervalIntegrable _ _)]

theorem deform
    (h : b ≤ a) (_hc : 0 < c)
    (d : ∀ z : ℂ, z.re ≤ a ∨ c ≤ |z.im| → DifferentiableAt ℂ F z)
    (i : ∀ u : ℝ, c ≤ |u| → IntegrableOn (fun x : ℝ => F (x + u * I)) (Ioi b))
    (r : ∀ u : ℝ, c ≤ u → Tendsto (fun x : ℝ =>
      (I • ∫ t : ℝ in c..u, F (x + t * I)) +
      (I • ∫ t : ℝ in -u..-c, F (x + t * I))) atTop (𝓝 0))
    (l : Tendsto (fun u : ℝ => ray F b u) atTop (𝓝 0))
    (m : Tendsto (fun u : ℝ => ray F b (-u)) atTop (𝓝 0)) :
    Tendsto (fun u : ℝ => -vertical F b u) atTop (𝓝 (contour F a c)) := by
  rw [shift_contour h d i]
  have q := (l.sub m).const_add (contour F b c)
  rw [sub_zero,add_zero] at q
  refine q.congr' ?_
  filter_upwards [eventually_ge_atTop c] with u hu
  have e := outer_sides (fun z hz => d z (.inr hz)) i r hu
  rw [split_vertical (c := c) (fun z hz => d z (.inl (hz.le.trans h)))]
  unfold contour
  calc
    _ = -(ray F b c - ray F b u + (ray F b (-u) - ray F b (-c))) - vertical F b c := by abel
    _ = _ := by rw [e]; abel

end Toda.Sector
