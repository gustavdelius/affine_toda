module

public import TodaSector.Primitive

/-! An integration by parts on the half-strip. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
  {F G H : ℂ → E} {a c : ℝ}

omit [CompleteSpace E] in
theorem contour_smul (k : ℂ) (F : ℂ → E) (a c : ℝ) :
    contour (fun z => k • F z) a c = k • contour F a c := by
  simp only [contour,ray,vertical,integral_smul,intervalIntegral.integral_smul,smul_sub]
  rw [smul_comm I k]

omit [CompleteSpace E] in
theorem contour_sub
    (i : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => F (x + y * I)) (Ioi a))
    (j : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => G (x + y * I)) (Ioi a))
    (v : IntervalIntegrable (fun y : ℝ => F (a + y * I)) volume (-c) c)
    (w : IntervalIntegrable (fun y : ℝ => G (a + y * I)) volume (-c) c) :
    contour (fun z => F z - G z) a c = contour F a c - contour G a c := by
  have p : c ≤ |-c| := by rw [abs_neg]; exact le_abs_self _
  have q := le_abs_self c
  unfold contour ray vertical
  rw [integral_sub (i _ p) (j _ p),integral_sub (i _ q) (j _ q),
    intervalIntegral.integral_sub v w,smul_sub]
  abel

theorem contour_eq_of_derivative {t : ℂ} (hc : 0 < c)
    (d : ∀ z : ℂ, z.re ≤ a ∨ c ≤ |z.im| → HasDerivAt F (H z - t • F z) z)
    (iF : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => F (x + y * I)) (Ioi a))
    (iH : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => H (x + y * I)) (Ioi a))
    (l : ∀ y : ℝ, c ≤ |y| → Tendsto (fun x : ℝ => F (x + y * I)) atTop (𝓝 0))
    (vF : IntervalIntegrable (fun y : ℝ => F (a + y * I)) volume (-c) c)
    (vH : IntervalIntegrable (fun y : ℝ => H (a + y * I)) volume (-c) c) :
    contour H a c = t • contour F a c := by
  have s (y : ℝ) (hy : c ≤ |y|) :
      IntegrableOn (fun x : ℝ => t • F (x + y * I)) (Ioi a) := Integrable.smul t (iF y hy)
  have r : IntervalIntegrable (fun y : ℝ => t • F (a + y * I)) volume (-c) c := vF.smul t
  have p := primitive (D := fun z => H z - t • F z) hc d
    (fun y hy => Integrable.sub (iH y hy) (s y hy)) l (vH.sub r)
  rw [contour_sub (G := fun z => t • F z) iH s vH r,contour_smul] at p
  exact sub_eq_zero.mp p

theorem contour_map {B : Type} [NormedAddCommGroup B] [NormedSpace ℂ B] [CompleteSpace B]
    (T : E →L[ℂ] B) (hc : 0 < c)
    (iF : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => F (x + y * I)) (Ioi a))
    (vF : IntervalIntegrable (fun y : ℝ => F (a + y * I)) volume (-c) c) :
    T (contour F a c) = contour (fun z => T (F z)) a c := by
  have p : c ≤ |-c| := by rw [abs_neg,abs_of_pos hc]
  unfold contour ray vertical
  rw [map_sub,map_sub,map_smul,← T.intervalIntegral_comp_comm vF,
    ← T.integral_comp_comm (iF _ p),← T.integral_comp_comm (iF _ (le_abs_self c))]

end Toda.Sector
