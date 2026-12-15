module

public import TodaSector.Edges
public import TodaSector.Rect
public import TodaSector.FourierMajorant

/-! Deform the absolutely convergent vertical integral to the half-strip. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

variable (s : Strip A α v) (l : Left A) (ha : a < α) (hc : v < c) (ht : 0 < t)
include s l

theorem side_int (hb : b < α) :
    Integrable (fun y : ℝ => second A t (b+y*I)) := by
  refine line_integrable (v := v) (K := Real.exp (-t*b)) (sub_pos.mpr hb)
    (side_cont fun z h => second_diff (outside s l (sub_pos.mpr hb) (.inl (by linarith))) t) ?_
  intro y r hr h
  simpa using (second_bound (t := t) (z := b+y*I) s l hr (by simpa using h))

include ha hc ht
theorem deform_second (hp : 0 < c) (hb : b ≤ a) :
    Tendsto (fun y : ℝ => -vertical (second A t) b y) atTop (𝓝 (contour (second A t) a c)) := by
  have m (z : ℂ) (hz : c ≤ |z.im|) :
      ‖second A t z‖ ≤ Real.exp (-t*z.re) * (1 * ((|z.im|-v)⁻¹)^2) := by
    rw [one_mul]
    exact second_bound s l (sub_pos.mpr (hc.trans_le hz)) (.inr le_rfl)
  obtain ⟨p,q⟩ := ray_limit (b := b) ht hc m
  exact deform hb hp (fun z h => second_diff (region s l ha hc h) t) (second_int s l hc ht)
    (right_limit ht hp (fun _ => second_edge s l hc)) p q

end Toda.Sector
