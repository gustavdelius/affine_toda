module

public import TodaSector.Geometry
public import TodaSector.RectComparison
public import TodaSector.FourierPolynomial

/-! Trace comparison at one common resolvent point suffices. The heat weight absorbs the polynomial loss. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

variable [SecondCountableTopology E] {B : E →ₗ.[ℂ] E} {w : ℂ}
variable (s : Sectorial A α v) (r : Sectorial B α v)
  (ha : a < α) (hc : v < c) (hp : 0 < c) (ht : 0 < t)
  (x : -w ∈ A.resolventSet) (y : -w ∈ B.resolventSet)
  (h : Summable (R B w - R A w).singularValue)

include s r ha hc hp ht x y h

theorem relative_contour {f : ℂ → ℂ} (e : ∀ z ∈ frame a c, Schatten.trace (R B z - R A z) = f z) :
    Schatten.HasTrace (contour (first B t) a c - contour (first A t) a c)
      (contour (fun z => weight t z * f z) a c) := by
  let M := (min (α-a) (c-v))⁻¹
  let N := (R B w - R A w).nuclearENorm.toReal
  let m := fun z : ℂ => Real.exp (-t*z.re) * ((1 + ‖z-w‖ * M)^2 * N)
  have q (z : ℂ) (hz : z ∈ frame a c) :
      (R B z - R A z).nuclearENorm ≠ ⊤ ∧
      (R B z - R A z).nuclearENorm.toReal ≤ (1+‖z-w‖*M)^2 * N := by
    obtain ⟨i,j⟩ := frame_bound s ha hc hz
    obtain ⟨k,l⟩ := frame_bound r ha hc hz
    exact comparison k i y x l j ((R B w - R A w).nuclearENorm_ne_top_iff_summable.mpr h)
  have a₁ := side_first (t := t) s ha hc
  have b₁ := side_first (t := t) r ha hc
  rw [← contour_sub (ray_first r hc ht) (ray_first s hc ht) b₁ a₁]
  refine trace_contour (m := m) hp (fun u hu =>
    Integrable.sub (ray_first r hc ht u hu) (ray_first s hc ht u hu)) (b₁.sub a₁) ?_ ?_ ?_ ?_
  · intro z hz
    rw [first,first,← smul_sub,← e z hz]
    exact trace_smul _ (Schatten.trace_of_summable
      ((R B z - R A z).nuclearENorm_ne_top_iff_summable.mp (q z hz).1))
  · intro z hz
    rw [first,first,← smul_sub,ContinuousLinearMap.nuclearENorm_smul,ENNReal.toReal_mul,
      toReal_eNorm,weight_norm]
    exact mul_le_mul_of_nonneg_left (q z hz).2 (Real.exp_pos _).le
  · intro u
    unfold m
    simpa using
      polynomial_int w a u M N ht
  · unfold m
    fun_prop

end Toda.Sector
