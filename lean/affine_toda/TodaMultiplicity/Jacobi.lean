module

public import TodaMultiplicity.CircleCoupling
public import TodaMultiplicity.Projection
public import TodaFredholm.AtomJacobi

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Fred
variable {K : E →L[ℂ] E} {w : ℂ}

def coupling (K : E →L[ℂ] E) (z : ℂ) := Det.detOneAdd (z • K)

theorem scaled_class (h : Summable K.singularValue) (z : ℂ) : Summable (z • K).singularValue :=
  (Sector.trace_smul z (Schatten.trace_of_summable h)).singular

/-- Linearize at w. The family is entire even when K has a kernel. -/
theorem coupling_trace (h : Summable K.singularValue) (a : IsUnit (1 + w • K)) :
    Schatten.HasTrace (-invR K w) (logDeriv (coupling K) w) := by
  let T := Ring.inverse (1 + w • K)
  have l : (1 + w • K) * T = 1 := Ring.mul_inverse_cancel _ a
  have r : T * (1 + w • K) = 1 := Ring.inverse_mul_cancel _ a
  have e : (fun z : ℂ => Det.detOneAdd (w • K + (z-w) • K)) = coupling K := by
    funext z
    rw [← add_smul,show w + (z-w) = z by ring,coupling]
  have d := jacobi (scaled_class h w) h l r w
  rw [e] at d
  have s := (-(T.comp K)).nuclearENorm_ne_top_iff_summable.mpr (neg_comp_class h T)
  rw [ContinuousLinearMap.nuclearENorm_neg] at s
  rw [d,invR,neg_neg]
  exact Schatten.trace_of_summable ((T.comp K).nuclearENorm_ne_top_iff_summable.mp s)

theorem coupling_projection (h : Summable K.singularValue) (z : ℂ) :
    ∀ᶠ ρ in 𝓝[>] (0:ℝ), Count (fun u v => u = -K (v + z • u)) (invR K) (coupling K) z ρ := by
  refine projection_count (inv_resolves h z)
    (analyticAt_const (v := (0 : E →L[ℂ] E))) (inv_meromorphic h z) ?_ ?_
    (coupling_entire h z (mem_univ _)).meromorphicAt ?_
  · filter_upwards [coupling_discrete h z] with y hy
    rw [zero_sub]
    exact coupling_trace h hy
  · filter_upwards [coupling_discrete h z] with y hy
    simpa only [zero_sub] using inv_bound h hy
  · exact (coupling_discrete h z).mono fun y hy => (det_unit (scaled_class h y)).mpr hy

end Toda.Mult
