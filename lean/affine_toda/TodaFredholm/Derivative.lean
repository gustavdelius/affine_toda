module

public import TodaFredholm.Linearize
public import TodaFredholm.Hilbert

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Schatten (trace trace_of_summable)
variable {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  [SecondCountableTopology F] {U : E →L[ℂ] F} {V : F →L[ℂ] E} {D : ℂ → E →L[ℂ] E} {w : ℂ}

omit [SecondCountableTopology E] in
theorem sandwich_deriv (u : HS U) (v : HS V) (c : ContinuousAt D w) (d : D w = 1) :
    HasDerivAt (fun z => Det.detOneAdd ((z-w) • ((U.comp (D z)).comp V)))
      (trace (U.comp V)) w := by
  obtain ⟨C,_,b⟩ := hs_bound u v
  let H := fun z => (U.comp (D z)).comp V
  have s (z) : Summable (H z).singularValue := hs_product (hs_right _ u) v
  have a : ContinuousAt (fun z => trace (H z)) w := by
    rw [ContinuousAt,tendsto_iff_dist_tendsto_zero]
    have p : Tendsto (fun z => C * ‖D z - D w‖) (𝓝 w) (𝓝 0) := by
      simpa using (tendsto_const_nhds (x := C)).mul (c.tendsto.sub_const (D w)).norm
    apply squeeze_zero (fun _ => dist_nonneg) _ p
    intro z
    have t := Sector.trace_sub (trace_of_summable (s z)) (trace_of_summable (s w))
    have e : H z - H w = (U.comp (D z - D w)).comp V := by
      ext1 x
      simp [H]
    rw [dist_eq_norm,← t.value]
    exact (trace_bound t.singular).trans (by rw [e]; exact b _)
  have p := first_deriv (H := H) s (fun z => b (D z)) (continuousAt_const.mul c.norm) a
  unfold H at p
  rw [d] at p
  exact p

end Toda.Fred
