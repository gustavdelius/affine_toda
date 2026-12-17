module

public import TodaGeneration.FreeScalar
public import Mathlib.Analysis.Distribution.SchwartzSpace.Deriv

/-! Each Schwartz function is in the range of the free scalar resolvent.
The source is s times the function minus its second derivative. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal
open Toda.FreeMode (H)

variable {s : ℝ} {R : H →L[ℂ] H} {h : ℕ} [NeZero h]

theorem Solves.schwartz (r : Solves s R) (f : SchwartzMap ℝ ℂ) :
    f.toLp 2 volume ∈ Set.range R := by
  let g := SchwartzMap.derivCLM ℝ ℂ f
  let w := SchwartzMap.derivCLM ℝ ℂ g
  have d : H2 f g w :=
    ⟨f.memLp 2 volume,g.memLp 2 volume,w.memLp 2 volume,
      weak_deriv f.hasDerivAt g.continuous,weak_deriv g.hasDerivAt w.continuous⟩
  let q := (s:ℂ) • f - w
  let u : State (ZMod 1) := fun _ => f.toLp 2 volume
  let y : State (ZMod 1) := fun _ => q.toLp 2 volume
  have e : Graph 0 (-(s:ℂ)) u y := by
    refine ⟨fun _ => f,fun _ => g,fun _ => w,fun _ => d,fun _ => f.coeFn_toLp 2 volume,
      fun i => ?_⟩
    filter_upwards [q.coeFn_toLp 2 volume] with x hx
    change w x = applyV (0 : Heat.Potential 1) (fun _ => f) i x - (-(s:ℂ)) * f x - q.toLp 2 volume x
    rw [hx]
    simp [applyV,q]
  exact ⟨q.toLp 2 volume,congrFun ((r.graph u y).mp e) 0⟩

theorem Solves.dense (r : Solves s R) : DenseRange R := by
  have d : DenseRange (SchwartzMap.toLpCLM ℝ ℂ 2 (volume : Measure ℝ)) :=
    SchwartzMap.denseRange_toLpCLM (by norm_num)
  refine Dense.mono ?_ d
  rintro _ ⟨f,rfl⟩
  exact r.schwartz f

end Toda.Generation
