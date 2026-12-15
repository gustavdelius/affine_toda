import ActivityTests
import TestSelection
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L) (g : GasData J R 0)

/-- Fixed orders at short reciprocal times, with two finite-mode endpoints. -/
def OrderLimits : Prop :=
  ∀ᶠ n in atTop, ∀ W V, ∀ (u : Field (Index W R)) (v : Field (Index V R)),
    ∀ l, ∃ c, Tendsto (fun i =>
      halfTerm ((b.rows R).probe g (dt n) (test v) (test u) i) l) atTop (𝓝 c)

theorem determined (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi) (h : b.OrderLimits g) :
    Determined ((b.rows R).step g) b.t := by
  filter_upwards [h] with n hn W V u v
  exact (b.rows R).probe_limit g hq (dt_pos n) _ _ (hn W V u v)

theorem select_grid (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi) :
    ∃ (f : ℕ → ℕ) (U : ℝ → H R →L[ℂ] H R), Tendsto f atTop atTop ∧
      GridLimit (((b.rows R).step g) ∘ f) (b.t ∘ f) U := by
  obtain ⟨f,hf,U,h0,hm⟩ := b.extract g hq
  let a := b.restrict f hf.tendsto_atTop
  have hp := (a.rows R).positive_times g hq symmetric (involution R)
    (fun _ => compatible) (a.free_compact R) hm
  exact ⟨f,U,hf.tendsto_atTop,hp.grid a.grow ((a.rows R).transfer_zero g hq (a.free_zero R)) h0⟩

theorem grid_of_orders (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi) (h : b.OrderLimits g) :
    ∃ U, GridLimit ((b.rows R).step g) b.t U := by
  apply (b.determined g hq h).full b.grow
  intro f hf
  exact (b.restrict f hf).select_grid g hq

theorem elements_of_grid {U : ℝ → H R →L[ℂ] H R}
    (h : GridLimit ((b.rows R).step g) b.t U) : (b.rows R).elements g U := by
  intro f k t hf _ _ ht x y
  exact tendsto_const_nhds.inner (h.strong f k (fun _ => x) t x hf ht tendsto_const_nhds)

end Toda.Cylinder.Sine.Schedule
