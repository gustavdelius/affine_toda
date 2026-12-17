import IntervalPoint
open Real Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L t : ℝ} {l : ℕ}
open scoped RealInnerProductSpace
variable {R : Type} [Fintype R] [DecidableEq R] {W : ℕ}
namespace Schedule
variable (b : Schedule L)

variable {J : Type} [Fintype J] (g : GasData J R 0)

theorem intervals : b.IntervalLimits g := by
  classical
  intro W u v l _ t ht hu
  refine ⟨fun x => if ∀ a, clockTime (x a) < t then insideLimit g L t u v x else 0,?_⟩
  filter_upwards [ae_interior 1 L l,ae_clock L t l,
    ae_distinct b.length (Fin.elim0 : Fin 0 → Point 1) (fun i => Fin.elim0 i) l]
    with x hx hc hd
  have he : Function.Injective x := by
    intro i j hij
    exact Sum.inl.inj (@hd (.inl i) (.inl j) hij)
  by_cases hi : ∀ a, clockTime (x a) < t
  · rw [ite_eq_left hi]
    exact b.inside_limit g ht hu u v hx he hi
  · rw [ite_eq_right hi]
    push Not at hi
    obtain ⟨a,ha⟩ := hi
    exact b.outside_limit g ht u v hx (hc a).1 (lt_of_le_of_ne ha (hc a).2.symm)

theorem all_densities : b.SlabDensities g :=
  b.densities_of_intervals g (b.intervals g)

theorem all_positive (hq : ∀ j, ‖g.charge j‖^2 < 4*π) : b.PositiveOrders g :=
  b.positive_of_gas g (b.gas_of_densities g hq (b.all_densities g))

end Schedule
end Toda.Cylinder.Sine
