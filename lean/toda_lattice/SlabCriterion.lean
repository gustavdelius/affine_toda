import SlabCoefficient
import SlabDominated
open Filter Topology MeasureTheory Toda.NN Toda.OS Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L) (g : GasData J R 0)

/-- A pointwise test. Constants are allowed to depend on the order,
time and the endpoint modes. No convergence of integrals is required. -/
def SlabDensities : Prop :=
  ∀ᶠ n in atTop, ∀ W, ∀ (u v : Field (Index W R)), ∀ l : ℕ, 0 < l →
    ∃ (f : ∀ i, Mesh.Sites ((b.rows R).m i) l → ℝ)
      (F : (Fin l → Point 1) → ℝ) (B : ℝ), 0 ≤ B ∧
      (∀ᶠ i in atTop, b.gasOrder g (dt n) u v l i =
        (((b.rows R).m i).a^2)^l * ∑ x, f i x) ∧
      (∀ᶠ i in atTop, ∀ x, ‖f i x‖ ≤ B * g.density (((b.rows R).m i).pairs Fin.elim0 x)) ∧
      ∀ᵐ x ∂area 1 L l, Tendsto (fun i => f i (((b.rows R).m i).locate ∘ x))
        atTop (𝓝 (F x))

theorem gas_of_densities (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    (h : b.SlabDensities g) : b.GasLimits g := by
  filter_upwards [h] with n hn W u v l hl
  obtain ⟨f,F,B,hB,he,hb,ht⟩ := hn W u v l hl
  exact ⟨_,(b.dominated_slab g hq f hB hb ht).congr' (he.mono fun _ hi => hi.symm)⟩

theorem grid_of_densities (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    (h : b.SlabDensities g) : ∃ U, GridLimit ((b.rows R).step g) b.t U :=
  b.grid_of_orders g hq (b.all_orders g (b.positive_of_gas g (b.gas_of_densities g hq h)))

end Toda.Cylinder.Sine.Schedule
