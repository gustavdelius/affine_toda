import EndSource
import WickDensity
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

variable {J : Type} (g : GasData J R 0)

def periodicValue (x : Fin l → Point 1) (j : Fin l → J) (i : ℕ) :=
  g.weightAt j (((b.rows R).m i).pairs Fin.elim0 (b.points x i))

def periodicLimit (L : ℝ) (x : Fin l → Point 1) (j : Fin l → J) :=
  exp (-(∑ a, ∑ c ∈ Finset.univ.erase a, continuumGreen L (x a) (x c) *
    ⟪g.charge (j a),g.charge (j c)⟫) / 2)

theorem periodic_limit {x : Fin l → Point 1} (hx : ∀ a, interiorPoint L (x a))
    (hd : Function.Injective x) (j : Fin l → J) :
    Tendsto (b.periodicValue g x j) atTop (𝓝 (periodicLimit g L x j)) := by
  have ht := (b.rows R).period
  have ha := fun i => dt_pos (b.t i)
  have hz := (b.rows R).small
  have hk := square_off_diagonal ha ht b.space hz (green_limit ha ht b.space hz)
  have he (i : ℕ) : b.periodicValue g x j i =
      wickInteraction (green (b.t i) (b.w i)) (b.points x i) (g.charge ∘ j) :=
    (periodic_weight ((b.rows R).m i) g (b.points x i) j).symm
  rw [funext he]
  unfold periodicLimit wickInteraction
  apply Tendsto.rexp
  apply Tendsto.div_const
  apply Tendsto.neg
  apply tendsto_finsetSum
  intro a _
  apply tendsto_finsetSum
  intro c hc
  exact (hk _ _ (hx a) (hx c) (hd.ne (Finset.mem_erase.mp hc).1.symm)).mul_const _

end Schedule
end Toda.Cylinder.Sine
