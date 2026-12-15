import PeriodicValue
import InteriorLimit
import IntervalCriterion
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

def insideValue (t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1) (i : ℕ) :=
  (∑ j : Fin l → J, ((∏ a, g.activity (j a)) * b.periodicValue g x j i) *
    b.fullRatio t u v x (g.charge ∘ j) i) / l.factorial

def insideLimit (L t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1) :=
  (∑ j : Fin l → J, ((∏ a, g.activity (j a)) * periodicLimit g L x j) *
    ratioLimit L t u v x (g.charge ∘ j)) / l.factorial

set_option maxHeartbeats 500000 in
theorem inside_limit (ht : 0 < t) (hu : t < 1/2) (u v : Field (Index W R))
    {x : Fin l → Point 1} (hx : ∀ a, interiorPoint L (x a)) (hd : Function.Injective x)
    (hi : ∀ a, clockTime (x a) < t) :
    Tendsto (fun i => b.values g t u v l i (b.points x i)) atTop
      (𝓝 (insideLimit g L t u v x)) := by
  have he : Tendsto (b.insideValue g t u v x) atTop (𝓝 (insideLimit g L t u v x)) := by
    unfold insideValue insideLimit
    apply Tendsto.div_const
    apply tendsto_finsetSum
    intro j _
    exact ((b.periodic_limit g hx hd j).const_mul (∏ a, g.activity (j a))).mul
      (b.ratio_limit ht hu u v (g.charge ∘ j) hx hi)
  refine he.congr' ?_
  filter_upwards [b.wide W,eventually_all.mpr (fun a => b.inside ht hu (hx a) (hi a))]
    with i hw hin
  unfold values insideValue
  rw [dite_eq_left hw]
  unfold intervalDensity
  apply congrArg (fun y : ℝ => y / (l.factorial:ℝ))
  apply Finset.sum_congr rfl
  intro j _
  exact congrArg (fun z => ((∏ a, g.activity (j a)) * b.periodicValue g x j i) * z)
    (b.ratio_eq t u v x (g.charge ∘ j) i hw hin)

theorem outside_limit (ht : 0 < t) (u v : Field (Index W R))
    {x : Fin l → Point 1} (hx : ∀ a, interiorPoint L (x a))
    {a : Fin l} (ha : clockTime (x a) < 1) (hs : t < clockTime (x a)) :
    Tendsto (fun i => b.values g t u v l i (b.points x i)) atTop (𝓝 0) := by
  refine tendsto_const_nhds.congr' ?_
  filter_upwards [b.wide W,b.outside ht (hx a) ha hs] with i hw hi
  have he : (∏ j, copies (sample b.t t i) (b.points x i j).1.val / 2) = 0 := by
    apply Finset.prod_eq_zero (Finset.mem_univ a)
    change copies (sample b.t t i) (b.atSite (x a) i).1.val / 2 = 0
    rw [copies_out hi,zero_div]
  unfold values
  rw [dite_eq_left hw]
  unfold intervalDensity speciesTerm slabRatio
  rw [he]
  simp

end Schedule
end Toda.Cylinder.Sine
