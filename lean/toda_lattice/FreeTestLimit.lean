import HeatLimit
import FreeTests
open Filter Topology Real Toda.NN Toda.Transfer Toda.OS Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {W : ℕ} {R : Type} [Fintype R] [DecidableEq R] (b : Schedule L)

def freeElement (L t : ℝ) (u v : Field (Index W R)) : ℝ :=
  exp (t * (Fintype.card R * logProduct L)) *
    exp (∑ j, exp (-(t * frequency L j.1.val)) * v j * u j)

theorem test_limit {k : ℕ → ℕ} {t : ℝ}
    (ht : Tendsto (fun i => (k i:ℝ)*dt (b.t i)) atTop (𝓝 t)) (u v : Field (Index W R)) :
    Tendsto (fun i => inner ℂ (test u) (((b.rows R).base i ^ k i) (test v))) atTop
      (𝓝 (freeElement L t u v:ℂ)) := by
  let a := fun i => dt (b.t i)
  let d := fun i (j : Index W R) =>
    exp (-((k i:ℝ)*a i * (dispersion (frequency L j.1.val) (a i) / a i)))
  have hd (j : Index W R) : Tendsto (fun i => d i j) atTop
      (𝓝 (exp (-(t * frequency L j.1.val)))) :=
    (ht.mul (b.mode_limit j.1.val)).neg.rexp
  have hs := tendsto_finsetSum (Finset.univ : Finset (Index W R)) fun j _ =>
    ((hd j).mul_const (v j)).mul_const (u j)
  refine (((b.norm_limit R ht).mul hs.rexp).ofReal).congr' ?_
  filter_upwards [b.wide W] with i hi
  let m := (b.rows R).m i
  have hw : W ≤ m.W := hi
  have he (j : Index W R) : d i j = r (widen hw R j) ^ k i := by
    have ha : 0 < a i := dt_pos _
    rw [r,decay,rate_eq m,← exp_nat_mul]
    change exp _ = exp ((k i:ℝ) * -dispersion (frequency L j.1.val) (a i))
    congr 1
    field_simp
  refine Eq.trans ?_ (test_matrix m hw (k i) u v).symm
  simp only [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Pi.star_apply,star_trivial,
    times,he]
  rfl

end Toda.Cylinder.Sine.Schedule
