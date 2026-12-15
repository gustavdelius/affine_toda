import Thermal
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open Toda.Transfer Real
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R]

def signedCharge (q : J → Field R) : J ⊕ J → Field R := Sum.elim q (fun j => -q j)
def splitMass (w : J → ℝ) : J ⊕ J → ℝ := Sum.elim (fun j => w j/2) (fun j => w j/2)

def balancedGas (g : GasData J R 0) : GasData (J ⊕ J) R 0 where
  activity := splitMass g.activity
  charge := signedCharge g.charge
  external := Fin.elim0
  nonneg := by
    intro j
    cases j <;> exact div_nonneg (g.nonneg _) (by norm_num)

omit [Fintype J] [Fact (0 < P)] in
theorem signed_norm (q : J → Field R) (j : J) :
    ‖signedCharge q (.inr j)‖ = ‖q j‖ := norm_neg _

theorem split_sum (m : Mesh P L) (g : GasData J R 0) :
    ∑ j, m.activities (balancedGas g) j = ∑ j, m.activities g j := by
  simp only [Mesh.activities,activity,Mesh.fugacity,wickFugacity,wickFactor,balancedGas,
    Fintype.sum_prod_type,Fintype.sum_sum_type,splitMass,signedCharge,Sum.elim_inl,Sum.elim_inr,
    norm_neg,← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro l _
  ring

theorem pair_real (b : ℝ) (u : ℂ) :
    ((b/2:ℝ):ℂ) * (u-1) + ((b/2:ℝ):ℂ) * (conj u-1) =
      (((b:ℂ) * (u-1)).re : ℂ) := by
  apply Complex.ext <;> simp; ring

def halfRow (m : Mesh P L) (g : GasData J R 0) :=
  multiplier m.a (n := fun _ : J => 1) (fun _ => zero_le_one)
    (z := fun i => m.fugacity g (0,i)) (fun i => wick_nonneg _ _ (fun _ => g.nonneg) (0,i))
    g.charge

theorem split_row (m : Mesh P L) (g : GasData J R 0) (x : Field (Site 0 m.W × R)) :
    (halfRow m (balancedGas g)).f x = (‖(halfRow m g).f x‖ : ℂ) := by
  simp only [halfRow,multiplier,half,weight,Complex.norm_exp,Complex.ofReal_exp]
  apply congrArg Complex.exp
  simp only [Fintype.sum_prod_type,Fintype.sum_sum_type,Complex.re_sum,Complex.ofReal_sum,
    atSites,vertex_local,Mesh.fugacity,activity,wickFugacity,wickFactor,balancedGas,
    splitMass,signedCharge,Sum.elim_inl,Sum.elim_inr,norm_neg,vertex_neg,← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro l _
  rw [← pair_real]
  have he (a b c : ℝ) : a * 1 * (b / 2 * c) / 2 = a * 1 * (b*c) / 2 / 2 := by ring
  rw [he]

end Toda.OS
