import BlankLog
import OrderedSum
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]
open Finset Toda.NN Toda.OS Toda.Transfer
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J : Type} [Fintype J] {l k : ℕ}
  (m : Mesh 1 L) (g : GasData J R 0)

omit [Fintype J] in
theorem periodic_weight (x : Fin l → Site m.T m.W) (j : Fin l → J) :
    wickInteraction (green m.T m.W) x (g.charge ∘ j) =
      g.weightAt j (m.pairs Fin.elim0 x) := by
  have hw := wick_cancel (green m.T m.W)
    (Sum.elim x (m.locate ∘ (Fin.elim0 : Fin 0 → Point 1))) (g.charges j)
  simp only [Fintype.prod_sum_type,Fintype.sum_sum_type,Fintype.prod_empty,Fintype.sum_empty,
    mul_one,add_zero] at hw
  rw [← wick_cancel]
  exact hw

def vacuumTerm (u v : Field (Index m.W R)) (k : ℕ) :=
  ‖reference m R‖ ^ k * exp ⟪u,propagate k v⟫

def slabRatio (u v : Field (Index m.W R)) (k : ℕ) (x : Fin l → Site m.T m.W)
    (q : Fin l → Field R) :=
  (∏ i, copies k (x i).1.val / 2) * vacuumTerm m u v k *
    exp (ends u v k x q + imageLog x q)

def speciesTerm (u v : Field (Index m.W R)) (k : ℕ) (x : Fin l → Site m.T m.W)
    (j : Fin l → J) :=
  ((∏ i, g.activity (j i)) * g.weightAt j (m.pairs Fin.elim0 x)) *
    slabRatio m u v k x (g.charge ∘ j)

def intervalDensity (u v : Field (Index m.W R)) (k : ℕ) (x : Fin l → Site m.T m.W) :=
  (∑ j : Fin l → J, speciesTerm m g u v k x j) / l.factorial

omit [Fintype J] [DecidableEq R] in
theorem choice_factor (k : ℕ) (x : Site m.T m.W) (j : J) :
    choiceWeight m g k (x,j) = 2 * m.a^2 * (copies k x.1.val / 2) * g.activity j *
      wickFactor (green m.T m.W) (0,x.2) (g.charge j) := by
  simp only [choiceWeight,rowIndex,rowB,activity,Mesh.fugacity,wickFugacity]
  ring

omit [Fintype J] in
theorem charged_expansion (u v : Field (Index m.W R)) (k : ℕ) (x : Fin l → Site m.T m.W)
    (j : Fin l → J) :
    expansion (blank k) u v (markOf m g ∘ (fun i => (x i,j i))) =
      ⟪u,propagate k v⟫ + ends u v k x (g.charge ∘ j) - openEnergy x (g.charge ∘ j) / 2 :=
  blank_expansion u v k x (g.charge ∘ j)

omit [Fintype J] in
theorem charged_term (u v : Field (Index m.W R)) (k : ℕ) (x : Fin l → Site m.T m.W)
    (j : Fin l → J) :
    contribution m g (blank k) u v k (fun i => (x i,j i)) =
      (2*m.a^2)^l * speciesTerm m g u v k x j := by
  have he := wick_open x (g.charge ∘ j)
  rw [periodic_weight] at he
  simp only [Function.comp_apply] at he
  rw [contribution,charged_expansion,duration_blank,speciesTerm,slabRatio,vacuumTerm,
    sub_eq_add_neg,← neg_div,exp_add,exp_add,exp_add]
  simp only [choice_factor,prod_mul_distrib,prod_const,card_univ,Fintype.card_fin]
  linear_combination (2*m.a^2)^l * (∏ i, copies k (x i).1.val / 2) *
    (∏ i, g.activity (j i)) * ‖reference m R‖ ^ k * exp ⟪u,propagate k v⟫ *
    exp (ends u v k x (g.charge ∘ j)) * he

end Toda.Cylinder.Sine
