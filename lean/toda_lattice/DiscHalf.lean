import TwistGas
open MeasureTheory Filter Topology Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

def potential (m : Mesh P L) (g : GasData J R 0) := source (rowB m g) (rowQ m g)

omit [DecidableEq R] in
theorem potential_cont (m : Mesh P L) (g : GasData J R 0) : Continuous (potential m g) := by
  unfold potential source vertex
  fun_prop

omit [DecidableEq R] in
theorem potential_bound (m : Mesh P L) (g : GasData J R 0) (x) :
    ‖potential m g x‖ ≤ rowMass m g :=
  source_bound (rowB_nonneg m g) _ _

def discHalf (m : Mesh P L) (g : GasData J R 0) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    Factor (Site 0 m.W × R) where
  f := fun x => Complex.exp ((z * potential m g x - (rowMass m g:ℂ))/2)
  cont := by have := potential_cont m g; fun_prop
  bound := by
    intro x
    rw [Complex.norm_exp,Real.exp_le_one_iff,Complex.div_ofNat_re,Complex.sub_re,Complex.ofReal_re]
    have hu := (Complex.re_le_norm (z * potential m g x)).trans_eq (norm_mul _ _)
    exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr
      (hu.trans ((mul_le_of_le_one_left (norm_nonneg _) hz).trans (potential_bound _ _ _)))) (by norm_num)

omit [DecidableEq R] in
theorem disc_square (m : Mesh P L) (g : GasData J R 0) {z : ℂ} (hz : ‖z‖ ≤ 1) (x) :
    (‖(discHalf m g hz).f x‖:ℂ)^2 =
    (Real.exp (-(∑ j, rowB m (balancedGas g) j)) : ℂ) *
      Complex.exp (phaseSource (twistB m g z) (rowQ m (balancedGas g)) x) := by
  simp only [discHalf]
  rw [twist_eq,twist_sum,Complex.norm_exp,Complex.div_ofNat_re,Complex.sub_re,
    Complex.ofReal_re,Complex.ofReal_exp,Complex.ofReal_exp,← Complex.exp_nat_mul,
    ← Complex.exp_add]
  unfold potential
  congr 1
  push_cast
  ring

theorem disc_bound (m : Mesh P L) (g : GasData J R 0) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖transferStep m.W R (discHalf m g hz)‖ ≤ ‖rowStep m (balancedGas g)‖ :=
  phase_compare (field_pos R 0 m.W).posSemidef (twist_bound m g hz)
    (rowB_nonneg m (balancedGas g)) (rowQ m (balancedGas g)) _ (disc_square m g hz)

omit [DecidableEq R] in
theorem disc_one (m : Mesh P L) (g : GasData J R 0) :
    discHalf m g (show ‖(1:ℂ)‖ ≤ 1 by simp) = halfRow m g := by
  suffices h : (discHalf m g (show ‖(1:ℂ)‖ ≤ 1 by simp)).f = (halfRow m g).f from
    (show ∀ e f : Factor (Site 0 m.W × R), e.f = f.f → e = f by
      rintro ⟨a,_,_⟩ ⟨c,_,_⟩ he
      change a = c at he
      subst c; rfl) _ _ h
  funext x
  change Complex.exp ((1 * source (rowB m g) (rowQ m g) x - (↑(∑ j, rowB m g j):ℂ))/2) =
    weight (fun j => rowB m g j / 2) (rowQ m g) x
  rw [weight,source,one_mul,Complex.ofReal_sum,← Finset.sum_sub_distrib,Finset.sum_div]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  push_cast
  ring

end Toda.OS
