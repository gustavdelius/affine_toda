import Distinct

open Finset Filter Topology
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda

variable {J R : Type} [Fintype J] [Fintype R] {N M : ℕ}
abbrev Labels (N M : ℕ) := Fin N ⊕ Fin M
abbrev Pairs (N M : ℕ) := Labels N M → Labels N M → ℝ

structure GasData (J R : Type) [Fintype R] (M : ℕ) where
  activity : J → ℝ
  nonneg : ∀ j, 0 ≤ activity j
  charge : J → Field R
  external : Fin M → Field R

namespace GasData
variable (g : GasData J R M)

def charges (j : Fin N → J) : Labels N M → Field R :=
  Sum.elim (g.charge ∘ j) g.external

def weightAt (j : Fin N → J) (C : Pairs N M) :=
  Real.exp (-(∑ i, ∑ l ∈ univ.erase i, C i l * ⟪g.charges j i, g.charges j l⟫) / 2)

def density (C : Pairs N M) :=
  (∑ j : Fin N → J, (∏ i, g.activity (j i)) * g.weightAt j C) / N.factorial

theorem density_nn (C : Pairs N M) : 0 ≤ g.density C := by
  unfold density
  exact div_nonneg (sum_nonneg (fun _ _ => mul_nonneg
    (prod_nonneg fun _ _ => g.nonneg _) (Real.exp_pos _).le)) (by positivity)

theorem density_le (C : Pairs N M) {H : ℝ} (h : ∀ j, g.weightAt j C ≤ H) :
    ‖g.density C‖ ≤ (∑ j, g.activity j) ^ N * H / N.factorial := by
  rw [Real.norm_eq_abs, abs_of_nonneg (g.density_nn _), density]
  have he : (∑ j : Fin N → J, ∏ i, g.activity (j i)) = (∑ j, g.activity j) ^ N := by
    simpa using (Fintype.prod_sum (fun (_ : Fin N) (j : J) => g.activity j)).symm
  rw [← he, sum_mul]
  exact div_le_div_of_nonneg_right (sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (h j)
    (prod_nonneg fun _ _ => g.nonneg _)) (by positivity)

theorem density_limit (C : ℕ → Pairs N M) (G : Pairs N M)
    (h : ∀ i j, i ≠ j → Tendsto (fun k => C k i j) atTop (𝓝 (G i j))) :
    Tendsto (fun k => g.density (C k)) atTop (𝓝 (g.density G)) := by
  unfold density
  apply Tendsto.div_const
  apply tendsto_finsetSum
  intro j _
  apply tendsto_const_nhds.mul
  unfold weightAt
  apply Tendsto.rexp
  apply Tendsto.div_const
  apply Tendsto.neg
  apply tendsto_finsetSum
  intro i _
  apply tendsto_finsetSum
  intro l hl
  exact (h i l (mem_erase.mp hl).1.symm).mul_const _

theorem empty_density (g : GasData J R 0) (C : Pairs 0 0) : g.density C = 1 := by
  simp [density, weightAt, Labels]

end GasData
end Toda
