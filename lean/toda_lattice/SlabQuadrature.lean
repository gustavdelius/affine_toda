import FiniteVolume
open Finset Filter Topology MeasureTheory Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN.Mesh
variable {L : ℝ} {n : ℕ} {J R : Type} [Fintype J] [Fintype R]
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

abbrev Sites (m : Mesh 1 L) (n : ℕ) := Fin n → Site m.T m.W

def quadrature (m : Mesh 1 L) (f : Sites m n → ℝ) (x : Fin n → Point 1) :=
  ∑ u, (m.box u).indicator (fun _ => f u) x

theorem quadrature_integrable (m : Mesh 1 L) (f : Sites m n → ℝ) :
    Integrable (m.quadrature f) (area 1 L n) :=
  integrable_finsetSum _ (fun u _ => (integrable_const _).indicator (m.box_meas u))

theorem quadrature_integral (m : Mesh 1 L) (f : Sites m n → ℝ) :
    (∫ x, m.quadrature f x ∂area 1 L n) = (m.a^2)^n * ∑ u, f u := by
  unfold quadrature
  rw [integral_finsetSum _ (fun u _ => (integrable_const _).indicator (m.box_meas u)),mul_sum]
  exact sum_congr rfl fun u _ => by
    rw [integral_indicator_const _ (m.box_meas u),m.box_size,smul_eq_mul]

theorem quadrature_eq (m : Mesh 1 L) (f : Sites m n → ℝ) (x : Fin n → Point 1) :
    m.quadrature f x =
      (m.box (m.locate ∘ x)).indicator (fun _ => f (m.locate ∘ x)) x := by
  unfold quadrature
  apply sum_eq_single_of_mem _ (mem_univ _)
  intro u _ hu
  apply Set.indicator_of_notMem
  intro hx
  exact hu (funext (fun i => (m.unique (u i) (x i) (Set.mem_univ_pi.mp hx i)).symm))

theorem quadrature_bound (m : Mesh 1 L) (g : GasData J R 0) (f : Sites m n → ℝ)
    {B : ℝ} (hb : ∀ u, ‖f u‖ ≤ B * g.density (m.pairs Fin.elim0 u))
    (x : Fin n → Point 1) :
    ‖m.quadrature f x‖ ≤ B * ‖m.step g Fin.elim0 n x‖ := by
  rw [quadrature_eq,step_eq]
  by_cases hx : x ∈ m.box (m.locate ∘ x)
  · rw [Set.indicator_of_mem hx,Set.indicator_of_mem hx,Real.norm_eq_abs (g.density _),
      abs_of_nonneg (g.density_nn _)]
    exact hb _
  · rw [Set.indicator_of_notMem hx,Set.indicator_of_notMem hx,norm_zero,mul_zero]

end Toda.NN.Mesh
