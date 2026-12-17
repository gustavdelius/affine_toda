import Species

open Finset MeasureTheory Toda.Cylinder
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

/-- Geometric data for a cylinder quadrature. The union may omit strips
next to the walls. The locator is arbitrary outside the cells. -/
structure Mesh (P L : ℝ) [Fact (0 < P)] where
  T : ℕ
  W : ℕ
  a : ℝ
  pos : 0 < a
  time : ((T:ℝ)+1)*a = P
  space : ((W:ℝ)+2)*a = L
  cell : Site T W → Set (Point P)
  locate : Point P → Site T W
  unique : ∀ u x, x ∈ cell u → locate x = u
  meas : ∀ u, MeasurableSet (cell u)
  size : ∀ u, (cylinder P L).real (cell u) = a^2
  close : ∀ x y, x ∈ cell (locate x) → y ∈ cell (locate y) →
    distance x y ≤ periodicDist a (locate x) (locate y) + 2*a

variable {P L : ℝ} [Fact (0 < P)] {M N : ℕ} {J R : Type} [Fintype J] [Fintype R]

namespace Mesh

variable (m : Mesh P L) (g : GasData J R M) (v : Fin M → Point P)

def box (u : Fin N → Site m.T m.W) := Set.univ.pi (fun i => m.cell (u i))

theorem box_meas (u : Fin N → Site m.T m.W) : MeasurableSet (m.box u) :=
  MeasurableSet.pi Set.countable_univ (fun _ _ => m.meas _)

theorem box_size (u : Fin N → Site m.T m.W) :
    (area P L N).real (m.box u) = (m.a^2)^N := by
  rw [Measure.real, box, area, Measure.pi_pi, ENNReal.toReal_prod]
  change (∏ i, (cylinder P L).real (m.cell (u i))) = _
  simp [m.size]

def pairs (u : Fin N → Site m.T m.W) : Pairs N M :=
  let s := Sum.elim u (m.locate ∘ v)
  fun i j => green m.T m.W (s i) (s j)

def latticeTerm (n : ℕ) :=
  (m.a^2)^n * ∑ u : Fin n → Site m.T m.W, g.density (m.pairs v u)

def step : Density P := fun n x =>
  ∑ u : Fin n → Site m.T m.W, (m.box u).indicator (fun _ => g.density (m.pairs v u)) x

instance (P L : ℝ) [Fact (0 < P)] (n : ℕ) : IsFiniteMeasure (area P L n) := by
  unfold area
  infer_instance

theorem step_integrable (n : ℕ) : Integrable (m.step g v n) (area P L n) :=
  integrable_finsetSum _ (fun u _ => (integrable_const _).indicator (m.box_meas u))

theorem integrate_step (n : ℕ) : term L (m.step g v) n = m.latticeTerm g v n := by
  unfold term step latticeTerm
  rw [integral_finsetSum _ (fun u _ => (integrable_const _).indicator (m.box_meas u)), mul_sum]
  apply sum_congr rfl
  intro u _
  rw [integral_indicator_const _ (m.box_meas u), m.box_size, smul_eq_mul]

theorem step_eq (x : Fin N → Point P) :
    m.step g v N x = (m.box (m.locate ∘ x)).indicator
      (fun _ => g.density (m.pairs v (m.locate ∘ x))) x := by
  unfold step
  apply sum_eq_single_of_mem _ (mem_univ _)
  intro u _ hu
  apply Set.indicator_of_notMem
  intro hx
  apply hu
  exact funext (fun i => (m.unique (u i) (x i) (Set.mem_univ_pi.mp hx i)).symm)

end Mesh
end Toda.NN
