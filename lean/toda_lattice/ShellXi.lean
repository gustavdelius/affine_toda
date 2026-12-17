import ShellMetric
import ShellGreen
import ShellWeight
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

variable [Fact (0 < P)] {R J : Type} [Fintype R] [Fintype J]
    (m : Mesh P L) (g : GasData J R 0)

theorem term_le_xi (N : ℕ) :
    m.latticeTerm g Fin.elim0 N ≤ latticeXi m g Fin.elim0 := by
  classical
  have hb : ∀ i, 0 ≤ m.activities g i := activity_nonneg m.a
    (n := fun _ : J => 1) (fun _ => zero_le_one)
    (z := m.fugacity g) (wick_nonneg _ _ (fun _ j => g.nonneg j))
  have hs : Summable (fun i => m.latticeTerm g Fin.elim0 i) := by
    simp_rw [Mesh.order_eq]
    exact (absolute_convergence (field_pos R m.T m.W).posSemidef hb _ _).of_norm.mul_left _
  exact hs.le_tsum N (fun i _ => m.lattice_nonneg g Fin.elim0 i)

def prefactor (j : Fin (n+1) → J) (P L b : ℝ) :=
  g.coeff j * exp (-(loss (g.charges j) (errorCost P L b (spanFactor n)))/2)

omit [Fintype J] in
theorem prefactor_pos (hg : ∀ i, 0 < g.activity i) (j : Fin (n+1) → J) (P L b : ℝ) :
    0 < prefactor g j P L b := by
  exact mul_pos (div_pos (prod_pos (fun _ _ => hg _)) (by positivity)) (exp_pos _)

theorem mesh_charge (j : Fin (n+1) → J)
    (hd : 2*(n:ℝ) ≤ deficit (g.charge ∘ j)/(4*π))
    {b : ℝ} (hb : 0 < b) (hp : b ≤ P) (hqa : b ≤ q*m.a) (haq : q*m.a ≤ 1)
    (ht : 2*q ≤ m.T+1) (hw : 4*q ≤ m.W+1) (hk : 0 < k)
    (hq : (n+1)*(2*k) ≤ q) (p : Code n q k) :
    prefactor g j P L b * (1/(k*m.a))^(2*n) ≤
    g.density (m.pairs Fin.elim0 (sites ht hw hk hq p)) := by
  have ha := m.pos
  have h1 : k ≤ q := by rw [Nat.succ_mul n] at hq; omega
  have h2 := (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr h1) ha.le).trans haq
  refine density_shell g j _ (by positivity) h2 ?_ hd
  intro i l hil
  obtain ⟨h₁,h₂⟩ := separation ha ht hw hk hq p i l hil
  exact uniform_green ha m.time m.space _ _ hb hp (by unfold spanFactor; positivity)
    (by positivity) (hqa.trans (clearance_bound ha ht hw hk hq p i)) h₁ h₂

end Toda.Cluster.Shell
