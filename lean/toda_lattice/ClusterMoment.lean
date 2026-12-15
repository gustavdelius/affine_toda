import Moments

open Finset MeasureTheory Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] {M : ℕ}

namespace Mesh
variable (m : Mesh P L) (g : GasData J R M) (v : Fin M → Point P)

def clusterMoment (p : ℝ) (n : ℕ) :=
  (m.a^2)^n * ∑ u : Fin n → Cylinder.Site m.T m.W, g.moment p (m.pairs v u)

theorem moment_one (n : ℕ) : m.clusterMoment g v 1 n = m.latticeTerm g v n := by
  simp only [clusterMoment, GasData.moment_one, latticeTerm]

theorem step_meas (n : ℕ) : StronglyMeasurable (m.step g v n) :=
  by
    unfold step
    simp_rw [← Finset.sum_apply]
    apply Finset.stronglyMeasurable_sum
    exact fun u _ => stronglyMeasurable_const.indicator (m.box_meas u)

theorem step_power {s : ℝ} (hs : 0 < s) (n : ℕ) :
    Integrable (fun x => ‖m.step g v n x‖ ^ (s+1)) (area P L n) ∧
    (∫ x, ‖m.step g v n x‖ ^ (s+1) ∂area P L n) ≤
      (∑ j : Fin n → J, g.coeff j) ^ s * m.clusterMoment g v (s+1) n := by
  let f (u : Fin n → Cylinder.Site m.T m.W) :=
    (m.box u).indicator (fun _ => ‖g.density (m.pairs v u)‖ ^ (s+1))
  have he : (fun x => ‖m.step g v n x‖ ^ (s+1)) = fun x => ∑ u, f u x := by
    funext x
    rw [step_eq, sum_eq_single_of_mem (m.locate ∘ x) (mem_univ _)]
    · unfold f
      by_cases h : x ∈ m.box (m.locate ∘ x) <;>
        simp [h, Real.zero_rpow (show s+1 ≠ 0 by positivity)]
    intro u _ hu
    apply Set.indicator_of_notMem
    intro hx
    exact hu (funext (fun i => (m.unique (u i) (x i) (Set.mem_univ_pi.mp hx i)).symm))
  have hi (u) (_ : u ∈ univ) : Integrable (f u) (area P L n) :=
    (integrable_const _).indicator (m.box_meas u)
  rw [he]
  refine ⟨integrable_finsetSum _ hi, ?_⟩
  rw [integral_finsetSum _ hi, clusterMoment, mul_left_comm, mul_sum, mul_sum]
  apply sum_le_sum
  intro u _
  unfold f
  rw [integral_indicator_const _ (m.box_meas u), m.box_size, smul_eq_mul]
  exact mul_le_mul_of_nonneg_left (g.moment_le hs _) (by positivity)

end Mesh

/-- Includes fugacities and 1/n! on both sides. -/
def ClusterBound (m : ℕ → Mesh P L) (g : GasData J R M) (v : Fin M → Point P)
    (κ A B p : ℝ) : Prop :=
  ∀ k n, (m k).clusterMoment g v p n ≤ A * envelope 0 B (p*κ) n

theorem cluster_ui {m : ℕ → Mesh P L} {g : GasData J R M} {v : Fin M → Point P}
    {κ A B s : ℝ} (hs : 0 < s) (hb : ClusterBound m g v κ A B (s+1)) (n : ℕ) :
    UniformIntegrable (fun k => (m k).step g v n) 1 (area P L n) := by
  have hc : 0 ≤ (∑ j : Fin n → J, g.coeff j) ^ s :=
    Real.rpow_nonneg (sum_nonneg fun _ _ => div_nonneg
      (prod_nonneg fun _ _ => g.nonneg _) (by positivity)) _
  exact moment_ui hs (fun k => (m k).step_meas g v n)
    (fun k => ((m k).step_power g v hs n).1)
    (fun k => ((m k).step_power g v hs n).2.trans (mul_le_mul_of_nonneg_left (hb k n) hc))

end Toda.NN
