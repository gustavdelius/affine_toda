import Mesh

open Finset MeasureTheory Toda.Cylinder
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L D K γ : ℝ} [Fact (0 < P)] {M N : ℕ} {J R : Type} [Fintype J] [Fintype R]

def Small (g : GasData J R M) (γ : ℝ) : Prop :=
  (∀ j, ‖g.charge j‖ ^ 2 / (4 * Real.pi) ≤ γ) ∧
  (∀ i, ‖g.external i‖ ^ 2 / (4 * Real.pi) ≤ γ)

def rate (g : GasData J R M) (D K γ : ℝ) :=
  (∑ j, g.activity j) * prefactor D K γ

namespace Mesh

variable (m : Mesh P L) (g : GasData J R M) (v : Fin M → Point P)

theorem step_bound (hL : 0 < L) (hD : min P L / 4 ≤ D) (hK : 0 ≤ K)
    (hG : LogBound m.T m.W m.a D K) (hq : Small g γ)
    (hv : ∀ i, v i ∈ m.cell (m.locate (v i)))
    (x : Fin N → Point P) (hx : Function.Injective (Sum.elim x v)) :
    ‖m.step g v N x‖ ≤ prefactor D K γ ^ M * rate g D K γ ^ N / N.factorial *
      (integrand (min P L / 4) γ v x).toReal := by
  have hp : 0 < P := Fact.out
  have hr : 0 < min P L / 4 := by positivity
  have hpref : 0 ≤ prefactor D K γ := by
    have := hr.trans_le hD
    unfold prefactor
    positivity
  have hrate : 0 ≤ rate g D K γ := mul_nonneg (sum_nonneg (fun _ _ => g.nonneg _)) hpref
  have hcap : cutoff m.T m.W m.a = min P L / 4 := by rw [cutoff, m.time, m.space]
  rw [step_eq]
  by_cases hb : x ∈ m.box (m.locate ∘ x)
  · rw [Set.indicator_of_mem hb]
    let y := Sum.elim x v
    let s := Sum.elim (m.locate ∘ x) (m.locate ∘ v)
    have hs (i) : s i = m.locate (y i) := by cases i <;> rfl
    have hy (i) : y i ∈ m.cell (m.locate (y i)) := by
      cases i with
      | inl i => exact Set.mem_univ_pi.mp hb i
      | inr i => exact hv i
    have hc (i j) : distance (y i) (y j) ≤ periodicDist m.a (s i) (s j) + 2 * m.a := by
      rw [hs, hs]
      exact m.close _ _ (hy i) (hy j)
    have hw (j : Fin N → J) : g.weightAt j (m.pairs v (m.locate ∘ x)) ≤
        prefactor D K γ ^ (N + M) * (integrand (min P L / 4) γ v x).toReal := by
      refine cell_integrand x v m.pos hK hG s (g.charges j) ?_ (hcap.le.trans hD) hr hcap.ge hx hc
      rintro (i|i)
      · exact hq.1 (j i)
      · exact hq.2 i
    refine (g.density_le _ hw).trans_eq ?_
    rw [rate, mul_pow, pow_add]
    ring
  · rw [Set.indicator_of_notMem hb, norm_zero]
    positivity

theorem lattice_nonneg (n : ℕ) : 0 ≤ m.latticeTerm g v n :=
  mul_nonneg (by positivity) (sum_nonneg fun _ _ => g.density_nn _)

theorem lattice_zero (g : GasData J R 0) (v : Fin 0 → Point P) :
    m.latticeTerm g v 0 = 1 := by simp [latticeTerm, GasData.empty_density]

end Mesh
end Toda.NN
