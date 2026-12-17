import CyclicTrace
import ReflectedLimit
open Real Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open Toda.Transfer Toda.Cluster
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

omit [Fintype J] [DecidableEq R] in
theorem row_activity (m : Mesh P L) (g : GasData J R 0) (u : Site m.T m.W) :
    m.fugacity g (0,u.2) = m.fugacity g u := by
  funext j
  simp [Mesh.fugacity,wickFugacity,wickFactor,expansion,Mode.term,wave]

def rowStep (m : Mesh P L) (g : GasData J R 0) :=
  transferStep m.W R (multiplier m.a (n := fun _ : J => 1) (fun _ => zero_le_one)
    (z := fun i => m.fugacity g (0,i)) (fun i => wick_nonneg _ _ (fun _ => g.nonneg) (0,i))
    g.charge)

/-- Restore the scalar removed from the interaction and divide out the free trace. -/
def thermal (m : Mesh P L) (g : GasData J R 0) : ℂ :=
  (Real.exp (∑ j, m.activities g j) : ℂ) *
    (tr (rowStep m g ^ (m.T+1)) / tr (transferStep m.W R (freeHalf _) ^ (m.T+1)))

theorem thermal_eq (m : Mesh P L) (g : GasData J R 0) :
    thermal m g = (latticeXi m g Fin.elim0 : ℂ) := by
  have h := (cyclic_trace m.T m.a (n := fun _ : J => 1) (fun _ => zero_le_one)
    (z := fun i => m.fugacity g (0,i)) (fun i => wick_nonneg _ _ (fun _ => g.nonneg) (0,i))
    g.charge).2.2.2
  have he : (fun i : Site m.T m.W => m.fugacity g (0,i.2)) = m.fugacity g :=
    funext (row_activity m g)
  have hi := m.integral_eq g (Fin.elim0 : Fin 0 → Point P)
  simp only [Mesh.fixedFactor,Fintype.prod_empty,Complex.ofReal_one,one_mul] at hi
  have hp : partition (covariance R (green m.T m.W)) (m.activities g) (atSites _ g.charge) =
      (Real.exp (-(∑ j, m.activities g j)) * latticeXi m g Fin.elim0 : ℝ) := hi
  change partition _ _ _ = tr (rowStep m g ^ _) / _ at h
  rw [he] at h
  unfold thermal
  rw [← h,← Mesh.activities,hp,← Complex.ofReal_mul,← mul_assoc,← Real.exp_add,
    add_neg_cancel,Real.exp_zero,one_mul]

theorem thermal_limit {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (β z : ℝ) (n : J → ℝ)
    (hZ : 0 < z) (hn : ∀ j, 0 < n j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (edge : ∃ i j, ⟪α i, α j⟫ ≤ -1)
    (hb : 0 < β^2) (hu : β^2 < uv α) :
    let g := background α β z n hZ hn
    let b := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum g (Fin.elim0 : Fin 0 → Point P) (continuumGreen L))
    1 ≤ Z ∧ Tendsto (fun k => thermal (b k) g) atTop (𝓝 (Z:ℂ)) ∧
      Tendsto (fun k => -Real.log (thermal (b k) g).re / P) atTop (𝓝 (-Real.log Z / P)) := by
  intro g b Z
  obtain ⟨hs,_,h1,_,_⟩ := finite_volume_existence ha ht hw hz hL α
    (Fin.elim0 : Fin 0 → Field R) z n hZ hn hα edge hb hu (fun j => Fin.elim0 j)
    Fin.elim0 (fun i => Fin.elim0 i) (fun i => Fin.elim0 i)
  have hl : Tendsto (fun k => latticeXi (b k) g Fin.elim0) atTop (𝓝 Z) := hs.limit
  simp only [thermal_eq,Complex.ofReal_re]
  exact ⟨h1,Complex.continuous_ofReal.continuousAt.tendsto.comp hl,
    (hl.log (zero_lt_one.trans_le h1).ne').neg.div_const P⟩

end Toda.OS
