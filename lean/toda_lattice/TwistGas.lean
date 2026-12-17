import PhaseOrder
import RadiusBounds
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

def rowB (m : Mesh P L) (g : GasData J R 0) :=
  activity m.a (fun _ => 1) (fun i : Site 0 m.W => m.fugacity g (0,i.2))

def rowQ (m : Mesh P L) (g : GasData J R 0) := atSites (Site 0 m.W) g.charge

omit [Fintype J] [DecidableEq R] in
theorem rowB_nonneg (m : Mesh P L) (g : GasData J R 0) : ∀ j, 0 ≤ rowB m g j :=
  activity_nonneg m.a (fun _ => zero_le_one)
    (fun i => wick_nonneg _ _ (fun _ => g.nonneg) (0,i.2))

def twistB (m : Mesh P L) (g : GasData J R 0) (z : ℂ) (i : Site 0 m.W × (J ⊕ J)) :=
  Sum.elim (fun _ => z) (fun _ => conj z) i.2 * (rowB m (balancedGas g) i : ℂ)

omit [Fintype J] [DecidableEq R] in
theorem twist_bound (m : Mesh P L) (g : GasData J R 0) {z : ℂ} (hz : ‖z‖ ≤ 1)
    (i : Site 0 m.W × (J ⊕ J)) : ‖twistB m g z i‖ ≤ rowB m (balancedGas g) i := by
  rw [twistB,norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (rowB_nonneg _ _ _)]
  apply mul_le_of_le_one_left (rowB_nonneg _ _ _)
  rcases i with ⟨u,j|j⟩ <;> simpa using hz

omit [DecidableEq R] in
theorem twist_eq (m : Mesh P L) (g : GasData J R 0) (z : ℂ) (x : Field (Site 0 m.W × R)) :
    phaseSource (twistB m g z) (rowQ m (balancedGas g)) x =
      ((z * source (rowB m g) (rowQ m g) x).re : ℂ) := by
  simp only [phaseSource,twistB,rowB,rowQ,source,Fintype.sum_prod_type,Fintype.sum_sum_type,
    Finset.mul_sum,Complex.re_sum,Complex.ofReal_sum,atSites,vertex_local,Mesh.fugacity,
    activity,wickFugacity,wickFactor,balancedGas,splitMass,signedCharge,Sum.elim_inl,
    Sum.elim_inr,norm_neg,vertex_neg,← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro l _
  apply Complex.ext <;> simp only [Complex.add_re,Complex.add_im,Complex.mul_re,Complex.mul_im,Complex.ofReal_re,
    Complex.ofReal_im,Complex.conj_re,Complex.conj_im] <;> ring

omit [DecidableEq R] in
theorem twist_sum (m : Mesh P L) (g : GasData J R 0) :
    ∑ j, rowB m (balancedGas g) j = rowMass m g := by
  have h := split_sum m g
  rw [mass_time,mass_time] at h
  exact mul_left_cancel₀ (by positivity : (↑(m.T+1:ℕ):ℝ) ≠ 0) h

end Toda.OS
