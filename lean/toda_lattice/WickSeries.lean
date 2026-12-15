import PositiveTerms

open Finset MeasureTheory Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN.Mesh

variable {J R : Type} [Fintype J] [Fintype R] [DecidableEq R] {M : ℕ}
  {P L : ℝ} [Fact (0 < P)] (m : Mesh P L) (g : GasData J R M) (v : Fin M → Point P)

def fugacity := wickFugacity (green m.T m.W) g.charge (fun _ => g.activity)
def activities := activity m.a (fun _ => 1) (m.fugacity g)
def fixedCharge :=
  ∑ j, insertAt (m.locate (v j)) (g.external j)
def fixedFactor :=
  ∏ j, wickFactor (green m.T m.W) (m.locate (v j)) (g.external j)

theorem order_eq (n : ℕ) :
    m.latticeTerm g v n = m.fixedFactor g v *
      coefficient (covariance R (green m.T m.W)) (m.activities g)
        (atSites _ g.charge) (m.fixedCharge g v) n := by
  let S := Site m.T m.W
  let C := green m.T m.W
  have he (u : Fin n → S) (j : Fin n → J) :
      g.weightAt j (m.pairs v u) =
      ((∏ i, wickFactor C (u i) (g.charge (j i))) * m.fixedFactor g v) *
      boltzmann (covariance R C)
        (m.fixedCharge g v + ∑ i, insertAt (u i) (g.charge (j i))) := by
    have hw := wick_cancel C (Sum.elim u (m.locate ∘ v)) (g.charges j)
    rw [Fintype.prod_sum_type, Fintype.sum_sum_type] at hw
    rw [add_comm (m.fixedCharge g v)]
    exact hw.symm
  rw [latticeTerm, coefficient, ← (Equiv.arrowProdEquivProdArrow (Fin n)
    (fun _ => S) (fun _ => J)).symm.sum_comp, Fintype.sum_prod_type, sum_div, mul_sum, mul_sum]
  apply sum_congr rfl
  intro u _
  rw [GasData.density, sum_div, sum_div, mul_sum, mul_sum]
  apply sum_congr rfl
  intro j _
  rw [he]
  simp only [Equiv.arrowProdEquivProdArrow_symm_apply, activities, activity, fugacity,
    wickFugacity, mul_one, prod_mul_distrib, prod_const, card_univ, Fintype.card_fin, atSites, C]
  ring

theorem gas_eq :
    m.fixedFactor g v * gas (covariance R (green m.T m.W)) (m.activities g)
        (atSites _ g.charge) (m.fixedCharge g v) =
      Real.exp (-(∑ j, m.activities g j)) * latticeXi m g v := by
  unfold latticeXi gas
  simp_rw [order_eq, tsum_mul_left]
  ring

theorem integral_eq :
    (m.fixedFactor g v : ℂ) *
      (∫ x, (∏ j, vertex (g.external j) (slice x (m.locate (v j)))) *
        weight (m.activities g) (atSites _ g.charge) x
        ∂free (covariance R (green m.T m.W))) =
      (Real.exp (-(∑ j, m.activities g j)) * latticeXi m g v : ℝ) := by
  have h := Cylinder.inserted (T := m.T) (W := m.W) m.a
    (n := fun _ : J => 1) (fun _ => zero_le_one) (z := m.fugacity g)
    (wick_nonneg _ _ (fun _ j => g.nonneg j)) g.charge (m.locate ∘ v) g.external
  rw [← gas_eq, Complex.ofReal_mul]
  exact congrArg (fun z : ℂ => (m.fixedFactor g v : ℂ)*z) h.1

theorem vertex_ratio :
    ((m.fixedFactor g v : ℂ) *
      (∫ x, (∏ j, vertex (g.external j) (slice x (m.locate (v j)))) *
        weight (m.activities g) (atSites _ g.charge) x
        ∂free (covariance R (green m.T m.W)))) /
        partition (covariance R (green m.T m.W)) (m.activities g) (atSites _ g.charge) =
      (↑(latticeXi m g v / latticeXi m (vacuum g) Fin.elim0) : ℂ) := by
  have h := m.integral_eq (vacuum g) (Fin.elim0 : Fin 0 → Point P)
  simp only [fixedFactor, Fintype.prod_empty, Complex.ofReal_one, one_mul] at h
  have h0 : partition (covariance R (green m.T m.W)) (m.activities g) (atSites _ g.charge) =
      (Real.exp (-(∑ j, m.activities g j)) * latticeXi m (vacuum g) Fin.elim0 : ℝ) := h
  rw [integral_eq, h0, ← Complex.ofReal_div, mul_div_mul_left _ _ (Real.exp_pos _).ne']

end Toda.NN.Mesh
