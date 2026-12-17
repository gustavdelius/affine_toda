import TimeReflection
open Real Filter Topology MeasureTheory Finset Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} {R J : Type} [Fintype R] [Fintype J] {M N : ℕ}

omit [Fintype J] in
theorem relabel_weight {K : ℕ} (g : GasData J R M) (g' : GasData J R K)
    (j : Fin N → J) (C : Pairs N M) (C' : Pairs N K) (e : Labels N M ≃ Labels N K)
    (hq : ∀ i, g'.charges j (e i) = g.charges j i)
    (hc : ∀ i l, C' (e i) (e l) = C i l) :
    g'.weightAt j C' = g.weightAt j C := by
  unfold GasData.weightAt
  have he (i : Labels N M) :
      ∑ l ∈ univ.erase (e i), C' (e i) l * ⟪g'.charges j (e i), g'.charges j l⟫ =
      ∑ l ∈ univ.erase i, C i l * ⟪g.charges j i, g.charges j l⟫ := by
    rw [sum_erase_eq_sub (mem_univ _),sum_erase_eq_sub (mem_univ _),← e.sum_comp]
    simp_rw [hc,hq]
  rw [← e.sum_comp]
  simp_rw [he]

variable [Fact (0 < P)]

theorem relabel_xi {K : ℕ} (g : GasData J R M) (g' : GasData J R K)
    (v : Fin M → Point P) (v' : Fin K → Point P) (e : Fin M ≃ Fin K)
    (ha : g'.activity = g.activity) (hq : g'.charge = g.charge)
    (hw : ∀ i, g'.external (e i) = g.external i) (hv : ∀ i, v' (e i) = v i)
    (L : ℝ) :
    Xi L (continuum g' v' (continuumGreen L)) = Xi L (continuum g v (continuumGreen L)) := by
  apply tsum_congr
  intro n
  apply integral_congr_ae
  refine Eventually.of_forall fun x => ?_
  unfold continuum GasData.density
  rw [ha]
  apply congrArg (fun y : ℝ => y / (n.factorial:ℝ))
  refine sum_congr rfl fun j _ => congrArg (fun y : ℝ => (∏ i, g.activity (j i))*y) ?_
  let E := Equiv.sumCongr (Equiv.refl (Fin n)) e
  apply relabel_weight _ _ _ _ _ E
  · intro i
    cases i <;> simp [E,GasData.charges,hq,hw]
  have he (i : Labels n M) : Sum.elim x v' (E i) = Sum.elim x v i := by
    cases i <;> simp [E,hv]
  intro i l
  simp only [he]

end Toda.OS
