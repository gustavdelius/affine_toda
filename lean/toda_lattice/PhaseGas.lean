import Gas
open Filter MeasureTheory
set_option autoImplicit false
noncomputable section
namespace Toda
variable {D J : Type} [Fintype D] [Fintype J]

def phaseSource (c : J → ℂ) (q : J → Field D) (x : Field D) :=
  ∑ j, c j * vertex (q j) x

theorem phase_bound {b : J → ℝ} {c : J → ℂ} (hc : ∀ j, ‖c j‖ ≤ b j)
    (q : J → Field D) (x : Field D) : ‖phaseSource c q x‖ ≤ ∑ j, b j := by
  refine (norm_sum_le _ _).trans ?_
  simpa only [norm_mul,norm_vertex,mul_one] using Finset.sum_le_sum (s := Finset.univ)
    (fun j _ => hc j)

def phaseTerm (c : J → ℂ) (q : J → Field D) (v : Field D) (n : ℕ) (x : Field D) :=
  vertex v x * (phaseSource c q x ^ n / n.factorial)

theorem phase_sum {b : J → ℝ} {c : J → ℂ} (hc : ∀ j, ‖c j‖ ≤ b j)
    (q : J → Field D) (v : Field D) (μ : Measure (Field D)) [IsProbabilityMeasure μ] :
    HasSum (fun n => ∫ x, phaseTerm c q v n x ∂μ)
      (∫ x, vertex v x * Complex.exp (phaseSource c q x) ∂μ) := by
  refine hasSum_integral_of_dominated_convergence (F := phaseTerm c q v)
    (fun n _ => (∑ j, b j) ^ n / n.factorial) ?_ ?_ ?_ ?_ ?_
  · intro n
    apply Continuous.aestronglyMeasurable
    unfold phaseTerm phaseSource vertex
    fun_prop
  · intro n
    refine Eventually.of_forall fun x => ?_
    rw [phaseTerm,norm_mul,norm_vertex,one_mul,norm_div,norm_pow,Complex.norm_natCast]
    exact div_le_div_of_nonneg_right
      (pow_le_pow_left₀ (norm_nonneg _) (phase_bound hc q x) n) (by positivity)
  · exact Eventually.of_forall fun _ => Real.summable_pow_div_factorial _
  · exact integrable_const _
  · refine Eventually.of_forall fun x => ?_
    rw [Complex.exp_eq_exp_ℂ]
    exact (NormedSpace.expSeries_div_hasSum_exp (phaseSource c q x)).mul_left _

variable [DecidableEq D] {C : Matrix D D ℝ} {b : J → ℝ} {c : J → ℂ}

theorem phase_coefficient (hC : C.PosSemidef) (hc : ∀ j, ‖c j‖ ≤ b j)
    (q : J → Field D) (v : Field D) (n : ℕ) :
    ‖∫ x, phaseTerm c q v n x ∂free C‖ ≤ coefficient C b q v n := by
  have he (x) : phaseTerm c q v n x = (∑ w : Fin n → J, (∏ k, c (w k)) *
      vertex (v + ∑ k, q (w k)) x) / n.factorial := by
    unfold phaseTerm phaseSource
    rw [Fintype.sum_pow,← mul_div_assoc,Finset.mul_sum]
    congr 1
    apply Finset.sum_congr rfl
    intro w _
    rw [Finset.prod_mul_distrib,vertex_add,vertex_sum]
    ring
  simp only [he,integral_div,norm_div,Complex.norm_natCast,coefficient]
  apply div_le_div_of_nonneg_right _ (by positivity)
  rw [integral_finsetSum]
  swap
  · exact fun _ _ => (vertex_integrable _ _).const_mul _
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun w _ => ?_)
  rw [integral_const_mul,gaussian_vertex hC,norm_mul,norm_prod,Complex.norm_real,
    Real.norm_eq_abs,abs_of_pos (boltzmann_bounds hC _).1]
  exact mul_le_mul_of_nonneg_right (Finset.prod_le_prod₀ (fun _ _ => norm_nonneg _)
    (fun _ _ => hc _)) (boltzmann_bounds hC _).1.le

theorem phase_gas (hC : C.PosSemidef) (hc : ∀ j, ‖c j‖ ≤ b j)
    (q : J → Field D) (v : Field D) :
    ‖∫ x, vertex v x * ((Real.exp (-(∑ j, b j)) : ℂ) *
      Complex.exp (phaseSource c q x)) ∂free C‖ ≤ gas C b q v := by
  simp_rw [mul_left_comm (vertex v _) (↑(Real.exp _))]
  rw [integral_const_mul,norm_mul,Complex.norm_real,Real.norm_eq_abs,
    abs_of_pos (Real.exp_pos _),gas]
  apply mul_le_mul_of_nonneg_left _ (Real.exp_pos _).le
  have ha := phase_sum hc q v (free C)
  have hb := absolute_convergence hC (fun j => (norm_nonneg _).trans (hc j)) q v
  rw [← ha.tsum_eq]
  exact (norm_tsum_le_tsum_norm ha.summable.norm).trans
    (ha.summable.norm.tsum_le_tsum (phase_coefficient hC hc q v) hb.of_norm)

end Toda
