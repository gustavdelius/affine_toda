import Mathlib.Probability.Distributions.Gaussian.Multivariate
import Mathlib.MeasureTheory.Integral.DominatedConvergence

open ProbabilityTheory MeasureTheory Matrix
open scoped RealInnerProductSpace

/-! Finite Gaussian fields and the positive grand canonical expansion.
A label includes both the lattice site and the species. An ordered word of
labels allows arbitrary repetitions, including coincident charges. -/

set_option autoImplicit false
noncomputable section
namespace Toda

abbrev Field (D : Type) := EuclideanSpace ℝ D
variable {D J : Type} [Fintype D] [Fintype J]

def vertex (q x : Field D) : ℂ := Complex.exp (↑⟪x, q⟫ * Complex.I)

@[simp] theorem norm_vertex (q x : Field D) : ‖vertex q x‖ = 1 :=
  Complex.norm_exp_ofReal_mul_I _

theorem continuous_vertex (q : Field D) : Continuous (vertex q) := by
  unfold vertex
  fun_prop

theorem vertex_integrable (μ : Measure (Field D)) [IsFiniteMeasure μ] (q : Field D) :
    Integrable (vertex q) μ :=
  (integrable_const (1 : ℝ)).mono' (continuous_vertex q).aestronglyMeasurable
    (Filter.Eventually.of_forall fun _ => (norm_vertex _ _).le)

theorem vertex_add (q r x : Field D) : vertex (q + r) x = vertex q x * vertex r x := by
  simp [vertex, inner_add_right, add_mul, Complex.exp_add]

theorem vertex_sum {M : Type} [Fintype M] (v : M → Field D) (x : Field D) :
    vertex (∑ m, v m) x = ∏ m, vertex (v m) x := by
  simp [vertex, inner_sum, Finset.sum_mul, Complex.exp_sum]

/-- Total activity includes the cell area and all species multiplicities. -/
def source (b : J → ℝ) (q : J → Field D) (x : Field D) : ℂ :=
  ∑ j, (b j : ℂ) * vertex (q j) x

def weight (b : J → ℝ) (q : J → Field D) (x : Field D) : ℂ :=
  Complex.exp (∑ j, (b j : ℂ) * (vertex (q j) x - 1))

theorem weight_eq (b : J → ℝ) (q : J → Field D) (x : Field D) :
    weight b q x = (Real.exp (-(∑ j, b j)) : ℂ) * Complex.exp (source b q x) := by
  simp [weight, source, mul_sub, Finset.sum_sub_distrib, Complex.ofReal_exp,
    ← Complex.exp_add]
  rw [sub_eq_neg_add]

theorem source_bound {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (x : Field D) :
    ‖source b q x‖ ≤ ∑ j, b j := by
  refine (norm_sum_le _ _).trans ?_
  simp [Real.norm_eq_abs, abs_of_nonneg, hb]

theorem bounded_weight {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (x : Field D) :
    ‖weight b q x‖ ≤ 1 := by
  have h := (Complex.re_le_norm _).trans (source_bound hb q x)
  rw [weight_eq, norm_mul, Complex.norm_real, Real.norm_eq_abs,
    abs_of_pos (Real.exp_pos _), Complex.norm_exp, ← Real.exp_add, Real.exp_le_one_iff]
  linarith

theorem weight_measurable (b : J → ℝ) (q : J → Field D) (μ : Measure (Field D)) :
    AEStronglyMeasurable (weight b q) μ := by
  apply Continuous.aestronglyMeasurable
  unfold weight vertex
  fun_prop

theorem lattice_existence {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D)
    (μ : Measure (Field D)) [IsFiniteMeasure μ] :
    Integrable (weight b q) μ ∧
    ∀ F : Field D → ℂ, Integrable F μ → Integrable (fun x => F x * weight b q x) μ := by
  have h := Filter.Eventually.of_forall (f := ae μ) (bounded_weight hb q)
  exact ⟨(integrable_const (1 : ℝ)).mono' (weight_measurable b q μ) h,
    fun _ hF => hF.mul_bdd (weight_measurable b q μ) h⟩

variable [DecidableEq D]

def free (C : Matrix D D ℝ) := multivariateGaussian (0 : Field D) C

instance (C : Matrix D D ℝ) : IsProbabilityMeasure (free C) := by
  unfold free
  infer_instance

def energy (C : Matrix D D ℝ) (v : Field D) : ℝ := v.ofLp ⬝ᵥ C *ᵥ v.ofLp

def boltzmann (C : Matrix D D ℝ) (v : Field D) : ℝ := Real.exp (-(energy C v) / 2)

omit [DecidableEq D] in
theorem boltzmann_bounds {C : Matrix D D ℝ} (hC : C.PosSemidef) (v : Field D) :
    0 < boltzmann C v ∧ boltzmann C v ≤ 1 := by
  have h : 0 ≤ energy C v := by simpa [energy] using hC.dotProduct_mulVec_nonneg v.ofLp
  exact ⟨Real.exp_pos _, Real.exp_le_one_iff.mpr
    (div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr h) (by norm_num))⟩

theorem gaussian_vertex {C : Matrix D D ℝ} (hC : C.PosSemidef) (v : Field D) :
    ∫ x, vertex v x ∂free C = (boltzmann C v : ℂ) := by
  change charFun (multivariateGaussian (0 : Field D) C) v = _
  rw [charFun_multivariateGaussian hC]
  simp [boltzmann, energy, Complex.ofReal_exp, neg_div]

/-- v is the sum of all external charges, possibly zero. -/
def coefficient (C : Matrix D D ℝ) (b : J → ℝ) (q : J → Field D) (v : Field D) (n : ℕ) : ℝ :=
  (∑ w : Fin n → J, (∏ k, b (w k)) * boltzmann C (v + ∑ k, q (w k))) / n.factorial

def taylor (b : J → ℝ) (q : J → Field D) (v : Field D) (n : ℕ) (x : Field D) : ℂ :=
  vertex v x * (source b q x ^ n / n.factorial)

omit [DecidableEq D] in
theorem taylor_eq (b : J → ℝ) (q : J → Field D) (v : Field D) (n : ℕ) (x : Field D) :
    taylor b q v n x = (∑ w : Fin n → J, ((∏ k, b (w k) : ℝ) : ℂ) *
      vertex (v + ∑ k, q (w k)) x) / n.factorial := by
  unfold taylor source
  rw [Fintype.sum_pow, ← mul_div_assoc, Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro w _
  rw [Finset.prod_mul_distrib, Complex.ofReal_prod, vertex_add, vertex_sum]
  ring

theorem integral_taylor {C : Matrix D D ℝ} (hC : C.PosSemidef)
    (b : J → ℝ) (q : J → Field D) (v : Field D) (n : ℕ) :
    ∫ x, taylor b q v n x ∂free C = (coefficient C b q v n : ℂ) := by
  simp only [taylor_eq, integral_div]
  rw [integral_finsetSum]
  · simp only [integral_const_mul, gaussian_vertex hC, coefficient, Complex.ofReal_div,
      Complex.ofReal_natCast, Complex.ofReal_sum, Complex.ofReal_mul]
  · exact fun _ _ => (vertex_integrable _ _).const_mul _


/-- The exponential majorant is constant in the field, so it is integrable
against any probability measure. No positivity of the complex action is used. -/
theorem integrated_expansion {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (v : Field D) :
    HasSum (fun n => (coefficient C b q v n : ℂ))
      (∫ x, vertex v x * Complex.exp (source b q x) ∂free C) := by
  simp_rw [← integral_taylor hC]
  refine hasSum_integral_of_dominated_convergence (F := taylor b q v)
    (fun n _ => (∑ j, b j) ^ n / n.factorial) ?_ ?_ ?_ ?_ ?_
  · intro n
    apply Continuous.aestronglyMeasurable
    unfold taylor source vertex
    fun_prop
  · intro n
    apply Filter.Eventually.of_forall
    intro x
    rw [taylor, norm_mul, norm_vertex, one_mul, norm_div, norm_pow, Complex.norm_natCast]
    exact div_le_div_of_nonneg_right
      (pow_le_pow_left₀ (norm_nonneg _) (source_bound hb q x) n) (by positivity)
  · exact Filter.Eventually.of_forall fun _ => Real.summable_pow_div_factorial _
  · exact integrable_const _
  · apply Filter.Eventually.of_forall
    intro x
    rw [Complex.exp_eq_exp_ℂ]
    exact (NormedSpace.expSeries_div_hasSum_exp (source b q x)).mul_left _

omit [DecidableEq D] in
theorem coefficient_bounds {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (v : Field D) (n : ℕ) :
    0 ≤ coefficient C b q v n ∧
    coefficient C b q v n ≤ (∑ j, b j) ^ n / n.factorial := by
  have hprod (w : Fin n → J) : 0 ≤ ∏ k, b (w k) := Finset.prod_nonneg fun _ _ => hb _
  unfold coefficient
  constructor
  · exact div_nonneg (Finset.sum_nonneg fun w _ =>
      mul_nonneg (hprod w) (boltzmann_bounds hC _).1.le) (by positivity)
  · rw [Fintype.sum_pow]
    exact div_le_div_of_nonneg_right (Finset.sum_le_sum fun w _ =>
      mul_le_of_le_one_right (hprod w) (boltzmann_bounds hC _).2) (by positivity)

omit [DecidableEq D] in
theorem coefficient_zero (C : Matrix D D ℝ) (b : J → ℝ) (q : J → Field D) (v : Field D) :
    coefficient C b q v 0 = boltzmann C v := by
  simp [coefficient]

omit [DecidableEq D] in
theorem absolute_convergence {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (v : Field D) :
    Summable (fun n => ‖coefficient C b q v n‖) := by
  apply Summable.of_nonneg_of_le (fun _ => norm_nonneg _) _
    (Real.summable_pow_div_factorial (∑ j, b j))
  intro n
  have h := coefficient_bounds hC hb q v n
  rw [Real.norm_eq_abs, abs_of_nonneg h.1]
  exact h.2

def gas (C : Matrix D D ℝ) (b : J → ℝ) (q : J → Field D) (v : Field D) : ℝ :=
  Real.exp (-(∑ j, b j)) * ∑' n, coefficient C b q v n

omit [DecidableEq D] in
theorem gas_pos {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (v : Field D) :
    0 < gas C b q v := by
  have hs := (absolute_convergence hC hb q v).of_norm
  apply mul_pos (Real.exp_pos _)
  apply hs.tsum_pos (fun n => (coefficient_bounds hC hb q v n).1) 0
  rw [coefficient_zero]
  exact (boltzmann_bounds hC v).1

theorem coulomb_gas {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (v : Field D) :
    (∫ x, vertex v x * weight b q x ∂free C) = (gas C b q v : ℂ) := by
  simp_rw [weight_eq, mul_left_comm (vertex v _) (↑(Real.exp _))]
  rw [integral_const_mul, ← (integrated_expansion hC hb q v).tsum_eq,
    gas, Complex.ofReal_mul, Complex.ofReal_tsum]

def partition (C : Matrix D D ℝ) (b : J → ℝ) (q : J → Field D) : ℂ :=
  ∫ x, weight b q x ∂free C

theorem partition_eq {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) :
    partition C b q = (gas C b q 0 : ℂ) := by
  simpa [vertex, partition] using coulomb_gas hC hb q 0

theorem partition_pos {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) :
    ∃ z : ℝ, 0 < z ∧ partition C b q = (z : ℂ) :=
  ⟨_, gas_pos hC hb q 0, partition_eq hC hb q⟩

theorem vertex_correlations {M : Type} [Fintype M] {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (w : M → Field D) :
    ∃ r : ℝ, 0 < r ∧
      (∫ x, (∏ m, vertex (w m) x) * weight b q x ∂free C) / partition C b q = (r : ℂ) := by
  refine ⟨_, div_pos (gas_pos hC hb q (∑ m, w m)) (gas_pos hC hb q 0), ?_⟩
  simp_rw [← vertex_sum, coulomb_gas hC hb, partition_eq hC hb, Complex.ofReal_div]

end Toda

