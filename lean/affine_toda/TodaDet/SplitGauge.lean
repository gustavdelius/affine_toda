module

public import TodaDet.SplitDensity

/-! Conjugation and changes of the auxiliary measure, without
any separate boundedness or integrability hypothesis on the factors. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

variable {α : Type*}

theorem row_column (K : α → α → ℂ) (p q : α → ℂ) {k : ℕ} (x : Fin k → α) :
    integrand (fun s t => p s * K s t * q t) x =
      (∏ i, p (x i) * q (x i)) * integrand K x := by
  let A := sample K x
  let B := Matrix.of fun i j => q (x j) * A i j
  have e : sample (fun s t => p s * K s t * q t) x = Matrix.of fun i j => p (x i) * B i j := by
    ext i j
    simp only [sample,B,A,Matrix.of_apply]
    ring
  rw [integrand,e,Matrix.det_mul_column _ B]
  unfold B
  rw [Matrix.det_mul_row _ A,Finset.prod_mul_distrib,mul_assoc]
  rfl

variable [MeasurableSpace α] {μ ν : Measure α} [IsFiniteMeasure μ] [IsFiniteMeasure ν]

theorem gauge (K : α → α → ℂ) (p q : α → ℂ) (d : α → ℝ) (hd : Measurable d)
    (hp : ∀ x, 0 ≤ d x) (e : μ = ν.withDensity (fun x => ENNReal.ofReal (d x)))
    (eq : ∀ x, p x * q x = ↑(d x)) :
    Fredholm.det μ K = Fredholm.det ν (fun x y => p x * K x y * q y) := by
  apply tsum_congr
  intro k
  have m : Measurable (fun x : Fin k → α => ∏ i, ENNReal.ofReal (d (x i))) :=
    Finset.measurable_prod _ fun i _ => hd.ennreal_ofReal.comp (measurable_pi_apply i)
  have t (x : Fin k → α) : (∏ i, ENNReal.ofReal (d (x i))) < ⊤ := by
    rw [← ENNReal.ofReal_prod_of_nonneg (fun i _ => hp (x i))]
    exact ENNReal.ofReal_lt_top
  rw [term,term,product_density e hd.ennreal_ofReal,
    integral_withDensity_eq_integral_toReal_smul m (Eventually.of_forall t)]
  simp only [row_column,eq,ENNReal.toReal_prod,ENNReal.toReal_ofReal (hp _),
    Complex.real_smul,Complex.ofReal_prod]

end Toda.SplitDet
