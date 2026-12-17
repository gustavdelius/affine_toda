module

public import TodaMatrices.DefectDelay

/-! Type and class dependence of the soliton equations. χ is the class
phase 2πip/h. P,R are the two differences of Hirota log derivatives,
F,G the corresponding differences of exponential ratios. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Complex Toda.Classical

def minusComponents (m θ σ s P R F G : ℂ) : Prop :=
  (m*s*exp (-θ))*P = m*σ*F ∧ (-(m*s)*exp θ)*R = m/σ*G

def plusComponents (m θ σ s P R F G : ℂ) : Prop :=
  (m*s*exp (-θ))*R = -(m*σ)*G ∧ (-(m*s)*exp θ)*P = -(m/σ)*F

theorem time_reverse (m θ σ s P R F G : ℂ) :
    plusComponents m θ σ s P R F G ↔ minusComponents m (-θ) σ⁻¹ s P R F G := by
  unfold plusComponents minusComponents
  rw [neg_neg, div_inv_eq_mul, ← div_eq_mul_inv m σ]
  constructor
  · intro h
    constructor
    · linear_combination -h.2
    · linear_combination -h.1
  · intro h
    constructor
    · linear_combination -h.2
    · linear_combination -h.1

private theorem normalize {m : ℂ} (hm : m ≠ 0) (θ d χ s P R F G : ℂ) :
    minusComponents m θ (exp (-d-χ)) s P R F G ↔
    s*exp (-(θ-d-χ))*P = F ∧ -s*R = exp (-(θ-d-χ))*G := by
  have a : exp (-(θ-d-χ)) = exp (-θ) / exp (-d-χ) := by
    rw [← exp_sub]
    congr 1
    ring
  have e₁ : (m*s*exp (-θ))*P = (m*exp (-d-χ))*(s*exp (-(θ-d-χ))*P) := by
    rw [a]
    field_simp
  have e₂ : m/exp (-d-χ)*G = (m*exp θ)*(exp (-(θ-d-χ))*G) := by
    rw [a, exp_neg θ]
    field_simp
  have e₃ : (-(m*s)*exp θ)*R = (m*exp θ)*(-s*R) := by ring
  rw [minusComponents, e₁, e₂, e₃]
  exact and_congr ⟨mul_left_cancel₀ (mul_ne_zero hm (exp_ne_zero _)), congrArg _⟩
    ⟨mul_left_cancel₀ (mul_ne_zero hm (exp_ne_zero _)), congrArg _⟩

theorem minus_class {m : ℂ} (hm : m ≠ 0) (θ d χ q r z a b c : ℂ) :
    minusComponents m θ (exp (-d)*exp (-χ)) (r-q)
      (logP z a - logP z b) (logR r z b - logR r z c)
      (faceF q r z a - faceF q r z b) (faceG r z b - faceG r z c) ↔
      sewn q r (exp (-(θ-d-χ))) z a b c := by
  rw [← exp_add, ← sub_eq_add_neg, normalize hm]
  rfl

theorem plus_class {m : ℂ} (hm : m ≠ 0) (θ d χ q r z a b c : ℂ) :
    plusComponents m θ (exp (-d)*exp χ) (r-q)
      (logP z a - logP z b) (logR r z b - logR r z c)
      (faceF q r z a - faceF q r z b) (faceG r z b - faceG r z c) ↔
      sewn q r (exp (-(d-θ-χ))) z a b c := by
  rw [time_reverse, ← exp_add, ← exp_neg, show -(-d+χ) = -(-d)-χ by ring,
    normalize hm, show -θ- -d-χ = d-θ-χ by ring]
  rfl

end Toda.Defect
