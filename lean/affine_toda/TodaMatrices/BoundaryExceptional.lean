module

public import TodaMatrices.Boundary

/-! Exceptional spectral values of the pointwise doublet equations. -/
@[expose] public section
namespace Toda.Boundary
variable {F : Type*} [Field F] {q y : F}

theorem detFactor_zero (hy : y ≠ 0) : detFactor y = 0 ↔ y^4 = 1 := by
  rw [detFactor, sub_eq_zero, inv_pow, ← one_div, eq_div_iff (pow_ne_zero _ hy),
    ← pow_add]

/-- At all fourth roots of unity the diagonal solution is independent of cⱼ. -/
theorem exceptional_diagonal (hd : detFactor y = 0) (q c₀ c₁ ε₀ ε₁ : F) :
    solves q y c₀ c₁ ε₀ ε₁ (two y⁻¹ 0 0 y) := by
  unfold detFactor at hd
  constructor <;> apply two_ext <;> simp only [product] <;> simp [two, b₀, b₁]
  all_goals first | ring1 | linear_combination hd | linear_combination -q*c₀*hd

/-- The exact pointwise criterion in prp-sg-k-unique (i). -/
theorem unshifted_pointwise (hq : q ≠ 0) (hy : y ≠ 0) (c₀ c₁ : F) :
    (∃ X : Two F, X ≠ 0 ∧ solves q y c₀ c₁ 0 0 X) ↔
    y^4 = 1 ∨ c₀*c₁ = (q⁻¹)^2 := by
  rw [← detFactor_zero hy]
  by_cases hd : detFactor y = 0
  · refine ⟨fun _ => Or.inl hd, fun _ =>
      ⟨two y⁻¹ 0 0 y, ?_, exceptional_diagonal hd _ _ _ _ _⟩⟩
    intro e
    exact hy (congrFun (congrFun e 1) 1)
  · rw [or_iff_right hd]
    exact unshifted_iff hq hy hd c₀ c₁

/-- With both shifts zero the generic formula vanishes on the exceptional
locus, while the diagonal solution does not. -/
theorem exceptional_not_multiple (hy : y ≠ 0) (q t : F) :
    two y⁻¹ 0 0 y ≠ t • reflection q y 0 0 := by
  intro h
  have e := congrFun (congrFun h 1) 1
  simp [two, reflection, entry] at e
  exact hy e

end Toda.Boundary
