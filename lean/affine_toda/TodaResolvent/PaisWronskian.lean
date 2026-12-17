module

public import TodaResolvent.PaisCut
public import TodaFluctuation.JostDet

/-! Values and spatial slopes reconstructed at the cut. Left columns have
incident coefficient one. Right columns are dual and use the factor 2κ
from the resolvent. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Complex
variable {I C : Type*} [Fintype I] [DecidableEq I] [Fintype C] [DecidableEq C]
    (κ : C → ℂ) (x : I → ℝ) (P : Matrix I C ℂ) (Q : Matrix C I ℂ)

def lval (b i : C) := plusLeft κ x P Q i b + minusLeft κ x P Q i b
def lslope (b i : C) := κ i * (plusLeft κ x P Q i b - minusLeft κ x P Q i b)
def rval (b i : C) := κ b / κ i * (minusRight κ x P Q b i + plusRight κ x P Q b i)
def rslope (b i : C) := κ b * (plusRight κ x P Q b i - minusRight κ x P Q b i)

def wr : Matrix C C ℂ := Matrix.of fun b c =>
  ∑ i, (lval κ x P Q b i * rslope κ x P Q c i - lslope κ x P Q b i * rval κ x P Q c i)

private theorem wr_scalar {k : ℂ} (hk : k ≠ 0) (t p m r s : ℂ) :
    (p + m) * (t * (s - r)) - k * (p - m) * (t / k * (r + s)) =
    (r*p - s*m) * (-2*t) := by
  field_simp
  ring

theorem wr_entry (hk : ∀ c, 0 < (κ c).re) (b c : C) :
    wr κ x P Q b c = transmission κ x P Q c b * (-2*κ c) := by
  rw [wr, of_apply, pair, Matrix.sub_apply, Matrix.mul_apply, Matrix.mul_apply,
    ← Finset.sum_sub_distrib, Finset.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  have nz : κ i ≠ 0 := by
    intro e
    exact (hk i).ne (by rw [e,zero_re])
  exact wr_scalar nz _ _ _ _ _

theorem wr_matrix (hk : ∀ c, 0 < (κ c).re) :
    wr κ x P Q = (transmission κ x P Q)ᵀ * Toda.Jost.free κ (Equiv.refl C) := by
  ext b c
  rw [wr_entry κ x P Q hk]
  rw [Matrix.mul_apply, Finset.sum_eq_single c]
  · simp [Toda.Jost.free]
  · intro j _ h
    simp [Toda.Jost.free,h]
  · simp

theorem mesh_ratio (hk : ∀ c, 0 < (κ c).re) :
    (1 + kernel κ x P Q).det = (wr κ x P Q).det / (Toda.Jost.free κ (Equiv.refl C)).det := by
  rw [mesh_det, wr_matrix κ x P Q hk, Matrix.det_mul, Matrix.det_transpose,
    mul_div_cancel_right₀ _ (Toda.Jost.free_nonzero hk _)]

end Toda.Pais
